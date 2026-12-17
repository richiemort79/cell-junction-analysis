#!/usr/bin/env python3
"""F6/F7: raw junction topology -> six-shell neighbour master, no figure outputs."""
import argparse, json, hashlib
from collections import defaultdict, deque
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

# read_csv: Load raw Tissue Analyser junction exports with delimiter inference.
def read_csv(p):return pd.read_csv(p,sep=None,engine='python',low_memory=False) if False else pd.read_csv(p,sep=None,engine='python')
# sha: Compute a SHA-256 digest for input provenance.
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
 return h.hexdigest()
# write: Export a neighbour-analysis DataFrame without changing measurements.
def write(df,p):df.to_csv(p,index=False,float_format='%.12g')
# main: Build junction-based neighbour shells and E-E-eligible movement summaries.
def main():
 a=argparse.ArgumentParser();a.add_argument('--inputs',default='inputs');a.add_argument('--cell-results',required=True);a.add_argument('--config',default='analysis_config.yaml');a.add_argument('--results',default='results')
 args=a.parse_args();inp=Path(args.inputs);cr=Path(args.cell_results);out=Path(args.results);out.mkdir(parents=True,exist_ok=True)
 cfg=yaml.safe_load(Path(args.config).read_text());maxshell=int(cfg.get('neighbours',{}).get('max_shell',6))
 k=pd.read_csv(cr/'Cell_Kinematics_Enriched.csv',low_memory=False);ev=pd.read_csv(cr/'BurstEvents_Independent.csv')
 assert ev.BurstEventID.is_unique
 keys=set(map(tuple,k.loc[k.BurstOnset.eq(True),['Movie','track_id_cells','frame_nb']].itertuples(index=False,name=None)))
 eventkeys=set(map(tuple,ev[['Movie','FocalID','OnsetFrame']].itertuples(index=False,name=None)))
 if keys!=eventkeys:raise ValueError('Burst event roster does not match kinematics')
 if k.duplicated(['Movie','frame_nb','track_id_cells']).any():raise ValueError('Nonunique cell-frame-track')
 result=[];coverage=[];invalid_edges=[];framesmeta=[]
 for movie in sorted(ev.Movie.unique()):
  cells=k[k.Movie.eq(movie)].copy()
  # Frame-specific local IDs resolve junction endpoints; only macrophages annotated at the current frame are excluded as graph nodes.
  lookup={};frame_cells={}
  for frame,sub in cells.groupby('frame_nb'):
   sub=sub.copy();sub['local_id_cells']=pd.to_numeric(sub.local_id_cells,errors='coerce')
   good=sub[sub.local_id_cells.notna()]
   if good.duplicated('local_id_cells').any():raise ValueError(f'{movie} frame {frame} has duplicate local IDs')
   lookup[int(frame)]=dict(zip(good.local_id_cells.astype(int),good.track_id_cells.astype(int)))
   frame_cells[int(frame)]={int(row.track_id_cells):row for row in sub.itertuples(index=False)}
  jf=inp/f'{movie}_junctions.csv';j=read_csv(jf)
  graph={frame:defaultdict(set) for frame in lookup}
  for frame,sub in j.groupby('frame_nb'):
   frame=int(frame)
   if frame not in lookup:continue
   mp=lookup[frame]; node=frame_cells[frame]
   edges=set();bad=0
   for a1,b1 in zip(sub.loc[sub.bond_length_in_px>0,'cell_id_around_bond1'],sub.loc[sub.bond_length_in_px>0,'cell_id_around_bond2']):
    if pd.isna(a1) or pd.isna(b1):continue
    a1=int(a1);b1=int(b1)
    if a1==b1:continue
    if a1 not in mp or b1 not in mp:
     bad+=1;continue
    u,v=mp[a1],mp[b1]
    if u==v:continue
    if bool(getattr(node[u],'MacrophageThisFrame')) or bool(getattr(node[v],'MacrophageThisFrame')) or bool(getattr(node[u],'is_border_cell')) or bool(getattr(node[v],'is_border_cell')):continue
    edges.add(tuple(sorted((u,v))))
   for u,v in edges:
    graph[frame][u].add(v);graph[frame][v].add(u)
   invalid_edges.append({'Movie':movie,'Frame':frame,'UnmatchedRawJunctionEndpoints':bad,'DistinctEpithelialEdges':len(edges)})
  # Background is arithmetic mean of valid E-E movement intervals in the movie/frame.
  bg={};n_bg={}
  for frame,sub in cells.groupby('frame_nb'):
   ok=sub.ValidInterval.eq(True)&sub.ContactClass.eq('E-E')&sub.is_border_cell.eq(False)&sub['Posterior Velocity µm/min'].notna()
   vv=sub.loc[ok,'Posterior Velocity µm/min'].astype(float)
   bg[int(frame)]=float(vv.mean()) if len(vv) else np.nan
   n_bg[int(frame)]=len(vv)
  for e in ev[ev.Movie.eq(movie)].itertuples(index=False):
   frame=int(e.OnsetFrame);focal=int(e.FocalID);nodes=frame_cells.get(frame,{})
   if focal not in nodes:raise ValueError(f'Missing focal {movie}/{frame}/{focal}')
   f=nodes[focal];graphframe=graph.get(frame,{})
   seen={focal};queue=deque([(focal,0)]);shellcounts=defaultdict(int);eligiblecounts=defaultdict(int)
   while queue:
    u,s=queue.popleft()
    if s>=maxshell:continue
    for v in graphframe.get(u,()):
     if v in seen:continue
     seen.add(v);s2=s+1;queue.append((v,s2));shellcounts[s2]+=1
     n=nodes[v]
     posterior=float(getattr(n,'_asdict')().get('Posterior_Position_µm',np.nan)) if False else float(n[cells.columns.get_loc('Posterior Position µm')])
     lateral=float(n[cells.columns.get_loc('Lateral Position µm')])
     fp=float(f[cells.columns.get_loc('Posterior Position µm')]);fl=float(f[cells.columns.get_loc('Lateral Position µm')])
     dp=posterior-fp;dl=lateral-fl
     valid=bool(n[cells.columns.get_loc('ValidInterval')]) and n[cells.columns.get_loc('ContactClass')]=='E-E' and not bool(n[cells.columns.get_loc('is_border_cell')])
     vel=float(n[cells.columns.get_loc('Posterior Velocity µm/min')]) if pd.notna(n[cells.columns.get_loc('Posterior Velocity µm/min')]) else np.nan
     if not np.isfinite(vel):valid=False
     if valid:eligiblecounts[s2]+=1
     den=bg.get(frame,np.nan)
     ratio=vel/den if valid and np.isfinite(den) and den>0 else np.nan
     result.append({'BurstEventID':e.BurstEventID,'Movie':movie,'OnsetFrame':frame,'FocalID':focal,
       'NeighbourTrackID':v,'Shell':s2,'RelativePosteriorOffset_um':dp,'RelativeLateralOffset_um':dl,
       'AngleFromPosterior_deg':float(np.degrees(np.arctan2(dl,dp))%360),
       'NeighbourContactState':n[cells.columns.get_loc('ContactClass')],
       'NeighbourValidMovementInterval':valid,'NeighbourIsBorder':bool(n[cells.columns.get_loc('is_border_cell')]),'NeighbourPosteriorVelocity_um_min':vel if valid else np.nan,
       'FrameMeanPosteriorVelocity_um_min':den,'FrameBackgroundN':n_bg[frame],
       'NeighbourPosteriorVelocityRatio':ratio,'FrameBackgroundNearZero':bool(np.isfinite(den) and den<=0)})
   for shell in range(1,maxshell+1):
    coverage.append({'BurstEventID':e.BurstEventID,'Movie':movie,'Shell':shell,'NNetworkNeighbours':shellcounts[shell],
                     'NValidVelocityNeighbours':eligiblecounts[shell]})
  framesmeta.extend([{'Movie':movie,'Frame':f,'FrameMeanPosteriorVelocity_um_min':v,'FrameBackgroundN':n_bg[f]} for f,v in bg.items()])
  print(movie,'events',sum(ev.Movie.eq(movie)),'rows',sum(x['Movie']==movie for x in result),flush=True)
 detail=pd.DataFrame(result);cov=pd.DataFrame(coverage)
 if detail.duplicated(['BurstEventID','NeighbourTrackID']).any():raise ValueError('Duplicate neighbour per event; BFS shell assignment invalid')
 if not detail.Shell.between(1,maxshell).all():raise ValueError('Invalid shell')
 write(detail,out/'Burst_Neighbours_Master.csv');write(cov,out/'Neighbour_Shell_Coverage.csv')
 write(pd.DataFrame(framesmeta),out/'Frame_Background_QC.csv');write(pd.DataFrame(invalid_edges),out/'Junction_Topology_QC.csv')
 # Equal burst weighting: each burst contributes one mean per shell if it has a valid neighbour.
 eligible=detail[detail.NeighbourValidMovementInterval & detail.NeighbourPosteriorVelocityRatio.notna()]
 byburst=eligible.groupby(['BurstEventID','Movie','Shell']).agg(NValidNeighbours=('NeighbourTrackID','size'),MeanVelocityRatio=('NeighbourPosteriorVelocityRatio','mean')).reset_index()
 write(byburst,out/'Neighbour_EventShell_Means_QC.csv')
 bymovie=byburst.groupby(['Movie','Shell']).agg(NBursts=('BurstEventID','nunique'),MeanRatio=('MeanVelocityRatio','mean'),SD_BetweenBursts=('MeanVelocityRatio','std')).reset_index()
 write(bymovie,out/'Neighbour_MovieShell_Means_QC.csv')
 qc={'movie_event_counts':ev.groupby('Movie').size().to_dict(),'max_shell':maxshell,'total_rows':len(detail),
     'valid_velocity_rows':int(eligible.shape[0]),'unique_neighbour_event_keys':not detail.duplicated(['BurstEventID','NeighbourTrackID']).any(),
     'network_preserves_short_and_ME_epithelial_tracks':True,'background_definition':'arithmetic mean of eligible E-E posterior velocity within movie/frame; excludes M-E velocity',
     'ratio_defined_only_for_positive_background':True,'input_hashes':{str(p.name):sha(p) for p in sorted(inp.glob('*')) if p.is_file()},
     'kinematics_hash':sha(cr/'Cell_Kinematics_Enriched.csv'),'burst_roster_hash':sha(cr/'BurstEvents_Independent.csv')}
 (out/'run_manifest.json').write_text(json.dumps(qc,indent=2))
 print('complete',len(detail),'rows',len(byburst),'event-shell means')
if __name__=='__main__':main()
