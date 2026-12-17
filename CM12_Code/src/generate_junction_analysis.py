#!/usr/bin/env python3
"""CM12 junction analysis: F4 deformation, F4a orientation/rotation and F5 dominance.

Read original Tissue Analyser geometry and frozen CM11 cell/burst outputs.
Use CM11 MovementAxis.csv as the sole movement-axis authority. Preserve the
1-pixel boundary eligibility, onset-fixed role/sector and missing observations.
Exports longitudinal junction records, event means, dominance and QC data.
At the 90-degree rotation ambiguity boundary, +90 degrees is chosen
deterministically and explicit ambiguity flags are exported.
See METHODS_AND_DEFINITIONS.md for scientific assumptions and units.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import yaml
from junction_canonical_geometry import build_cells, add_me_contact_and_percentiles, build_junctions, build_primary, build_secondary

def read_cm11_axes(path):
 """Require one finite, orthonormal, consistently handed axis per movie."""
 if not path.is_file():raise FileNotFoundError(f'Missing CM11 MovementAxis.csv: {path}')
 table=pd.read_csv(path)
 fields=['Posterior_X','Posterior_Y','Lateral_X','Lateral_Y']
 if not {'Movie',*fields}.issubset(table.columns) or table.Movie.isna().any() or table.Movie.duplicated().any() or set(table.Movie)!={'M1','M2','M3'}:
  raise ValueError('MovementAxis.csv must contain one complete row per movie M1/M2/M3')
 axes={}
 for _,r in table.iterrows():
  v=np.array([float(r[c]) for c in fields]);px,py,lx,ly=v
  if not np.isfinite(v).all() or abs(np.hypot(px,py)-1)>1e-9 or abs(np.hypot(lx,ly)-1)>1e-9 or abs(px*lx+py*ly)>1e-9 or abs(lx+py)>1e-9 or abs(ly-px)>1e-9:
   raise ValueError(f'Invalid CM11 movement axis for {r.Movie}')
  axes[r.Movie]=dict(zip(fields,v.tolist()))
 return axes

def signed_undirected_rotation(current, reference, ambiguity_tol_deg=1e-8):
 """Shortest signed rotation for an undirected junction, in degrees.

 Orientations are 180-degree periodic. A displacement exactly 90 degrees
 has no uniquely defined sign; assign +90 consistently when its magnitude
 lies within `ambiguity_tol_deg` of 90, and flag that observation. Missing
 inputs remain missing. The flag does not imply that a physical rotation
 direction has been resolved.
 """
 delta=((current-reference+90.0)%180.0)-90.0
 ambiguous=delta.notna() & np.isclose(np.abs(delta),90.0,rtol=0.0,atol=ambiguity_tol_deg)
 return delta.mask(ambiguous,90.0),ambiguous

# Preserve accepted CSV formatting; do not round the underlying geometry.
def write(df,path): df.to_csv(path,index=False,float_format='%.12g')
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
 """Run CM12 using frozen CM11 burst identities and movement axes."""
 ap=argparse.ArgumentParser()
 ap.add_argument('--inputs',default='inputs');ap.add_argument('--config',default='analysis_config.yaml')
 ap.add_argument('--cell-results',required=True,help='Directory with Cell_Kinematics_Enriched.csv and BurstEvents_Independent.csv generated under selected cleaning rules')
 ap.add_argument('--results',default='results')
 ap.add_argument('--movement-axes',default=None,help='CM11 MovementAxis.csv; default cell_results/MovementAxis.csv')
 args=ap.parse_args();cfg=yaml.safe_load(Path(args.config).read_text())
 inp=Path(args.inputs);cr=Path(args.cell_results);out=Path(args.results);out.mkdir(parents=True,exist_ok=True)
 axis_path=Path(args.movement_axes) if args.movement_axes else cr/'MovementAxis.csv'
 fixed_axes=read_cm11_axes(axis_path)
 k=pd.read_csv(cr/'Cell_Kinematics_Enriched.csv',low_memory=False)
 ev=pd.read_csv(cr/'BurstEvents_Independent.csv')
 assert len(ev)==ev.BurstEventID.nunique()
 assert set(ev.Movie)==set(k.Movie)
 # Independently verify that the input event roster corresponds to cleaned kinematics.
 ek=k.loc[k.BurstOnset.eq(True),['Movie','track_id_cells','frame_nb']].copy()
 a=set(map(tuple,ek.itertuples(index=False,name=None)))
 b=set(map(tuple,ev[['Movie','FocalID','OnsetFrame']].itertuples(index=False,name=None)))
 if a!=b:raise ValueError(f'Event roster does not match kinematics onset flags ({len(a^b)} mismatches)')
 before=int(cfg['analysis']['trajectory_before']);after=int(cfg['analysis']['trajectory_after'])
 allrows=[];qc=[];raw_count={};ambiguities=[]
 for movie in sorted(ev.Movie.unique()):
  meta=cfg.get('movie_metadata',{}).get(movie,{})
  px=float(meta.get('pixels_per_micron',cfg['calibration']['pixels_per_micron']))
  dt=float(meta.get('minutes_per_frame',cfg['calibration']['minutes_per_frame']))
  cf=inp/f'{movie}_cells.csv';jf=inp/f'{movie}_junctions.csv';ann=inp/'macrophage_annotations.xlsx'
  frames=pd.read_csv(cf,sep=None,engine='python',usecols=['frame_nb']).frame_nb.dropna().astype(int)
  # CM11's fixed posterior axis determines every junction projection/sector.
  fixed=fixed_axes[movie]
  cells,axis=build_cells(cf,ann,movie,'Apical',px,dt,list(range(int(frames.min()),int(frames.max())+1)),posterior_x=fixed['Posterior_X'],posterior_y=fixed['Posterior_Y'])
  cells,jraw=add_me_contact_and_percentiles(cells,jf,movie,'Apical')
  j=build_junctions(jraw,cells,axis,px)
  orient=j[['Movie','frame_nb','track_id_bonds','JunctionOrientation_deg','Angle to Posterior Axis °']].rename(columns={'track_id_bonds':'JunctionTrackID','Angle to Posterior Axis °':'JunctionAcuteAngle_deg'})
  orient=orient.drop_duplicates(['Movie','frame_nb','JunctionTrackID'])
  primary=build_primary(j)
  secondary,_=build_secondary(j,cells,axis,px)
  raw_count[movie]={'RawJunctionRows':len(j),'PrimaryFocalRows':len(primary),'SecondaryFocalRows':len(secondary)}
  # The raw junction geometry is reused for contact topology and deformation.
  # Unlike CM11's graph construction, CM12 length-change eligibility applies
  # the 1-pixel endpoint boundary test for the relevant measurement interval.
  # A primary junction directly borders the focal cell; a secondary junction
  # is assigned via an eligible shared vertex. Classifications are frozen.
  # Role-sector assignments are made at burst onset, not updated with motion.
  p=primary.rename(columns={'Focal Cell Track ID':'FocalID','track_id_bonds':'JunctionTrackID',
        'Junction Sector':'Sector','Junction ΔLength µm':'DeltaLength_um',
        'Junction Length µm':'Length_um','Valid Primary Junction Analysis':'ValidJunctionInterval'}).copy()
  p['Role']='Primary'
  s=secondary.rename(columns={'Focal Cell Track ID':'FocalID','Secondary Bond Track ID':'JunctionTrackID',
        'Vertex Sector':'Sector','Secondary Junction ΔLength µm':'DeltaLength_um',
        'Secondary Valid E-E Dynamic Junction':'ValidJunctionInterval'}).copy()
  s['Role']='Secondary'
  # Use the same physical junction length in secondary and primary representations.
  lengths=j[['Movie','frame_nb','track_id_bonds','Junction Length µm']].rename(columns={'track_id_bonds':'JunctionTrackID','Junction Length µm':'Length_um'})
  lengths=lengths.drop_duplicates(['Movie','frame_nb','JunctionTrackID'])
  s=s.merge(lengths,on=['Movie','frame_nb','JunctionTrackID'],how='left')
  # Distinct physical junctions per focal cell, role, frame. If multiple vertex
  # assignments disagree on sector, do not arbitrarily assign a sector.
  keep=['Movie','frame_nb','FocalID','JunctionTrackID','Role','Sector','DeltaLength_um','Length_um','ValidJunctionInterval']
  both=pd.concat([p[keep],s[keep]],ignore_index=True)
  both=both.dropna(subset=['FocalID','JunctionTrackID'])
  both['FocalID']=both.FocalID.astype('int64');both['JunctionTrackID']=both.JunctionTrackID.astype('int64')
  group=['Movie','frame_nb','FocalID','JunctionTrackID','Role']
  nsec=both.groupby(group).Sector.nunique(dropna=True)
  bad=nsec[nsec>1]
  if len(bad):
   ambiguities.extend([{'Movie':movie,'frame_nb':key[1],'FocalID':key[2],'JunctionTrackID':key[3],'Role':key[4]} for key in bad.index])
  both=both.sort_values(group).drop_duplicates(group,keep='first')
  if len(bad):
   keys=set(bad.index)
   mask=[tuple(row) in keys for row in both[group].itertuples(index=False,name=None)]
   both.loc[mask,'Sector']=None
  movie_events=ev[ev.Movie==movie]
  # Match every eligible focal junction observation to all events whose window contains it.
  eventframes=pd.concat([movie_events.assign(frame_nb=movie_events.OnsetFrame+offset,RelativeFrame=offset)
     for offset in range(-before,after+1)],ignore_index=True)
  matched=eventframes.merge(both,on=['Movie','FocalID','frame_nb'],how='left')
  onset=matched[matched.RelativeFrame==0][['BurstEventID','Role','JunctionTrackID','Sector','ValidJunctionInterval']].copy()
  onset=onset.rename(columns={'Sector':'OnsetSector','ValidJunctionInterval':'ValidAtOnset'})
  onset=onset.drop_duplicates(['BurstEventID','Role','JunctionTrackID'])
  matched=matched.merge(onset,on=['BurstEventID','Role','JunctionTrackID'],how='left')
  # Onset eligibility determines WHICH junction identities enter the roster.
  # Per-frame interval eligibility determines WHICH signed changes are valid.
  # The latter does not automatically suppress endpoint orientation.
  # Later invalid intervals remain in the seven-frame grid with missing
  # signed length change; they do not erase the onset-selected identity.
  # Only junctions eligible at onset enter the longitudinal roster. Build the
  # complete event x junction x relative-frame grid so absent frames are explicit.
  onset_valid=matched[(matched.RelativeFrame==0)&matched.ValidAtOnset.eq(True)&
      matched.OnsetSector.isin(['Anterior','Posterior','Lateral'])][
      ['BurstEventID','Movie','FocalID','OnsetFrame','Role','OnsetSector','JunctionTrackID','ValidAtOnset']].drop_duplicates()
  timeline=pd.concat([onset_valid.assign(RelativeFrame=offset,frame_nb=onset_valid.OnsetFrame+offset)
      for offset in range(-before,after+1)],ignore_index=True)
  values=matched[['BurstEventID','Role','JunctionTrackID','RelativeFrame','Length_um','DeltaLength_um','ValidJunctionInterval']].copy()
  values=values.drop_duplicates(['BurstEventID','Role','JunctionTrackID','RelativeFrame'])
  matched=timeline.merge(values,on=['BurstEventID','Role','JunctionTrackID','RelativeFrame'],how='left')
  matched['ValidJunctionInterval']=matched.ValidJunctionInterval.fillna(False).astype(bool)
  matched['EligibleDelta']=matched.ValidJunctionInterval & matched.DeltaLength_um.notna()
  matched['SignedDelta_um']=matched.DeltaLength_um.where(matched.EligibleDelta)
  # Add geometry ONLY after the frozen CM12 onset selection and de-duplication.
  # This merge must not alter junction eligibility or which duplicate is selected.
  matched=matched.merge(orient,on=['Movie','frame_nb','JunctionTrackID'],how='left',validate='many_to_one',sort=False)
  # Orientation is defined for a measured physical junction, irrespective of
  # eligibility of its frame-to-frame length delta. Missing geometry stays NaN.
  matched=matched.sort_values(['BurstEventID','Role','JunctionTrackID','RelativeFrame'])
  krot=['BurstEventID','Role','JunctionTrackID']
  theta=matched.JunctionOrientation_deg
  prev=matched.groupby(krot).JunctionOrientation_deg.shift(1)
  prevframe=matched.groupby(krot).RelativeFrame.shift(1)
  validstep=theta.notna() & prev.notna() & (matched.RelativeFrame-prevframe==1)
  # Resolve numerical ±90° boundary ambiguity with a stable, documented
  # +90° representative; retain a flag because direction is not identifiable.
  step,step_ambiguous=signed_undirected_rotation(theta,prev)
  matched['JunctionRotationStep_deg']=step.where(validstep)
  matched['RotationStep90Ambiguous']=step_ambiguous & validstep
  onsetangles=matched[matched.RelativeFrame.eq(0)][krot+['JunctionOrientation_deg']].rename(columns={'JunctionOrientation_deg':'OnsetOrientation_deg'})
  matched=matched.merge(onsetangles,on=krot,how='left')
  from_onset,from_onset_ambiguous=signed_undirected_rotation(matched.JunctionOrientation_deg,matched.OnsetOrientation_deg)
  valid_onset_angle=matched.JunctionOrientation_deg.notna() & matched.OnsetOrientation_deg.notna()
  matched['JunctionRotationFromOnset_deg']=from_onset.where(valid_onset_angle)
  matched['RotationFromOnset90Ambiguous']=from_onset_ambiguous & valid_onset_angle
  # Rotation uses the shortest 180°-periodic difference. At ±90° the sign
  # is physically ambiguous; the deterministic +90° representative prevents
  # small floating-point changes from reversing its sign. Missing steps
  # interrupt cumulative trajectories, never silently becoming zero.
  # Cumulative signed rotation, anchored to onset; missing step breaks the path.
  matched['CumulativeRotation_deg']=np.nan
  for _,ix in matched.groupby(krot,sort=False).indices.items():
   ordered=matched.iloc[ix].sort_values('RelativeFrame')
   frames=ordered.RelativeFrame.to_numpy();steps=ordered.JunctionRotationStep_deg.to_numpy()
   acc={0:0.0} if (frames==0).any() and pd.notna(ordered.loc[ordered.RelativeFrame.eq(0),'JunctionOrientation_deg'].iloc[0]) else {}
   for direction in (-1,1):
    pos=0
    while 0 in acc:
     nxt=pos+direction
     found=np.where(frames==nxt)[0]
     if len(found)==0:break
     if direction==1: step=steps[found[0]]
     else:
      prevloc=np.where(frames==pos)[0]
      step=-steps[prevloc[0]] if len(prevloc) else np.nan
     if not np.isfinite(step):break
     acc[nxt]=acc[pos]+step;pos=nxt
   for rf,value in acc.items():
    matched.loc[ordered.index[ordered.RelativeFrame.eq(rf)],'CumulativeRotation_deg']=value
  allrows.append(matched[['BurstEventID','Movie','FocalID','OnsetFrame','frame_nb','RelativeFrame','Role','OnsetSector',
      'JunctionTrackID','Length_um','SignedDelta_um','EligibleDelta','ValidAtOnset',
      'JunctionOrientation_deg','JunctionAcuteAngle_deg','JunctionRotationStep_deg',
      'JunctionRotationFromOnset_deg','CumulativeRotation_deg',
      'RotationStep90Ambiguous','RotationFromOnset90Ambiguous']])
  qc.append({'Movie':movie,'BurstEvents':len(movie_events),**raw_count[movie],
      'OnsetEligibleDistinctJunctions':int(matched[matched.RelativeFrame==0].shape[0]),
      'SecondarySectorAmbiguities':len(bad)})
  print(movie,'events',len(movie_events),'matched rows',len(matched),flush=True)
 long=pd.concat(allrows,ignore_index=True)
 if long.duplicated(['BurstEventID','Role','JunctionTrackID','RelativeFrame']).any():
  raise ValueError('Duplicate event/role/physical junction/relative-frame keys')
 write(long,out/'Burst_Junction_Measurements.csv')
 # Event-level, category-level means for F4: each physical junction equally weighted within an event.
 agg=long[long.EligibleDelta].groupby(['BurstEventID','Movie','FocalID','RelativeFrame','Role','OnsetSector']).agg(
  N_Junctions=('JunctionTrackID','nunique'),MeanSignedDelta_um=('SignedDelta_um','mean'),
  SumSignedDelta_um=('SignedDelta_um','sum')).reset_index()
 write(agg,out/'Junction_Event_RoleSector_Means.csv')
 # F5: select the largest positive motif-consistent onset contribution.
 # Lateral sectors have no assigned motif sign and are not dominance groups.
 # A single eligible junction is retained even if its contribution is zero;
 # the dominant identity is deterministic but its fraction is then undefined.
 # Ties at exact precision use the smallest junction track ID. The separate
 # Excel near-tie flag is a reporting/sensitivity choice, not Python selection.
 # F5: select largest contributor to *fixed characteristic motif direction* at frame 0.
 # No selection by subsequent trajectories, and never use opposite sign to inflate denominator.
 signs={('Primary','Anterior'):-1,('Primary','Posterior'):1,
        ('Secondary','Anterior'):1,('Secondary','Posterior'):-1}
 on=long[(long.RelativeFrame==0)&long.EligibleDelta].copy()
 on['MotifSign']=[signs.get((r,s),np.nan) for r,s in zip(on.Role,on.OnsetSector)]
 on=on[on.MotifSign.notna()].copy()
 on['MotifContribution_um']=(on.SignedDelta_um*on.MotifSign).clip(lower=0)
 group=['BurstEventID','Movie','FocalID','Role','OnsetSector']
 counts=on.groupby(group).agg(N_EligibleJunctions=('JunctionTrackID','nunique'),
   N_MotifContributors=('MotifContribution_um',lambda x:int((x>0).sum())),
   TotalMotifDeformation_um=('MotifContribution_um','sum'),
   NetSignedDeformation_um=('SignedDelta_um','sum')).reset_index()
 eligible_groups=counts[counts.N_EligibleJunctions>=1].copy()
 eligible_on=on.merge(eligible_groups[group],on=group,how='inner')
 # deterministic tie break: smallest track ID, with ties reported.
 eligible_on=eligible_on.sort_values(group+['MotifContribution_um','JunctionTrackID'],ascending=[True]*5+[False,True])
 winners=eligible_on.drop_duplicates(group,keep='first')[group+['JunctionTrackID','MotifContribution_um']].rename(columns={
    'JunctionTrackID':'DominantJunctionTrackID','MotifContribution_um':'LargestMotifContribution_um'})
 eligible_groups=eligible_groups.merge(winners,on=group,how='left')
 eligible_groups['DominanceFraction']=np.where(eligible_groups.TotalMotifDeformation_um>0,
   eligible_groups.LargestMotifContribution_um/eligible_groups.TotalMotifDeformation_um,np.nan)
 ties=eligible_on.merge(winners[group+['LargestMotifContribution_um']],on=group)
 tiecounts=ties[ties.MotifContribution_um.eq(ties.LargestMotifContribution_um)&ties.MotifContribution_um.gt(0)].groupby(group).size().rename('NTiedLargest').reset_index()
 eligible_groups=eligible_groups.merge(tiecounts,on=group,how='left');eligible_groups['NTiedLargest']=eligible_groups.NTiedLargest.fillna(0).astype(int)
 eligible_groups['DominanceDefined']=eligible_groups.TotalMotifDeformation_um>0
 eligible_groups['OnlyJunction']=eligible_groups.N_EligibleJunctions.eq(1)
 eligible_groups['HasOtherEligibleJunctions']=eligible_groups.N_EligibleJunctions.gt(1)
 eligible_groups['DominantMotifConsistent']=eligible_groups.LargestMotifContribution_um.gt(0)
 write(eligible_groups,out/'Junction_Dominance_Events.csv')
 selected=long.merge(eligible_groups[group+['DominantJunctionTrackID']],on=group,how='inner')
 selected=selected[selected.JunctionTrackID.eq(selected.DominantJunctionTrackID)].copy()
 write(selected,out/'Dominant_Junction_Trajectories.csv')
 qc=pd.DataFrame(qc)
 qc['MasterRows']=qc.Movie.map(long.groupby('Movie').size())
 qc['DominanceEligibleEvents']=qc.Movie.map(eligible_groups.groupby('Movie').size()).fillna(0).astype(int)
 qc['DominanceDefinedEvents']=qc.Movie.map(eligible_groups[eligible_groups.DominanceDefined].groupby('Movie').size()).fillna(0).astype(int)
 write(qc,out/'Internal_Junction_QC.csv')
 write(pd.DataFrame(ambiguities,columns=['Movie','frame_nb','FocalID','JunctionTrackID','Role']),out/'Ambiguous_Secondary_Sectors.csv')
 manifest={'movement_axis_source':str(axis_path),'movement_axis_sha256':sha(axis_path),
    'movement_axis_components':fixed_axes,
    'inputs':{p.name:sha(p) for p in sorted(inp.glob('*')) if p.is_file()},
    'cell_kinematics_sha256':sha(cr/'Cell_Kinematics_Enriched.csv'),
    'burst_events_sha256':sha(cr/'BurstEvents_Independent.csv'),
    'config':cfg,'code':'generate_junction_analysis.py',
    'important':'CM11 fixed axes; 1-pixel boundary eligibility; F4/F4a/F5 longitudinal and dominance outputs; ±90 degree steps mapped to +90 with ambiguity flags',
    'rotation_90_degree_tolerance_deg':1e-8,
    'rotation_90_degree_convention':'Ambiguous ±90° signed differences map to +90°; cumulative rotation uses these canonical steps'}
 (out/'manifest.json').write_text(json.dumps(manifest,indent=2))
 print(qc.to_string(index=False))
if __name__=='__main__':main()
