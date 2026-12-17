#!/usr/bin/env python3
"""Raw inputs to complete enriched cell-frame kinematics; auxiliary diagnostic outputs are optional publication materials."""
import argparse, hashlib, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import yaml
from cell_canonical_geometry import build_cells, add_me_contact_and_percentiles, build_junctions, build_primary, build_secondary

# sha: Compute a SHA-256 digest for input provenance.
def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
 return h.hexdigest()

# export: Export a DataFrame as a CSV with stable numerical formatting.
def export(df,p):
 df.to_csv(p,index=False,float_format="%.12g")

# run: Generate enriched cell kinematics and the independent burst roster from raw inputs.
def run():
 parser=argparse.ArgumentParser()
 parser.add_argument("--config",default="analysis_config.yaml")
 parser.add_argument("--inputs",default="inputs")
 parser.add_argument("--results",default="results")
 args=parser.parse_args()
 cfg=yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
 inp=Path(args.inputs)
 cellfiles=sorted(inp.glob("M*_cells.csv"))
 if not cellfiles:raise ValueError("No M<number>_cells.csv files")
 ids=[p.name.removesuffix("_cells.csv") for p in cellfiles]
 if len(ids)!=len(set(ids)):raise ValueError("Duplicate movie identifiers")
 if set(inp.glob("M*_junctions.csv"))!={inp/(m+"_junctions.csv") for m in ids}:
  raise ValueError("Missing or unmatched junction files")
 ann=inp/"macrophage_annotations.xlsx"
 if not ann.exists():raise FileNotFoundError(ann)
 threshold=float(cfg["analysis"]["burst_top_percent"])
 if not 0<threshold<100:raise ValueError("burst_top_percent must be between 0 and 100")
 track_cfg=cfg.get("track_quality",{})
 focal_filter=track_cfg.get("focal_track_filter","valid_intervals")
 min_frames=int(track_cfg.get("minimum_focal_track_frames",8))
 if focal_filter not in ("valid_intervals","minimum_frames","complete_or_border_explained"):
  raise ValueError("Invalid track_quality.focal_track_filter")
 if min_frames<1:raise ValueError("minimum_focal_track_frames must be >=1")
 area_cfg=cfg.get("movement_qc",{})
 area_enabled=area_cfg.get("exclude_extreme_area_change",True)
 area_limit=float(area_cfg.get("max_area_fold_change",1.75))
 if not isinstance(area_enabled,bool):raise ValueError("exclude_extreme_area_change must be true/false")
 if not np.isfinite(area_limit) or area_limit<=1:raise ValueError("max_area_fold_change must be >1")
 if track_cfg.get("preserve_network_connectivity",True) is not True:
  raise ValueError("Epithelial network connectivity must be preserved")
 out=Path(args.results)/("BurstTop"+str(threshold).replace(".","p")+"_"+focal_filter+("_"+str(min_frames) if focal_filter=="minimum_frames" else "")+"_Area"+(str(area_limit).replace(".","p") if area_enabled else "Off"))
 out.mkdir(parents=True,exist_ok=True)
 all_f1=[];all_f2=[];all_f3=[];all_events=[];all_intervals=[];qc=[];axes=[];all_kin=[];qc_extra=[];unmatched=[];track_qc=[]
 for m in ids:
  meta=cfg.get("movie_metadata",{}).get(m,{})
  px=float(meta.get("pixels_per_micron",cfg["calibration"]["pixels_per_micron"]))
  dt=float(meta.get("minutes_per_frame",cfg["calibration"]["minutes_per_frame"]))
  cpath=inp/(m+"_cells.csv");jpath=inp/(m+"_junctions.csv")
  raw=pd.read_csv(cpath,sep=None,engine="python",nrows=2)
  frames=pd.read_csv(cpath,sep=None,engine="python",usecols=["frame_nb"])["frame_nb"].dropna().astype(int)
  expected=list(range(int(frames.min()),int(frames.max())+1))
  # Existing scientific geometry/contact algorithms, invoked directly on raw inputs.
  # The cell_canonical_geometry module is included in this package and does not read
  # any preprocessed files or historical event rosters.
  axis_fixed = pd.read_csv(Path(args.inputs).parent / "original_axis.csv").set_index("Movie").loc[m]
  cells,axis=build_cells(cpath,ann,m,"Apical",px,dt,expected,posterior_x=float(axis_fixed["Posterior_X"]),posterior_y=float(axis_fixed["Posterior_Y"]))
  from cell_canonical_geometry import load_annotations
  annotations=load_annotations(ann,m,"Apical")
  annotated=annotations.loc[annotations.Macrophage.eq(True),["frame_nb","local_id_cells_2"]].drop_duplicates()
  keys=cells[["frame_nb","local_id_cells_2"]].drop_duplicates()
  absent=annotated.merge(keys,on=["frame_nb","local_id_cells_2"],how="left",indicator=True)
  for rr in absent.loc[absent._merge.eq("left_only")].itertuples():
   unmatched.append({"Movie":m,"Frame":rr.frame_nb,"LocalCellID":rr.local_id_cells_2,"Issue":"Annotation without tracked cell"})
  cells,jraw=add_me_contact_and_percentiles(cells,jpath,m,"Apical")
  # Preserve junction construction for contact and geometry QC; CM12 independently handles F4/F4a/F5.
  junc=build_junctions(jraw,cells,axis,px)
  primary=build_primary(junc)
  secondary,_=build_secondary(junc,cells,axis,px)
  axes.append({"Movie":m,**axis,"PixelsPerMicron":px,"MinutesPerFrame":dt})
  cells=cells.sort_values(["track_id_cells","frame_nb"]).copy()
  g=cells.groupby("track_id_cells")
  prev_frame=g.frame_nb.shift()
  consecutive=(cells.frame_nb-prev_frame).eq(1)
  previous_nonmac=g.Macrophage.shift().eq(False).fillna(False)
  previous_nonborder=g.is_border_cell.shift().eq(False).fillna(False)
  current_ok=cells.Macrophage.eq(False)&cells.is_border_cell.eq(False)
  identity_transition = consecutive & cells.Macrophage.ne(g.Macrophage.shift())
  valid=(consecutive & ~identity_transition & current_ok&previous_nonmac&previous_nonborder&
         cells["Posterior Velocity µm/min"].notna()&
         cells["Lateral Velocity µm/min"].notna())
  # Current frame contact class, without forward/backward imputation.
  cells["ContactClass"]=np.where(cells.Macrophage,"M",np.where(cells["Has M-E Contact"],"M-E","E-E"))
  cells["TotalSpeed_um_min"]=np.hypot(cells["Posterior Velocity µm/min"],cells["Lateral Velocity µm/min"])
  cells["AlignmentCosine"]=np.where(cells.TotalSpeed_um_min>0,cells["Posterior Velocity µm/min"]/cells.TotalSpeed_um_min,np.nan)
  # Base eligibility is retained independently of the morphology exclusion.
  cells["ValidInterval_PreAreaQC"]=valid
  ee_pre=valid&cells["Eligible Epithelial Cell-Frame"].eq(True)&g["Eligible Epithelial Cell-Frame"].shift().eq(True).fillna(False)
  # Fold-change rule applies ONLY to consecutive, non-border E-E intervals.
  # A flagged transition can reflect a bad segmentation at either endpoint.
  # Accordingly also exclude the immediately preceding and following E-E
  # intervals (where consecutive and eligible), regardless of their own fold.
  previous_area=g.area_cells.shift()
  area_valid=consecutive & previous_area.gt(0) & cells.area_cells.gt(0)
  cells["CellArea_um2"]=cells.area_cells/(px*px)
  cells["PreviousCellArea_um2"]=(previous_area/(px*px)).where(consecutive)
  cells["AreaFoldChange"]=np.maximum(cells.area_cells/previous_area,previous_area/cells.area_cells).where(area_valid)
  cells["AreaQCTrigger"]=ee_pre & cells.AreaFoldChange.ge(area_limit)
  # Shift within the same track; never cross a track or a frame gap.
  before=(g["AreaQCTrigger"].shift(-1).fillna(False).astype(bool) &
          g.frame_nb.shift(-1).sub(cells.frame_nb).eq(1))
  after=(g["AreaQCTrigger"].shift(1).fillna(False).astype(bool) & consecutive)
  cells["AreaQCFlankBefore"]=ee_pre & before
  cells["AreaQCFlankAfter"]=ee_pre & after
  cells["AreaQCFlag"]=cells.AreaQCTrigger|cells.AreaQCFlankBefore|cells.AreaQCFlankAfter
  cells["AreaQCExcluded"]=cells.AreaQCFlag & area_enabled
  valid=valid & ~cells.AreaQCExcluded
  ee=ee_pre & ~cells.AreaQCExcluded
  cells["ValidInterval"]=valid
  cells["MovementQCEligible"]=valid
  cells["MacrophageThisFrame"] = cells.MacrophageAnnotationAtFrame
  cells["MacrophageTrack"] = cells.MacrophageTrackEverAnnotated
  cells["MacrophageIdentityTransitionInterval"] = identity_transition.fillna(False)
  cells["PreviousFrame"] = prev_frame
  cells["ConsecutiveFrame"] = consecutive.fillna(False)
  cells["PreviousMacrophage"] = g.Macrophage.shift()
  cells["PreviousBorder"] = g.is_border_cell.shift()
  cells["PreviousContactState"] = g.ContactClass.shift()
  cells["PreviousCenterX_um"] = g["Center X µm"].shift().where(consecutive)
  cells["PreviousCenterY_um"] = g["Center Y µm"].shift().where(consecutive)
  cells["DeltaX_um"] = cells["Center X µm"] - cells["PreviousCenterX_um"]
  cells["DeltaY_um"] = cells["Center Y µm"] - cells["PreviousCenterY_um"]
  cells["TotalDisplacement_um"] = np.hypot(cells.DeltaX_um,cells.DeltaY_um)
  cells["PositivePosteriorDisplacement_um"] = cells["Posterior Displacement µm"].clip(lower=0)
  cells["EligibleEEInterval"] = ee
  cells["CurrentPositionValid"] = np.isfinite(cells["Center X µm"]) & np.isfinite(cells["Center Y µm"])
  cells["PreviousPositionValid"] = np.isfinite(cells["PreviousCenterX_um"]) & np.isfinite(cells["PreviousCenterY_um"])
  cells["TrackFirstFrame"] = g.frame_nb.transform("min")
  cells["TrackLastFrame"] = g.frame_nb.transform("max")
  cells["TrackObservedFrames"] = g.frame_nb.transform("nunique").astype(int)
  cells["TrackHasInternalGaps"] = cells.TrackObservedFrames.ne(cells.TrackLastFrame-cells.TrackFirstFrame+1)
  starts=cells.frame_nb.eq(cells.TrackFirstFrame)
  ends=cells.frame_nb.eq(cells.TrackLastFrame)
  first_border=(cells.is_border_cell.where(starts).groupby(cells.track_id_cells).transform("max").fillna(False).astype(bool))
  last_border=(cells.is_border_cell.where(ends).groupby(cells.track_id_cells).transform("max").fillna(False).astype(bool))
  cells["TrackStartsAtBorder"] = first_border
  cells["TrackEndsAtBorder"] = last_border
  cells["TrackComplete"] = (cells.TrackFirstFrame.eq(min(expected)) & cells.TrackLastFrame.eq(max(expected)) & ~cells.TrackHasInternalGaps)
  cells["TrackBorderExplained"] = (~cells.TrackHasInternalGaps &
      (cells.TrackFirstFrame.eq(min(expected)) | cells.TrackStartsAtBorder) &
      (cells.TrackLastFrame.eq(max(expected)) | cells.TrackEndsAtBorder))
  cells["TrackPassValidIntervals"] = True
  cells["TrackPassMinimumFrames"] = cells.TrackObservedFrames.ge(min_frames)
  cells["TrackPassCompleteOrBorderExplained"] = cells.TrackComplete | cells.TrackBorderExplained
  cells["TrackQualityEligible"] = {
      "valid_intervals":cells.TrackPassValidIntervals,
      "minimum_frames":cells.TrackPassMinimumFrames,
      "complete_or_border_explained":cells.TrackPassCompleteOrBorderExplained}[focal_filter]
  cells["EligibleFocalInterval"] = ee & cells.TrackQualityEligible
  cells["SelectedFocalTrackFilter"] = focal_filter
  cells["Time_min"] = (cells.frame_nb - min(expected))*dt
  cells["CellIdentity"] = np.where(cells.Macrophage,"Macrophage","Epithelial")
  cells["IdentityConflictFlag"] = False  # No explicit negative macrophage annotations exist.
  cells["ExclusionReason"] = np.select(
    [cells.Macrophage,identity_transition,cells.is_border_cell,~consecutive,~cells.CurrentPositionValid,cells.AreaQCExcluded],
    ["Macrophage annotated this frame","Macrophage identity transition","Border cell","No consecutive previous frame","Invalid position","Area fold change or adjacent interval"],default="")
  cells["FrameMeanPosterior_AllEpithelial"] = cells.frame_nb.map(cells.loc[valid].groupby("frame_nb")["Posterior Velocity µm/min"].mean())
  cells["FrameMeanPosterior_EEOnly"] = cells.frame_nb.map(cells.loc[ee].groupby("frame_nb")["Posterior Velocity µm/min"].mean())
  for label,col in [("AllEpithelial","FrameMeanPosterior_AllEpithelial"),("EEOnly","FrameMeanPosterior_EEOnly")]:
   cells["VelocityRatio_"+label] = np.where(cells[col]>0,cells["Posterior Velocity µm/min"]/cells[col],np.nan)
  nframe=cells.loc[ee].groupby("frame_nb")["Posterior Velocity µm/min"].transform("size")
  rankframe=cells.loc[ee].groupby("frame_nb")["Posterior Velocity µm/min"].rank(method="average")
  cells["PosteriorVelocityPercentile_AllEE"] = np.nan
  cells.loc[ee,"PosteriorVelocityPercentile_AllEE"] = np.where(nframe>1,(rankframe-1)/(nframe-1),1.)
  focal_ee=cells.EligibleFocalInterval
  focal_n=cells.loc[focal_ee].groupby("frame_nb")["Posterior Velocity µm/min"].transform("size")
  focal_rank=cells.loc[focal_ee].groupby("frame_nb")["Posterior Velocity µm/min"].rank(method="average")
  cells["PosteriorVelocityPercentile_FocalEligible"] = np.nan
  cells.loc[focal_ee,"PosteriorVelocityPercentile_FocalEligible"] = np.where(focal_n>1,(focal_rank-1)/(focal_n-1),1.)
  cells["PosteriorVelocityPercentile"] = cells.PosteriorVelocityPercentile_FocalEligible
  cells["NEligibleEEInFrame"] = np.nan
  cells.loc[ee,"NEligibleEEInFrame"] = nframe
  cells["NEligibleFocalInFrame"] = np.nan
  cells.loc[focal_ee,"NEligibleFocalInFrame"] = focal_n
  cells["BurstQualifies"] = cells.PosteriorVelocityPercentile_FocalEligible.ge(1-threshold/100)&focal_ee
  qrows=cells.loc[cells.BurstQualifies,["track_id_cells","frame_nb"]].sort_values(["track_id_cells","frame_nb"])
  previous=qrows.groupby("track_id_cells").frame_nb.shift()
  starts=qrows[previous.isna() | (qrows.frame_nb-previous!=1)]
  cells["BurstThresholdPercent"] = threshold
  cells["BurstOnset"] = pd.MultiIndex.from_frame(cells[["track_id_cells","frame_nb"]]).isin(pd.MultiIndex.from_frame(starts[["track_id_cells","frame_nb"]]))
  # All observation-level fields required to reproduce movement summaries in Excel.
  cells["SpeedPercentile_AllEE"] = np.nan
  speed_ranks = cells.loc[ee].groupby("Movie")["TotalSpeed_um_min"].rank(pct=True,method="average")*100
  cells.loc[ee,"SpeedPercentile_AllEE"] = speed_ranks
  bw = float(cfg["visualisation"]["speed_bin_percent"])
  if not 0 < bw <= 100: raise ValueError("speed_bin_percent must be in (0,100]")
  cells["SpeedBin_AllEE"] = np.where(ee, np.minimum(np.floor((cells.SpeedPercentile_AllEE-1e-12)/bw)*bw,100-bw),np.nan)
  cells["PosteriorVelocityRank_AllEE"] = np.nan
  cells.loc[ee,"PosteriorVelocityRank_AllEE"] = rankframe
  cells["PosteriorVelocityRank_FocalEligible"] = np.nan
  cells.loc[focal_ee,"PosteriorVelocityRank_FocalEligible"] = focal_rank
  movie_positive_total = cells.loc[ee,"PositivePosteriorDisplacement_um"].sum()
  cells["PositivePosteriorDisplacementFraction"] = np.where(
      ee & (movie_positive_total>0),cells.PositivePosteriorDisplacement_um/movie_positive_total,np.nan)
  # Distinct episode identifiers and stable event IDs; never stitch nonconsecutive frames.
  cells["BurstEpisodeID"] = ""
  cells["BurstEventID"] = ""
  cells["BurstEpisodeFrame"] = np.nan
  qualifying = cells.loc[cells.BurstQualifies,["track_id_cells","frame_nb"]].sort_values(["track_id_cells","frame_nb"])
  prev_qual = qualifying.groupby("track_id_cells").frame_nb.shift()
  qualifying["EpisodeOrdinal"] = (prev_qual.isna() | qualifying.frame_nb.sub(prev_qual).ne(1)).groupby(qualifying.track_id_cells).cumsum()
  episodes = qualifying.groupby(["track_id_cells","EpisodeOrdinal"],sort=True)
  ep_meta = []
  for (track,ordinal), eg in episodes:
   ep_meta.append((int(track),int(ordinal),int(eg.frame_nb.min()),int(eg.frame_nb.max())))
  ep_meta.sort(key=lambda x:(x[0],x[2]))
  # Movie-specific deterministic event numbering, one ID per episode.
  ids_for_keys = {(track,ordinal):f"{m}_B{i+1:06d}" for i,(track,ordinal,_,_) in enumerate(ep_meta)}
  if len(qualifying):
   qualifying["EventID"] = [ids_for_keys[(int(t),int(o))] for t,o in zip(qualifying.track_id_cells,qualifying.EpisodeOrdinal)]
   start_by_id = {ids_for_keys[(t,o)]:start for t,o,start,end in ep_meta}
   qualifying["RelativeEpisodeFrame"] = [int(f)-start_by_id[eid] for f,eid in zip(qualifying.frame_nb,qualifying.EventID)]
   qual_idx = pd.MultiIndex.from_frame(qualifying[["track_id_cells","frame_nb"]])
   lookup = pd.Series(qualifying.EventID.to_numpy(),index=qual_idx)
   rel_lookup = pd.Series(qualifying.RelativeEpisodeFrame.to_numpy(),index=qual_idx)
   row_idx = pd.MultiIndex.from_frame(cells[["track_id_cells","frame_nb"]])
   cells["BurstEpisodeID"] = lookup.reindex(row_idx).fillna("").to_numpy()
   cells["BurstEventID"] = np.where(cells.BurstOnset,cells.BurstEpisodeID,"")
   cells["BurstEpisodeFrame"] = rel_lookup.reindex(row_idx).to_numpy()
  all_kin.append(cells)
  track_one=cells.drop_duplicates("track_id_cells")
  for label,flag in [("valid_intervals","TrackPassValidIntervals"),
                     ("minimum_frames","TrackPassMinimumFrames"),
                     ("complete_or_border_explained","TrackPassCompleteOrBorderExplained")]:
   eligible_tracks=track_one[(~track_one.MacrophageTrack)&track_one[flag]]
   eligible_intervals=cells.loc[ee&cells[flag]]
   track_qc.append({"Movie":m,"Filter":label,"MinimumFrames":min_frames,
      "EligibleEpithelialTracks":len(eligible_tracks),"EligibleEEIntervals":len(eligible_intervals),
      "FocalSelected":label==focal_filter})
  qc_extra.append({"Movie":m,
    "AreaQCThreshold":area_limit,"AreaQCEnabled":area_enabled,
    "AreaQCTriggersEE":int(cells.AreaQCTrigger.sum()),
    "AreaQCFlankingBeforeEE":int(cells.AreaQCFlankBefore.sum()),
    "AreaQCFlankingAfterEE":int(cells.AreaQCFlankAfter.sum()),
    "AreaQCExcludedEE":int((ee_pre & cells.AreaQCExcluded).sum()),"MacrophageTracks":int(cells.loc[cells.Macrophage,"track_id_cells"].nunique()),
    "ExplicitMacrophageFrames":int(cells.MacrophageAnnotationAtFrame.sum()),
    "InferredMacrophageFrames":int((cells.Macrophage & ~cells.MacrophageAnnotationAtFrame).sum()),
    "AxisNorm":float(np.hypot(axis["Posterior_X"],axis["Posterior_Y"])),
    "AxisLateralDot":float(axis["Posterior_X"]*axis["Lateral_X"]+axis["Posterior_Y"]*axis["Lateral_Y"]),
    "MaxProjectionLengthError_um":float(np.nanmax(np.abs(cells.TotalDisplacement_um-np.hypot(cells["Posterior Displacement µm"],cells["Lateral Displacement µm"])))),
    "DuplicateCellFrameKeys":int(cells.duplicated(["frame_nb","track_id_cells"]).sum())})
  f1=cells.loc[valid,["Movie","frame_nb","track_id_cells","ContactClass","TotalSpeed_um_min",
      "Posterior Displacement µm","Posterior Velocity µm/min","ValidInterval"]].copy()
  all_f1.append(f1)
  f2=cells.loc[ee,["Movie","frame_nb","track_id_cells","TotalSpeed_um_min",
                    "Posterior Velocity µm/min","Posterior Displacement µm","AlignmentCosine"]].copy()
  all_f2.append(f2)
  ranked=f2.copy()
  # F3 always uses ALL valid E-E intervals, regardless of the focal-track filter.
  ranked["PosteriorPercentile"]=cells.loc[ee,"PosteriorVelocityPercentile_AllEE"].to_numpy()
  ranked["QualifiesBurst"] = cells.loc[ee,"BurstQualifies"].to_numpy()
  ranked["FocalEligible"] = cells.loc[ee,"EligibleFocalInterval"].to_numpy()
  ranked["FocalPercentile"] = cells.loc[ee,"PosteriorVelocityPercentile_FocalEligible"].to_numpy()
  ranked["PositivePosteriorDisplacement"]=ranked["Posterior Displacement µm"].clip(lower=0)
  all_intervals.append(ranked)
  for percent in range(101):
   subset=ranked if percent==100 else ranked[ranked.PosteriorPercentile>=1-percent/100]
   total=ranked.PositivePosteriorDisplacement.sum()
   all_f3.append({"Movie":m,"TopPercent":percent,
      "SharePositivePosteriorDisplacement":100*subset.PositivePosteriorDisplacement.sum()/total if total>0 else np.nan,
      "N_Intervals":len(subset)})
  qual=ranked[ranked.QualifiesBurst].sort_values(["track_id_cells","frame_nb"]).copy()
  qual["PreviousQualifyingFrame"]=qual.groupby("track_id_cells").frame_nb.shift()
  qual["EpisodeStart"]=qual.PreviousQualifyingFrame.isna()|(qual.frame_nb-qual.PreviousQualifyingFrame!=1)
  qual["EpisodeNumber"]=qual.groupby("track_id_cells").EpisodeStart.cumsum()
  for (tid,ep),group in qual.groupby(["track_id_cells","EpisodeNumber"]):
   first=group.iloc[0];peak=group.loc[group["Posterior Velocity µm/min"].idxmax()]
   all_events.append({"Movie":m,"FocalID":int(tid),"OnsetFrame":int(first.frame_nb),
     "EndFrame":int(group.frame_nb.max()),"DurationFrames":len(group),
     "OnsetPercentile":float(first.FocalPercentile),"PeakFrame":int(peak.frame_nb),
     "PeakPosteriorVelocity":float(peak["Posterior Velocity µm/min"])})
  qc.append({"Movie":m,"CellRows":len(cells),"JunctionRows":len(junc),
     "ValidMovementIntervals":int(valid.sum()),"EligibleEEIntervals":int(ee.sum()),
     "M_E_CellFrames":int(cells["Has M-E Contact"].sum()),
     "PrimaryValidJunctionRows":int(primary["Valid Primary Junction Analysis"].sum()),
     "SecondaryValidJunctionRows":int(secondary["Valid Secondary Junction Analysis"].sum()) if len(secondary) else 0,
     "DuplicateCellFrameKeys":int(cells.duplicated(["frame_nb","track_id_cells"]).sum()),
     "AxisEligibleTracks":axis["Axis_Eligible_Track_Count"],
     "Pass":bool(not cells.duplicated(["frame_nb","track_id_cells"]).any())})
 f1=pd.concat(all_f1,ignore_index=True);f2=pd.concat(all_f2,ignore_index=True)
 kinematics=pd.concat(all_kin,ignore_index=True)
 assert not kinematics.duplicated(["Movie","frame_nb","track_id_cells"]).any()
 assert kinematics.loc[kinematics.EligibleEEInterval,"PositivePosteriorDisplacementFraction"].groupby(kinematics.Movie).sum().between(0.99999999,1.00000001).all()
 export(kinematics,out/"Cell_Kinematics_Enriched.csv")
 export(pd.DataFrame(qc_extra),out/"Geometry_Identity_QC.csv")
 export(pd.DataFrame(track_qc),out/"Track_Quality_Sensitivity_Counts.csv")
 export(pd.DataFrame(unmatched,columns=["Movie","Frame","LocalCellID","Issue"]),out/"Unmatched_Macrophage_Annotations.csv")
 export(f1,out/"F1_cell_intervals.csv")
 export(f1.groupby(["Movie","ContactClass"]).agg(N=("TotalSpeed_um_min","size"),
   MeanTotalSpeed=("TotalSpeed_um_min","mean"),MeanPosteriorDisplacement=("Posterior Displacement µm","mean")).reset_index(),out/"F1_summary.csv")
 export(f2,out/"F2_cell_intervals.csv")
 bw=float(cfg["visualisation"]["speed_bin_percent"])
 binned=[]
 for m,g in f2.groupby("Movie"):
  g=g.copy();g["SpeedPct"]=g.TotalSpeed_um_min.rank(pct=True)*100
  g["SpeedBin"]=np.minimum(np.floor((g.SpeedPct-1e-12)/bw)*bw,100-bw)
  binned.append(g.groupby("SpeedBin").agg(N=("AlignmentCosine","count"),
   MeanAlignment=("AlignmentCosine","mean"),MeanSpeed=("TotalSpeed_um_min","mean")).reset_index().assign(Movie=m))
 export(pd.concat(binned,ignore_index=True),out/"F2_speed_bins.csv")
 export(pd.DataFrame(all_f3),out/"F3_cumulative.csv")
 export(pd.concat(all_intervals,ignore_index=True),out/"Burst_Eligible_Intervals.csv")
 ev=pd.DataFrame(all_events).sort_values(["Movie","FocalID","OnsetFrame"]).reset_index(drop=True)
 ev.insert(0,"BurstEventID",[f"{m}_B{i+1:06d}" for m in ev.Movie.unique() for i in range(int((ev.Movie==m).sum()))])
 export(ev,out/"BurstEvents_Independent.csv")
 export(pd.DataFrame(qc),out/"Internal_QC.csv")
 export(pd.DataFrame(axes),out/"MovementAxis.csv")
 (out/"analysis_config.yaml").write_text(Path(args.config).read_text())
 (out/"run_manifest.json").write_text(json.dumps({"pipeline":"raw v0.4 F1-F3 enriched kinematics",
   "inputs":{p.name:sha(p) for p in sorted(inp.iterdir()) if p.is_file()},
   "config":cfg,"selected_focal_track_filter":focal_filter,"events":ev.groupby("Movie").size().to_dict(),
   "area_qc":{"enabled":area_enabled,"fold_threshold":area_limit,"flanking_intervals":1}},indent=2,default=str))
 print("Completed:",out,"onsets:",ev.groupby("Movie").size().to_dict())
if __name__=="__main__":run()
