#!/bin/bash
set -e
F=/home/clayton/Analysis/code/bJetRaaAnalysis/figures; A=$HOME/Analysis/AN-23-055/figures_updated/PF
BK=$A/archive_preLightDJ_2026-12-07; mkdir -p $BK
T=noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch
c(){ local src=$1 dst=$2; [ -e $A/$dst ] && { mkdir -p $BK/$(dirname $dst); cp -p $A/$dst $BK/$dst; }; mkdir -p $A/$(dirname $dst); cp $src $A/$dst; echo "  $dst"; }
# results (smoothSys = the AN's nominal band)
c $F/fullChain_PF_MBcaloMatched/14_fileTag/results_RZ_doubleRatio_PF_MBcaloMatched_JEUppCorr_${T}_smoothSys.pdf results/results_RZ_doubleRatio_PF_MBcaloMatched_JEUppCorr_$T.pdf
c $F/fullChain_PF_MBcaloMatched/14_fileTag/results_RCP_doubleRatio_PF_MBcaloMatched_JEUppCorr_${T}_smoothSys.pdf results/results_RCP_doubleRatio_PF_MBcaloMatched_JEUppCorr_$T.pdf
c $F/fullChain_PF_MBcaloMatched/14_fileTag/bJetRZ_vsATLAS_bJetRAA_PF_MBcaloMatched_JEUppCorr_${T}_smoothSys.pdf results/bJetRZ_vsATLAS_bJetRAA_PF_MBcaloMatched_JEUppCorr_$T.pdf
c $F/fullChain_PF_MBcaloMatched/14_fileTag/doubleRatio_vsATLAS_PF_MBcaloMatched_JEUppCorr_${T}_smoothSys_row.pdf results/doubleRatio_vsATLAS_PF_MBcaloMatched_JEUppCorr_${T}_row.pdf
c $F/bJetsPerZ_PFJets_dedicatedPurity/bJetFraction_PF_withSys_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt.pdf results/bJetFraction_PF_withSys_csvV2_2D7bins_nIterOpt.pdf
c $F/systematics/bJetsPerZ_PF_MBcaloMatched_${T}_smoothSys_spectra_grid.pdf results/bJetsPerZ_spectra_grid_7bins.pdf
D=PF_MBcaloMatched_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys
# systematics breakdowns
for q in bFraction bJetsPerZ doubleRatio RCP_b RCP_bOverIncl RZ_b; do c $F/systematics/sysBreakdown_PF_${q}_bayes_${T}_smoothSys.pdf sys/bJets/sysBreakdown_PF_${q}_bayes_$T.pdf; done
I=noFlatJEU_fakeGeoOnly_pt7bins_noRecoFloor_normSep_noStitch_smoothSys
for q in RZ_b doubleRatio bJetsPerZ; do c $F/systematics/tables/sysSummary_PF_${q}_bayes_${T}_smoothSys.tex sys/tables7bins/$q.tex; done
c $F/systematics/tables/sysSummary_PF_bPurity_csvV2_2D7bins_nIterOpt.tex sys/tables7bins/bPurity.tex
# per-source
for k in perSystem RCP RZ; do c $F/systematics/bPurity/bJetPuritySys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf sys/bPurity7bins/bJetPuritySys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf; done
for r in bGS light uncorr; do c $F/systematics/bPurity/bJetPuritySys_purity_PF_csvV2_2D7bins_nIterOpt_$r.pdf sys/bPurity7bins/bJetPuritySys_purity_PF_csvV2_2D7bins_nIterOpt_$r.pdf; done
c $F/systematics/bPurity/CSVv2/bPuritySys_CSVv2_2D7bins.pdf sys/bPurityCSVv2/bPuritySys_CSVv2_2D7bins.pdf
c $F/systematics/iterations/bJetIterSys_PF_csvV2_2D7bins_nIterOpt.pdf sys/iterations/bJetIterSys_PF_csvV2_2D7bins_nIterOpt.pdf
c $F/systematics/iterations/bJetIterSys_RZ_PF_csvV2_2D7bins_nIterOpt.pdf sys/iterations/bJetIterSys_RZ_PF_csvV2_2D7bins_nIterOpt.pdf
for k in perSystem ratios resolution; do c $F/systematics/JER/bJetJERSys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf sys/JER/bJetJERSys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf; done
for k in perSystem ratios; do c $F/systematics/JEU/bJetJESSys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf sys/JEU/bJetJESSys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf; done
P=$F/bPurity/PFJets_PbPb/csvV2
# chain
c $F/systematics/bJetChainSys_PFJets_pp_csvV2_2D7bins_nIterOpt.pdf bChain/bJetChainSys_PFJets_pp_csvV2_2D7bins_nIterOpt.pdf
for k in muonTagFrequency unfold_PFJets_pp_measuredVsUnfolded unfold_PFJets_pp_response; do s=$F/bJetSpectra/${k}_PFJets_pp_csvV2_2D7bins_nIterOpt.pdf; [ "$k" != muonTagFrequency ] && s=$F/bJetSpectra/${k}_csvV2_2D7bins_nIterOpt.pdf; c $s bChain/$(basename $s); done
for cl in 0to10pct 10to30pct 30to50pct 50to80pct; do c $F/bJetsPerZ_PFJets_dedicatedPurity_csvV2_2D7bins_nIterOpt/bJetUnfold_$cl.pdf bChain/bJetUnfold_${cl}_7bins.pdf; done
c $F/unfolding/closureMSE_bJets_PF_csvV2_2D7bins.pdf closure/closureMSE_bJets_PF_csvV2_2D7bins.pdf
c $F/unfolding/closureRatio_bJets_PF_csvV2_2D7bins.pdf closure/closureRatio_bJets_PF_csvV2_2D7bins.pdf
# purity
c $P/purity_2D_ppPbPb_7bins.pdf bPurity/CSVv2_2D/purity_2D_ppPbPb_7bins.pdf
for k in fits methods; do c $F/systematics/JEU/bJetJESShape_${k}_PF_7bins.pdf sys/JEU/bJetJESShape_${k}_PF_7bins.pdf; done
c $P/templateSurfaces/templateSurfaces_PbPb_C1.pdf bPurity/CSVv2/templateSurfaces_PbPb_C1.pdf
c $P/templateSurfaces/templateSurfaces_pp.pdf bPurity/CSVv2/templateSurfaces_pp.pdf
c $P/templateSurfaces/dataSurfaces_ppPbPb.pdf bPurity/CSVv2/dataSurfaces_ppPbPb.pdf
for s in pp PbPb_C1 PbPb_C2 PbPb_C3 PbPb_C4; do c $P/templateShapes/templateShapesByFlavor_${s}_ptRelCSVv2.pdf bPurity/templateShapes/templateShapesByFlavor_${s}_ptRelCSVv2.pdf; done
c $P/templateShapes/flavorShapesExample_150to200.pdf bPurity/templateShapes/flavorShapesExample_150to200.pdf
for f in $A/bPurity/surface/fitSurface_7bins/*.pdf; do n=$(basename $f); c $P/fitSurface_7bins/$n bPurity/surface/fitSurface_7bins/$n; done > /dev/null; echo "  fit surfaces"
c $P/purity_2D_ppPbPb_7bins_only2D_smoothMC.pdf bPurity/CSVv2_2D/purity_2D_ppPbPb_7bins_only2D_smoothMC.pdf
c $P/purityBGS/purityBGS_smooth_7bins_statW_surf.pdf sys/smoothing/purityBGS_smooth_7bins_statW.pdf
c $P/purityLightMult/purityLightMult_smooth_7bins_statW_env_surf.pdf sys/smoothing/purityCMult_smooth_7bins_statW_env.pdf
c $P/purityFakeMuJet/purityFakeMuJet_smooth_7bins_statW_env_surf.pdf sys/smoothing/purityFakeMuJet_smooth_7bins_statW_env.pdf
c $P/purityJESJER/purityJESJER_smooth_7bins_toys50_surf_JES.pdf sys/smoothing/purityJESJER_smooth_7bins_toys50_JES.pdf
c $P/purityJESJER/purityJESJER_smooth_7bins_toys50_surf_JER.pdf sys/smoothing/purityJESJER_smooth_7bins_toys50_JER.pdf
D2=PF_MBcaloMatched_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys
echo done
