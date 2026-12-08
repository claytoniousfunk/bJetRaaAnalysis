#!/bin/bash
set -e
F=/home/clayton/Analysis/code/bJetRaaAnalysis/figures; A=$HOME/Analysis/AN-23-055/figures_updated/PF
BK=$A/archive_preNOptMin_2026-12-07; mkdir -p $BK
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
c $F/systematics/inclJetsPerZ_${D}_PbPbOverPP_grid_JEUppCorr.pdf results/inclRZ_grid.pdf
c $F/systematics/inclJetsPerZ_${D}_PbPbOverPP_overlay_JEUppCorr.pdf results/inclRZ_overlay.pdf
c $F/systematics/inclJetsPerZ_${D}_vsPublished_grid_JEUppCorr.pdf inclusive/inclRZ_vsPublished_grid.pdf
c $F/systematics/inclJetsPerZ_${D}_spectra_grid.pdf inclusive/inclJetsPerZ_spectra_grid.pdf
# systematics breakdowns
for q in bFraction bJetsPerZ doubleRatio RCP_b RCP_bOverIncl RZ_b; do c $F/systematics/sysBreakdown_PF_${q}_bayes_${T}_smoothSys.pdf sys/bJets/sysBreakdown_PF_${q}_bayes_$T.pdf; done
I=noFlatJEU_fakeGeoOnly_pt7bins_noRecoFloor_normSep_noStitch_smoothSys
c $F/systematics/sysBreakdown_PF_inclJetsPerZ_$I.pdf sys/summary/sysBreakdown_PF_inclJetsPerZ.pdf
c $F/systematics/sysBreakdown_PF_RZ_incl_$I.pdf sys/summary/sysBreakdown_PF_RZ_incl.pdf
c $F/systematics/tables/sysSummary_PF_RZ_incl_$I.tex sys/tables/RZ_incl.tex
c $F/systematics/tables/sysSummary_PF_inclJetsPerZ_$I.tex sys/tables/inclJetsPerZ.tex
for q in RZ_b doubleRatio bJetsPerZ; do c $F/systematics/tables/sysSummary_PF_${q}_bayes_${T}_smoothSys.tex sys/tables7bins/$q.tex; done
c $F/systematics/tables/sysSummary_PF_bPurity_csvV2_2D7bins_nIterOpt.tex sys/tables7bins/bPurity.tex
# per-source
c $F/systematics/iterations/bJetIterSys_PF_csvV2_2D7bins_nIterOpt.pdf sys/iterations/bJetIterSys_PF_csvV2_2D7bins_nIterOpt.pdf
c $F/systematics/iterations/bJetIterSys_RZ_PF_csvV2_2D7bins_nIterOpt.pdf sys/iterations/bJetIterSys_RZ_PF_csvV2_2D7bins_nIterOpt.pdf
for k in perSystem ratios resolution; do c $F/systematics/JER/bJetJERSys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf sys/JER/bJetJERSys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf; done
for k in perSystem ratios; do c $F/systematics/JEU/bJetJESSys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf sys/JEU/bJetJESSys_${k}_PF_csvV2_2D7bins_nIterOpt.pdf; done
# chain
c $F/systematics/bJetChainSys_PFJets_pp_csvV2_2D7bins_nIterOpt.pdf bChain/bJetChainSys_PFJets_pp_csvV2_2D7bins_nIterOpt.pdf
for k in muonTagFrequency unfold_PFJets_pp_measuredVsUnfolded unfold_PFJets_pp_response; do s=$F/bJetSpectra/${k}_PFJets_pp_csvV2_2D7bins_nIterOpt.pdf; [ "$k" != muonTagFrequency ] && s=$F/bJetSpectra/${k}_csvV2_2D7bins_nIterOpt.pdf; c $s bChain/$(basename $s); done
for cl in 0to10pct 10to30pct 30to50pct 50to80pct; do c $F/bJetsPerZ_PFJets_dedicatedPurity_csvV2_2D7bins_nIterOpt/bJetUnfold_$cl.pdf bChain/bJetUnfold_${cl}_7bins.pdf; done
# purity
# inclusive closure and per-source (N_opt changed)
c $F/unfolding/dataLikeClosure_ratio_PF.pdf closure/dataLikeClosure_ratio_PF.pdf
c $F/unfolding/dataLikeClosure_mse_PF.pdf closure/dataLikeClosure_mse_PF.pdf
c $F/unfolding/closureMSE_bJets_PF_csvV2_2D7bins.pdf closure/closureMSE_bJets_PF_csvV2_2D7bins.pdf
c $F/unfolding/closureRatio_bJets_PF_csvV2_2D7bins.pdf closure/closureRatio_bJets_PF_csvV2_2D7bins.pdf
for k in shifts RZ; do c $F/systematics/iterations/iterSys_${k}_PF.pdf sys/iterations/iterSys_${k}_PF.pdf; done
for k in resolution shifts RZ; do c $F/systematics/JER/JERSys_${k}_PF.pdf sys/JER/JERSys_${k}_PF.pdf; done
for k in shifts RZ dataShape; do c $F/systematics/JEU/JEUSys_${k}_PF.pdf sys/JEU/JEUSys_${k}_PF.pdf; done
c $F/systematics/JEU/JEU_ppCorrVsUncorr_ratios_PF.pdf sys/JEU/JEU_ppCorrVsUncorr_ratios_PF.pdf
for k in input toys result; do c $F/systematics/responseStat/respStatSys_${k}_PF.pdf sys/responseStat/respStatSys_${k}_PF.pdf; done
echo done
