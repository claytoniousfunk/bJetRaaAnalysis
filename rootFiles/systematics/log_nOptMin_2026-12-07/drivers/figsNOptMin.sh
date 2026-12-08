#!/bin/bash
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_nOptMin_2026-12-07/figs; mkdir -p $L
export BJET_PURITY_VARIANT=csvV2__2D7bins BJET_NITER=opt
T=_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch
I=_noFlatJEU_fakeGeoOnly_pt7bins_noRecoFloor_normSep_noStitch
r(){ local d=$1 log=$2; shift 2; echo "[$(date +%T)] $log"; (cd $R/src/$d && root -l -b -q "$@" > $L/$log.txt 2>&1); }
r calculateJetsPerZ 15_bgrid "plotSpectrumPerZ_grid_PF.C(\"b\",\"PF_MBcaloMatched_JEUppCorr$T\")"
for s in "" _smoothSys; do
  r calculateBJetsPerZ 16${s}_results "plotResults_RZandDoubleRatio_PF.C(\"bayes\",\"$T$s\")"
  r calculateBJetsPerZ 17${s}_resultsRCP "plotResults_RCPandDoubleRatio_PF.C(\"$T$s\")"
  r calculateBJetsPerZ 18${s}_vsATLAS "plotBJetRZ_vsATLAS_PF.C(false,\"bayes\",true,true,\"$T$s\")"
  r calculateBJetsPerZ 19${s}_dblVsATLAS "plotDoubleRatio_vsATLAS_PF.C(\"bayes\",true,true,\"$T$s\")"
  r systematics 32${s}_sysBreakdown "plotSysBreakdown_PF.C(\"$I$s\",\"_bayes$T$s\")"
  r systematics 33${s}_sysTables "printSysSummaryTables_PF.C(\"$I$s\",\"_bayes$T$s\")"
done
r calculateBJetsPerZ 23_noUnfold "plotDoubleRatio_noUnfold_PF.C()"
r calculateJetsPerZ 40_RZSysBreakdown "plotRZSysBreakdown_PF.C(\"$T\",\"_csvV2_2D7bins_nIterOpt\")"
r systematics 42_bJES "plotBJetJESSys_PF.C(\"$T\",\"_csvV2_2D7bins_nIterOpt\",\"_csvV2_2D7bins_nIterOpt\")"
r systematics 43_bJER "plotBJetJERSys_PF.C()"
r systematics 44_bPur "plotBJetPuritySys_PF.C()"
r systematics 45_bIter "plotBJetIterSys_PF.C(\"../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr$T.root\",\"../../rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp_csvV2_2D7bins_nIterOpt.root\",2,\"_csvV2_2D7bins_nIterOpt\")"
D=PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys
r calculateJetsPerZ 60_inclGrid "plotRZ_grid_PF.C(\"incl\",\"PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys\",-1.,\"grid\")"
r calculateJetsPerZ 61_inclOverlay "plotRZ_grid_PF.C(\"incl\",\"PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys\",-1.,\"overlay\")"
r calculateJetsPerZ 62_inclVsPub "plotRZ_vsPublished_grid_PF.C(\"PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys\")"
r calculateJetsPerZ 63_inclSpectra "plotSpectrumPerZ_grid_PF.C(\"incl\",\"PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys\")"
r calculateBJetsPerZ 41_chainSysPP "plotBJetChainSys_pp_PF.C(\"_csvV2_2D7bins_nIterOpt\")"
r plots/unfolding 50_closureIncl "plotDataLikeClosure_PF.C()"
r plots/unfolding 51_closureB "plotDataLikeClosure_PF.C(\"../../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root\",\"../../../rootFiles/unfoldTest/optimalIterations_bJets_PF_MCprior_csvV2_2D7bins.root\",\"_csvV2_2D7bins\")"
r systematics 70_inclIter "plotIterSys_PF.C()"
r systematics 71_inclJER "plotJERSys_PF.C()"
r systematics 72_inclJEU "plotJEUSys_PF.C()"
r systematics 73_inclRespStat "plotRespStatSys_PF.C()"
r systematics 74_JEUcorrVsUncorr "plotJEUppCorrVsUncorr_PF.C()"
echo done
