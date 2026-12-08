#!/bin/bash
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_lightDJNominal_2026-12-07/figs; mkdir -p $L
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
r calculateBJetsPerZ 41_chainSysPP "plotBJetChainSys_pp_PF.C(\"_csvV2_2D7bins_nIterOpt\")"
r systematics 42_bJES "plotBJetJESSys_PF.C(\"$T\",\"_csvV2_2D7bins_nIterOpt\",\"_csvV2_2D7bins_nIterOpt\")"
r systematics 43_bJER "plotBJetJERSys_PF.C()"
r systematics 44_bPur "plotBJetPuritySys_PF.C()"
r systematics 45_bIter "plotBJetIterSys_PF.C(\"../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr$T.root\",\"../../rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp_csvV2_2D7bins_nIterOpt.root\",2,\"_csvV2_2D7bins_nIterOpt\")"
r plots/unfolding 51_closureB "plotDataLikeClosure_PF.C(\"../../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root\",\"../../../rootFiles/unfoldTest/optimalIterations_bJets_PF_MCprior_csvV2_2D7bins.root\",\"_csvV2_2D7bins\")"
r systematics 52_purSys "plotBPuritySys_CSVv2_PF.C(\"_2D7bins\")"
r plots/bPurity 53_purity "plotPurity_2D_ppPbPb_PF.C(80.,300.,true)"
r plots/bPurity 54_purityOnly2D "plotPurity_2D_ppPbPb_PF.C(80.,300.,true,true,\"\",true)"
r calculateJetsPerZ 41b_RZSysBreakdownSmooth "plotRZSysBreakdown_PF.C(\"${T}_smoothSys\",\"_smoothSys\")"
r plots/bPurity 55_templateSurfaces "plotTemplateSurfaces_PF.C"
r plots/bPurity 56_templateShapes "plotTemplateShapesByFlavor_PF.C(0.54)"
r plots/bPurity 57_flavorExample "plotFlavorShapesExample_PF.C(150.,200.)"
r plots/bPurity 58_fitSurface -e '#define BJET_PT_7BINS 1' plotFitSurface_PF.C
echo "[$(date +%T)] JES shape"
bash $R/rootFiles/systematics/log_jesShape_2026-12-07/drivers/runMeasured.sh > $L/59_runMeasured.txt 2>&1
r systematics 60_jesShape "plotJESShapeMethods_PF.C"
bash $R/rootFiles/systematics/log_to300_2026-12-04/drivers/buildOverview.sh > $L/61_overview.txt 2>&1
echo done
