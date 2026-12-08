#!/bin/bash
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_muEff5_2026-12-07/figs; mkdir -p $L
export BJET_PURITY_VARIANT=csvV2__2D7bins BJET_NITER=opt
T=_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch
I=_noFlatJEU_fakeGeoOnly_pt7bins_noRecoFloor_normSep_noStitch
r(){ local d=$1 log=$2; shift 2; echo "[$(date +%T)] $log"; (cd $R/src/$d && root -l -b -q "$@" > $L/$log.txt 2>&1); }
r calculateJetsPerZ 15_bgrid "plotSpectrumPerZ_grid_PF.C(\"b\",\"PF_MBcaloMatched_JEUppCorr$T\")"
r calculateJetsPerZ 15_bgrid_smoothSys "plotSpectrumPerZ_grid_PF.C(\"b\",\"PF_MBcaloMatched_JEUppCorr${T}_smoothSys\")"
for s in "" _smoothSys; do
  r calculateBJetsPerZ 16${s}_results "plotResults_RZandDoubleRatio_PF.C(\"bayes\",\"$T$s\")"
  r calculateBJetsPerZ 17${s}_resultsRCP "plotResults_RCPandDoubleRatio_PF.C(\"$T$s\")"
  r calculateBJetsPerZ 18${s}_vsATLAS "plotBJetRZ_vsATLAS_PF.C(false,\"bayes\",true,true,\"$T$s\")"
  r calculateBJetsPerZ 19${s}_dblVsATLAS "plotDoubleRatio_vsATLAS_PF.C(\"bayes\",true,true,\"$T$s\")"
  r systematics 32${s}_sysBreakdown "plotSysBreakdown_PF.C(\"$I$s\",\"_bayes$T$s\")"
  r systematics 33${s}_sysTables "printSysSummaryTables_PF.C(\"$I$s\",\"_bayes$T$s\")"
done
r calculateJetsPerZ 40_RZSysBreakdown "plotRZSysBreakdown_PF.C(\"$T\",\"_csvV2_2D7bins_nIterOpt\")"
RU='gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
r calculateBJetsPerZ 60_bFraction "plotResults_bFraction_PF.C(\"${T}_smoothSys\")"
echo done
