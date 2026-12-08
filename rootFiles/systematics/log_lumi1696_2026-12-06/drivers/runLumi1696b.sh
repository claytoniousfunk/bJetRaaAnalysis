#!/bin/bash
# 2026-12-06 second pass: the 7-bin inclusive needs the interpreted macro (BJET_PT_7BINS is not seen by ACLiC); rebuild it and everything after
set -e
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_lumi1696_2026-12-06; S=$R/rootFiles/systematics
export BJET_PURITY_VARIANT=csvV2__2D7bins BJET_NITER=opt
RU='gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
run(){ local log=$1; shift; echo "[$(date +%T)] $log"; root -l -b -q -e '#define BJET_PT_7BINS 1' -e "$RU" "$@" > $L/$log.txt 2>&1; }
cd $R/src/calculateJetsPerZ
run 11_incl_7 'inclusiveJetsPerZSys_PF.C(true,"MBcaloMatched","","_pt7bins","","plain",false,true,true,false,true)'
cd $R/tools
I=$S/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr; F=${I}_noFlatJEU_fakeGeoOnly_pt7bins
{ root -l -b -q "dropSysSources.C(\"$F.root\",\"${F}_noRecoFloor.root\",\"recoFloor\")"
  root -l -b -q "dropSysSources.C(\"${F}_noRecoFloor.root\",\"${F}_noRecoFloor_normSep.root\",\"pubZYield,pubZAcc\",true)"
  root -l -b -q "dropSysSources.C(\"${F}_noRecoFloor_normSep.root\",\"${F}_noRecoFloor_normSep_noStitch.root\",\"stitchNormStat,stitchWindow\")"; } > $L/14_drops_7.txt 2>&1
root -l -b -q "smoothSysSources.C(\"${F}_noRecoFloor_normSep_noStitch.root\",\"${F}_noRecoFloor_normSep_noStitch_smoothSys.root\",\"bPurity\")" > $L/16b_smooth_incl7.txt 2>&1
cd $R/src/calculateBJetsPerZ
run 25_PbPbChain 'bJetChain_caloJets_PbPb.C("dedicated","PFJets","","","_noFlatJEU_fakeGeoOnly_pt7bins","_csvV2_2D7bins_nIterOpt")'
run 26_bSys 'bJetsPerZSys_PF_PbPb.C(true,"PFJets",true,"_noFlatJEU_fakeGeoOnly_pt7bins","_fakeGeoOnly_csvV2_2D7bins_nIterOpt","_csvV2_2D7bins_nIterOpt")'
B=$S/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt
cd $R/tools
{ root -l -b -q "dropSysSources.C(\"$B.root\",\"${B}_noRecoFloor.root\",\"recoFloor,incl_recoFloor\")"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor.root\",\"${B}_noRecoFloor_normSep.root\",\"muonEff,pubZYield,pubZAcc\",true)"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor_normSep.root\",\"${B}_noRecoFloor_normSep_noStitch.root\",\"incl_stitchWindow,incl_stitchNormStat\")"; } > $L/27_drops.txt 2>&1
root -l -b -q "smoothSysSources.C(\"${B}_noRecoFloor_normSep_noStitch.root\",\"${B}_noRecoFloor_normSep_noStitch_smoothSys.root\",\"bPurity\",300.)" > $L/28_smoothSys.txt 2>&1
echo "[$(date +%T)] done"
