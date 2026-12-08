#!/bin/bash
# 2026-12-06 pubZAcc off (f_y uncertainty negligible, relUncFy = 0); rebuild as the lumi run. (PbPb luminosity = the published 1.696 nb^-1 (was our certified 1.689); N_MB / N_Z(PbPb) +0.41%.
# Rebuild inclusive (deck, pt7bins, fine) and the 7-bin b-jet nominal from the PbPb chain on.
set -e
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_pubZAccOff_2026-12-06; S=$R/rootFiles/systematics
export BJET_PURITY_VARIANT=csvV2__2D7bins BJET_NITER=opt
RU='gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
run(){ local log=$1; shift; echo "[$(date +%T)] $log"; root -l -b -q -e '#define BJET_PT_7BINS 1' -e "$RU" "$@" > $L/$log.txt 2>&1; }
cd $R/src/calculateJetsPerZ
run 10_incl_deck 'inclusiveJetsPerZSys_PF.C+(true,"MBcaloMatched","","","","plain",false,true,true,false,true)'
run 11_incl_7 'inclusiveJetsPerZSys_PF.C(true,"MBcaloMatched","","_pt7bins","","plain",false,true,true,false,true)'
BJET_INCL_FINEAXIS=1 run 12_incl_fine 'inclusiveJetsPerZSys_PF.C+(true,"MBcaloMatched","","","","plain",false,true,false,false,true)'
cd $R/tools
drops(){ local F=$1; { root -l -b -q "dropSysSources.C(\"$F.root\",\"${F}_noRecoFloor.root\",\"recoFloor\")"
  root -l -b -q "dropSysSources.C(\"${F}_noRecoFloor.root\",\"${F}_noRecoFloor_normSep.root\",\"pubZYield,pubZAcc\",true)"
  root -l -b -q "dropSysSources.C(\"${F}_noRecoFloor_normSep.root\",\"${F}_noRecoFloor_normSep_noStitch.root\",\"stitchNormStat,stitchWindow\")"; }; }
I=$S/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr
drops ${I}_noFlatJEU_fakeGeoOnly > $L/13_drops_deck.txt 2>&1
drops ${I}_noFlatJEU_fakeGeoOnly_pt7bins > $L/14_drops_7.txt 2>&1
drops ${I}_fineAxis_noFlatJEU_fakeGeoOnly > $L/15_drops_fine.txt 2>&1
for t in noFlatJEU_fakeGeoOnly noFlatJEU_fakeGeoOnly_pt7bins; do
  root -l -b -q "smoothSysSources.C(\"${I}_${t}_noRecoFloor_normSep_noStitch.root\",\"${I}_${t}_noRecoFloor_normSep_noStitch_smoothSys.root\",\"bPurity\")" >> $L/16_smooth_incl.txt 2>&1
done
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
