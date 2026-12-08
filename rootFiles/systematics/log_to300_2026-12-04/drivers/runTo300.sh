#!/bin/bash
# 2026-12-04: 7-bin b nominal reported at 80-300 GeV (overflow [300,500]), N opt 2/2/2/1
set -e
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_to300_2026-12-04; S=$R/rootFiles/systematics
export BJET_PURITY_VARIANT=csvV2__2D7bins BJET_NITER=opt
RU='gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
run(){ local log=$1; shift; echo "[$(date +%T)] $log"; root -l -b -q -e '#define BJET_PT_7BINS 1' -e "$RU" "$@" > $L/$log.txt 2>&1; }
cd $R/src/calculateBJetsPerZ
run 21_ppSpectrum 'constructBJetSpectrum_caloJets_pp.C("PFJets")'
run 22_ppUnfold 'unfoldBJetSpectrum_caloJets_pp.C("PFJets")'
run 23_ppMuEff 'correctMuonRecoEff_caloJets_pp.C("PFJets")'
run 24_ppTagFreq 'correctMuonTagFrequency_caloJets_pp.C("PFJets")'
run 25_PbPbChain 'bJetChain_caloJets_PbPb.C("dedicated","PFJets","","","_noFlatJEU_fakeGeoOnly_pt7bins","_csvV2_2D7bins_nIterOpt")'
run 26_bSys 'bJetsPerZSys_PF_PbPb.C(true,"PFJets",true,"_noFlatJEU_fakeGeoOnly_pt7bins","_fakeGeoOnly_csvV2_2D7bins_nIterOpt","_csvV2_2D7bins_nIterOpt")'
B=$S/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt
cd $R/tools
{ root -l -b -q "dropSysSources.C(\"$B.root\",\"${B}_noRecoFloor.root\",\"recoFloor,incl_recoFloor\")"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor.root\",\"${B}_noRecoFloor_normSep.root\",\"muonEff,pubZYield,pubZAcc\",true)"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor_normSep.root\",\"${B}_noRecoFloor_normSep_noStitch.root\",\"incl_stitchWindow,incl_stitchNormStat\")"; } > $L/27_drops.txt 2>&1
root -l -b -q "smoothSysSources.C(\"${B}_noRecoFloor_normSep_noStitch.root\",\"${B}_noRecoFloor_normSep_noStitch_smoothSys.root\",\"bPurity\",300.)" > $L/28_smoothSys.txt 2>&1
cd $R/src/unfoldTest
run 29_nOpt 'optimalIterations_bJets_PF_MCprior.C(0., "_csvV2_2D7bins")'
echo "[$(date +%T)] done"
