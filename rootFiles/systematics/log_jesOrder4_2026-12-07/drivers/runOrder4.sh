#!/bin/bash
# 2026-12-07 VARIANT (not nominal): the 7-bin nominal with a FOURTH-order b-jet fit for the JES shape (BJET_JEU_ORDER=4).
# The inclusive uses the local fit, which the switch does not touch, so the nominal inclusive file is read.
set -e
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_jesOrder4_2026-12-07; S=$R/rootFiles/systematics
export BJET_PURITY_VARIANT=csvV2__2D7binsJESord4 BJET_NITER=opt BJET_JEU_ORDER=4
RU='gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
run(){ local log=$1; shift; echo "[$(date +%T)] $log"; root -l -b -q -e '#define BJET_PT_7BINS 1' -e "$RU" "$@" > $L/$log.txt 2>&1; }
cd $R/src/calculateBJetsPerZ
run 03_ppSpectrum 'constructBJetSpectrum_caloJets_pp.C("PFJets")'
run 04_ppUnfold 'unfoldBJetSpectrum_caloJets_pp.C("PFJets")'
run 05_ppMuEff 'correctMuonRecoEff_caloJets_pp.C("PFJets")'
run 06_ppTagFreq 'correctMuonTagFrequency_caloJets_pp.C("PFJets")'
T=_csvV2_2D7binsJESord4_nIterOpt
run 07_PbPbChain "bJetChain_caloJets_PbPb.C(\"dedicated\",\"PFJets\",\"\",\"\",\"_noFlatJEU_fakeGeoOnly_pt7bins\",\"$T\")"
run 08_bSys "bJetsPerZSys_PF_PbPb.C(true,\"PFJets\",true,\"_noFlatJEU_fakeGeoOnly_pt7bins\",\"_fakeGeoOnly$T\",\"$T\")"
B=$S/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly$T
cd $R/tools
{ root -l -b -q "dropSysSources.C(\"$B.root\",\"${B}_noRecoFloor.root\",\"recoFloor,incl_recoFloor\")"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor.root\",\"${B}_noRecoFloor_normSep.root\",\"muonEff,pubZYield,pubZAcc\",true)"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor_normSep.root\",\"${B}_noRecoFloor_normSep_noStitch.root\",\"incl_stitchWindow,incl_stitchNormStat\")"
  N=${B}_noRecoFloor_normSep_noStitch
  root -l -b -q "smoothSysSources.C(\"$N.root\",\"${N}_smoothSys.root\",\"bPurity\",300.)"; } > $L/09_drops.txt 2>&1
I=inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly
for x in "" _smoothSys; do ln -sf ${I}_pt7bins_noRecoFloor_normSep_noStitch$x.root $S/${I}${T}_noRecoFloor_normSep_noStitch$x.root; done
echo "[$(date +%T)] done"
