#!/bin/bash
# 2026-12-07 VARIANT: buffer purities (60-80 GeV) from the surface fit. Not nominal.
set -e
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_directBuf_2026-12-07; S=$R/rootFiles/systematics
export BJET_PURITY_VARIANT=csvV2__2D7binsDirectBuf BJET_NITER=opt
RU='gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
run(){ local log=$1; shift; echo "[$(date +%T)] $log"; root -l -b -q -e '#define BJET_PT_7BINS 1' -e "$RU" "$@" > $L/$log.txt 2>&1; }
T=_csvV2_2D7binsDirectBuf_nIterOpt
cd $R/src/calculateBJetsPerZ
run 01_construct 'constructBJetSpectrum_caloJets_pp.C("PFJets")'
run 02_unfold    'unfoldBJetSpectrum_caloJets_pp.C("PFJets")'
run 03_muEff     'correctMuonRecoEff_caloJets_pp.C("PFJets")'
run 04_tagFreq   'correctMuonTagFrequency_caloJets_pp.C("PFJets")'
run 05_PbPbChain "bJetChain_caloJets_PbPb.C(\"dedicated\",\"PFJets\",\"\",\"\",\"_noFlatJEU_fakeGeoOnly_pt7bins\",\"$T\")"
run 06_bSys      "bJetsPerZSys_PF_PbPb.C(true,\"PFJets\",true,\"_noFlatJEU_fakeGeoOnly_pt7bins\",\"_fakeGeoOnly$T\",\"$T\")"
B=$S/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly$T
cd $R/tools
{ root -l -b -q "dropSysSources.C(\"$B.root\",\"${B}_noRecoFloor.root\",\"recoFloor,incl_recoFloor\")"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor.root\",\"${B}_noRecoFloor_normSep.root\",\"muonEff,pubZYield,pubZAcc\",true)"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor_normSep.root\",\"${B}_noRecoFloor_normSep_noStitch.root\",\"incl_stitchWindow,incl_stitchNormStat\")"; } > $L/07_drops.txt 2>&1
root -l -b -q "smoothSysSources.C(\"${B}_noRecoFloor_normSep_noStitch.root\",\"${B}_noRecoFloor_normSep_noStitch_smoothSys.root\",\"bPurity\",300.)" > $L/08_smoothSys.txt 2>&1
I=inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly
for s in "" _smoothSys; do
  ln -sf ${I}_pt7bins_noRecoFloor_normSep_noStitch$s.root $S/${I}${T}_noRecoFloor_normSep_noStitch$s.root
done
echo "[$(date +%T)] done"
