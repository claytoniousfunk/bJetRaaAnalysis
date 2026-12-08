#!/bin/bash
# 2026-12-07: comparison run only. The 7-bin nominal with the JES shift applied to the MEASURED spectra
# (BJET_JEU_SHAPE=measured), under separate tags, for plotJESShapeMethods_PF.C. Nominal files untouched.
set -e
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_anaRespNominal_2026-12-07/jesShape; mkdir -p $L; S=$R/rootFiles/systematics; M=$S/measuredShape_2026-12-07
export BJET_PURITY_VARIANT=csvV2__2D7binsJESmeas BJET_NITER=opt BJET_JEU_SHAPE=measured
RU='gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
run(){ local log=$1; shift; echo "[$(date +%T)] $log"; root -l -b -q -e '#define BJET_PT_7BINS 1' -e "$RU" "$@" > $L/$log.txt 2>&1; }
cd $R/src/calculateJetsPerZ
run 01_incl 'inclusiveJetsPerZSys_PF.C(true,"MBcaloMatched","","_pt7binsJESmeas","","plain",false,true,true,false,true)'
I=$S/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_pt7binsJESmeas
cd $R/tools
{ root -l -b -q "dropSysSources.C(\"$I.root\",\"${I}_noRecoFloor.root\",\"recoFloor\")"
  root -l -b -q "dropSysSources.C(\"${I}_noRecoFloor.root\",\"${I}_noRecoFloor_normSep.root\",\"pubZYield,pubZAcc\",true)"
  root -l -b -q "dropSysSources.C(\"${I}_noRecoFloor_normSep.root\",\"${I}_noRecoFloor_normSep_noStitch.root\",\"stitchNormStat,stitchWindow\")"; } > $L/02_dropsIncl.txt 2>&1
cd $R/src/calculateBJetsPerZ
run 03_ppSpectrum 'constructBJetSpectrum_caloJets_pp.C("PFJets")'
run 04_ppUnfold 'unfoldBJetSpectrum_caloJets_pp.C("PFJets")'
run 05_ppMuEff 'correctMuonRecoEff_caloJets_pp.C("PFJets")'
run 06_ppTagFreq 'correctMuonTagFrequency_caloJets_pp.C("PFJets")'
T=_csvV2_2D7binsJESmeas_nIterOpt
run 07_PbPbChain "bJetChain_caloJets_PbPb.C(\"dedicated\",\"PFJets\",\"\",\"\",\"_noFlatJEU_fakeGeoOnly_pt7binsJESmeas\",\"$T\")"
run 08_bSys "bJetsPerZSys_PF_PbPb.C(true,\"PFJets\",true,\"_noFlatJEU_fakeGeoOnly_pt7binsJESmeas\",\"_fakeGeoOnly$T\",\"$T\")"
B=$S/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly$T
cd $R/tools
{ root -l -b -q "dropSysSources.C(\"$B.root\",\"${B}_noRecoFloor.root\",\"recoFloor,incl_recoFloor\")"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor.root\",\"${B}_noRecoFloor_normSep.root\",\"muonEff,pubZYield,pubZAcc\",true)"
  root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor_normSep.root\",\"${B}_noRecoFloor_normSep_noStitch.root\",\"incl_stitchWindow,incl_stitchNormStat\")"; } > $L/09_drops.txt 2>&1
# the comparison file under the nominal name, in its own folder
cp ${B}_noRecoFloor_normSep_noStitch.root $M/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch.root
cd $R/src/unfoldTest
unset BJET_JEU_SHAPE BJET_PURITY_VARIANT
run 10_jeuShiftMC 'jeuShiftMC_bJets_PF.C'
echo "[$(date +%T)] done"
