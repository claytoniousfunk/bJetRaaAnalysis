#!/bin/bash
# 2026-12-07 VARIANT (not nominal): PbPb analysis-muon-tag b responses. usage: runResp.sh <chain|closure|sys> <anaDiJet|anaComb|nominal>
set -e
R=/home/clayton/Analysis/code/bJetRaaAnalysis; S=$R/rootFiles/systematics; L=$S/log_pbpbResp_2026-12-07; mkdir -p $L/drivers
STEP=$1; V=$2
case $V in anaDiJet) TAG=RespDJ;; anaComb) TAG=RespComb;; esac
[ -n "$TAGOVR" ] && TAG=$TAGOVR
T=_csvV2_2D7bins${TAG}_nIterOpt
export BJET_PURITY_VARIANT=csvV2__2D7bins BJET_NITER=opt BJET_PBPB_RESP=$V
RU='gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
run(){ local log=$1; shift; echo "[$(date +%T)] $log $V"; root -l -b -q -e '#define BJET_PT_7BINS 1' -e "$RU" "$@" > $L/${log}_$V.txt 2>&1 || { tail -30 $L/${log}_$V.txt; exit 1; }; }
if [ $STEP = chain ]; then
  F=$R/figures/bJetsPerZ_PFJets_dedicatedPurity
  cp -a $F $F.keep
  cd $R/src/calculateBJetsPerZ
  run 07_PbPbChain "bJetChain_caloJets_PbPb.C(\"dedicated\",\"PFJets\",\"\",\"\",\"_noFlatJEU_fakeGeoOnly_pt7bins\",\"$T\")"
  rm -rf $F; mv $F.keep $F   # the chain's figure folder carries no tag: keep the nominal figures
elif [ $STEP = closure ]; then
  P=$R/rootFiles/MuTagMuTrigBJetSpectra/Data
  ln -sf bJetSpectrum_PFJets_pp_csvV2_2D7bins_nIterOpt.root $P/bJetSpectrum_PFJets_pp$T.root
  cd $R/src/unfoldTest
  run 05_nOpt "optimalIterations_bJets_PF_MCprior.C(0.,\"$T\")"
else
  cd $R/src/calculateBJetsPerZ
  run 08_bSys "bJetsPerZSys_PF_PbPb.C(true,\"PFJets\",true,\"_noFlatJEU_fakeGeoOnly_pt7bins\",\"_fakeGeoOnly$T\",\"$T\")"
  B=$S/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly$T
  cd $R/tools
  { root -l -b -q "dropSysSources.C(\"$B.root\",\"${B}_noRecoFloor.root\",\"recoFloor,incl_recoFloor\")"
    root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor.root\",\"${B}_noRecoFloor_normSep.root\",\"muonEff,pubZYield,pubZAcc\",true)"
    root -l -b -q "dropSysSources.C(\"${B}_noRecoFloor_normSep.root\",\"${B}_noRecoFloor_normSep_noStitch.root\",\"incl_stitchWindow,incl_stitchNormStat\")"
    N=${B}_noRecoFloor_normSep_noStitch
    root -l -b -q "smoothSysSources.C(\"$N.root\",\"${N}_smoothSys.root\",\"bPurity\",300.)"; } > $L/09_drops_$V.txt 2>&1
  I=inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly
  for x in "" _smoothSys; do ln -sf ${I}_pt7bins_noRecoFloor_normSep_noStitch$x.root $S/${I}${T}_noRecoFloor_normSep_noStitch$x.root; done
fi
cp "$0" $L/drivers/
echo "[$(date +%T)] done $STEP $V"
