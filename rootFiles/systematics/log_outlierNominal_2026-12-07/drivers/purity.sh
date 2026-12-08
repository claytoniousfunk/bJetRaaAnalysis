#!/bin/bash
# 2026-12-07: heavy-weight light jets removed (option 1). Same recipe as log_outlierNominal_2026-12-07.
# (recipe of the 2026-11-22 surface nominal + 300-500 buffer + direct 60-80 GeV buffers).
set -e
R=/home/clayton/Analysis/code/bJetRaaAnalysis; L=$R/rootFiles/systematics/log_outlierNominal_2026-12-07; S=$R/rootFiles/systematics
unset BJET_SS_ENGINE BJET_PH_LIGHT BJET_PH_LIGHT_OUTLIERS BJET_PURITY_VARIANT BJET_NITER
D7='#define BJET_PT_7BINS 1'; SF='#define PURITY_FIT_SURFACE 1'
log(){ echo "[$(date +%T)] $1"; }
cd $R/src/systematics
log 01_nominal; root -l -b -q -e "$D7" 'systematics_simpleSurface_PF.C("nominal")' > $L/01_nominal.txt 2>&1
cd $R/src/plots/bPurity
log 02_bGS;       root -l -b -q -e "$D7" -e "$SF" 'refitPurityCMult_PF.C(0, "_csvV2_2D7bins4cat", "bGS")' > $L/02_bGS.txt 2>&1
log 03_lightMult; root -l -b -q -e "$D7" -e "$SF" 'refitPurityCMult_PF.C(0, "_csvV2_2D7bins4cat", "lightMult", true)' > $L/03_lightMult.txt 2>&1
log 04_fakeMuJet; root -l -b -q -e "$D7" -e "$SF" 'refitPurityCMult_PF.C(0, "_csvV2_2D7bins4cat", "fakeMuJet", true)' > $L/04_fakeMuJet.txt 2>&1
log 06_migToys;   root -l -b -q -e "$D7" -e "$SF" 'refitPurityJESJER_migrate_PF.C(-1., 50)' > $L/06_migToys.txt 2>&1
log 07_smoothJES; root -l -b -q 'smoothPurityJESJER_PF.C("_7bins_toys50_surf", "_csvV2_2D7bins4cat")' > $L/07_smoothJES.txt 2>&1
log 08_base;      root -l -b -q 'makeSurfacePurityFiles7bins_PF.C("_csvV2_2D7bins4cat", "_csvV2_2D7binsSurfBase")' > $L/08_base.txt 2>&1
cd $R/src/systematics
log 09_swap
{ root -l -b -q 'replacePuritySources_PF.C("_csvV2_2D7binsSurfBase", "_csvV2_2D7binsSurfS1", "purityBGS_smooth_PF_7bins_statW_surf.root", "bGS")'
  root -l -b -q 'replacePuritySources_PF.C("_csvV2_2D7binsSurfS1", "_csvV2_2D7binsSurfS2", "purityLightMult_smooth_PF_7bins_statW_env_surf.root", "cMult")'
  root -l -b -q 'replacePuritySources_PF.C("_csvV2_2D7binsSurfS2", "_csvV2_2D7binsSurfS3", "purityFakeMuJet_smooth_PF_7bins_statW_env_surf.root", "fakeMuJet")'
  root -l -b -q 'replacePuritySources_PF.C("_csvV2_2D7binsSurfS3", "_csvV2_2D7binsSurfAll", "purityJESJER_smooth_PF_7bins_toys50_surf.root", "JEU,JER")'; } > $L/09_swap.txt 2>&1
log 10_install
for b in bPuritySys_total_PFJets_pp bPuritySys_PFJets_PbPb; do
  cp $S/${b}_csvV2_2D7binsSurfAll.root $S/${b}_csvV2_2D7binsSurfMinuit.root
  cp $S/${b}_csvV2_2D7binsSurfAll.root $S/${b}_csvV2_2D7bins.root
  root -l -b -q "$S/log_to300_2026-12-04/drivers/setBuf300.C(\"$S/${b}_csvV2_2D7bins.root\")" >> $L/10_buf300.txt 2>&1
done
cd $R/src/plots/bPurity
log 11_lowPt;   root -l -b -q -e "$D7" studySurfaceFitLowPt_PF.C > $L/11_lowPt.txt 2>&1
log 12_directBuf; root -l -b -q makeDirectBufferPurityFiles_PF.C > $L/12_directBuf.txt 2>&1
log 13_install; root -l -b -q $S/log_directBufNominal_2026-12-07/drivers/install.C > $L/13_install.txt 2>&1
log done
