#!/bin/bash
# Rebuilds figures/systematics/systematics_7bins_overview.pdf (25 pages) from the nominal 7-bin, 80-300 GeV figures.
# Breakdown pages are the smoothSys ones (the AN band); per-source pages show the variations before smoothing.
set -e
cd ~/Analysis/code/bJetRaaAnalysis/figures
P=bPurity/PFJets_PbPb/csvV2; S=csvV2_2D7bins_nIterOpt
T=noFlatJEU_fakeGeoOnly_${S}_noRecoFloor_normSep_noStitch_smoothSys
I=noFlatJEU_fakeGeoOnly_pt7bins_noRecoFloor_normSep_noStitch_smoothSys
L=( systematics/bPurity/CSVv2/bPuritySys_CSVv2_2D7bins.pdf
    $P/purityJESJER/purityJESJER_smooth_7bins_toys50_surf_JES.pdf $P/purityJESJER/purityJESJER_smooth_7bins_toys50_surf_JER.pdf
    $P/purityBGS/purityBGS_smooth_7bins_statW_surf.pdf
    $P/purityLightMult/purityLightMult_smooth_7bins_statW_env_surf.pdf
    $P/purityFakeMuJet/purityFakeMuJet_smooth_7bins_statW_env_surf.pdf
    systematics/bJetChainSys_PFJets_pp_$S.pdf
    systematics/sysBreakdown_PF_inclJetsPerZ_$I.pdf
    systematics/sysBreakdown_PF_RZ_incl_$I.pdf )
for q in bJetsPerZ RZ_b doubleRatio bFraction RCP_b RCP_bOverIncl; do L+=( systematics/sysBreakdown_PF_${q}_bayes_$T.pdf ); done
L+=( systematics/RZSysBreakdown_PF_smoothSys.pdf )
for k in perSystem ratios; do L+=( systematics/JEU/bJetJESSys_${k}_PF_$S.pdf ); done
for k in resolution perSystem ratios; do L+=( systematics/JER/bJetJERSys_${k}_PF_$S.pdf ); done
for r in bGS light uncorr; do L+=( systematics/bPurity/bJetPuritySys_purity_PF_${S}_$r.pdf ); done
for k in perSystem RZ RCP; do L+=( systematics/bPurity/bJetPuritySys_${k}_PF_$S.pdf ); done
L+=( systematics/iterations/bJetIterSys_PF_$S.pdf )
A=systematics/archive_preTo300_2026-12-04; mkdir -p $A
[ -e systematics/systematics_7bins_overview.pdf ] && [ ! -e $A/systematics_7bins_overview.pdf ] && cp -p systematics/systematics_7bins_overview.pdf $A/
pdfunite "${L[@]}" systematics/systematics_7bins_overview.pdf
echo "${#L[@]} files -> $(pdfinfo systematics/systematics_7bins_overview.pdf | awk '/^Pages/{print $2}') pages"
