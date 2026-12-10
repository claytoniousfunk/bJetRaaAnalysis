# bJetRaaAnalysis — working notes

PbPb b-jet R_AA via muon-tagged jets. CMS, 5.02 TeV. The open question driving
most current work: PbPb 10-30% looks identical to 0-10% in the jets-per-Z /
PbPb-over-pp ratio, which should not happen.

## Layout

| path | what |
|---|---|
| `src/scanning/PbPb/PbPb_pfCandAnalyzer.C` | main PbPb scan (PF candidates, FastJet, mixed events) |
| `src/scanning/PbPb/PbPb_scan.C`, `src/scanning/pp/pp_scan.C` | the non-pfCand scans |
| `headers/AnalysisSetup/` | physics constants (`common.h`), `pseudoJets.h` for mixing/FastJet knobs |
| `headers/config/config_PbPb.h` | run-time flags (filters, triggers, jet-collection overrides) |
| `headers/plotting/` | shared plot helpers — **use these, do not re-paste** |
| `src/plots/` | plotting macros, one per figure family |
| `rootFiles/scanningOuput/` | scan outputs — **note the typo, "Ouput" not "Output"** |
| `figures/` | output figures (gitignored) |

**Before writing a macro for a measurement, read the reuse rules and the
measurement → macro index:** @MACROS.md

Presentations live outside the repo: `~/Documents/nuclear/GroupMeeting/2026/`
with figures in `../figures/<date>/`.

## Conventions

- **Figures are PDF.** PNG only as a throwaway for inline viewing.
- **No triangle markers.** Centre-symmetric only: circle, square, diamond, cross.
- **Colour-blind safe.** Okabe-Ito for series, kViridis/kCividis for 2D maps.
  Both are in `headers/plotting/plotStyle.h` — include it rather than pasting hex.
- **Linear axes** unless there is a reason; a log axis hides negative bins,
  which are usually the thing worth seeing.
- **Commits carry no Claude authorship trailer.**
- `bJetMuonTaggingAnalysis` (the sibling repo) is **read-only**. Fix things here.

## Shared headers — prefer these

```cpp
#include "../../../headers/plotting/coarseCent.h"   // class mapping, slice sums
#include "../../../headers/plotting/plotStyle.h"    // palette, markers, rebinning
#include "../../../headers/plotting/ratioPanel.h"   // ratio + pad splitting
#include "../../../headers/functions/divideByBinwidth.h"
```

Before these existed the coarse-class mapping was duplicated in 31 macros and
the Okabe-Ito hex codes in 52. The same ratio-panel bug was then written twice
independently. Older macros still carry local copies; leave them unless you are
already editing one.

## Traps that have cost real time

**Trigger gating and the matching denominator.** `h_vz` is filled *before*
`evtTriggerDecision` is computed, so it counts every event. A numerator gated on
`evtTriggerDecision` must be divided by `h_vz_triggerOn`, not `h_vz`. The
trigger fraction is 0.120 in 0-10% and 0.025 in 50-80%, so the error does not
cancel across centrality. Currently gated: `h_mixedMuonPtRel_recoJetPt`,
`h_realMuonPtRel_mixedFastJetPt`, `h_muonDR_inclusiveClosestJet_triggerOn`, the
data `..._triggerOn` histograms, and anything requiring `hasFastJetRecoMuonTag`.
Ungated: `h_muonDR_inclusiveClosestJet`, `h_fastJetMuonDR_inclusiveClosestFastJet`,
the injection-study histograms.

**ptRel does not depend on the jet pT scale.** `getPtRel` divides by `|jet|²`,
so the magnitude cancels; only the jet *direction* and the muon momentum matter.
A raw-vs-JEC change moves which jets land in a pT window, not the ptRel values.

**`TH1::Rebin` with an edge array returns a NEW histogram** and leaves the
original alone. Release it or it leaks per call. Every edge must land on an
existing bin boundary of the input.

**Variable bin widths need `Scale(1,"width")` before drawing**, or a wide bin
reads as a tall one — and do it *after* any integrals, which are counts.

**`FindBin(hi)` returns the bin that starts at `hi`.** Use `FindBin(hi - 1e-6)`
for a window upper edge, or every window is silently one bin too wide.

**Scan generation matters.** Several 2026-09-08 commits changed what existing
histograms contain (jet pT axis raw→JEC, tagging muon last→leading). Files from
different generations must not be compared.

Scans from 2026-09-09 onward carry a `provenance` TNamed recording the git hash,
whether the tree was dirty, and every config flag that changes the output:

```
root -l file.root
provenance->GetTitle()
```

For older files, the marker for the post-2026-09-08 generation is the presence
of `h_mixedMuonPtRel_recoJetPt`, which is booked unconditionally and is simply
empty in a same-event scan. `plotFastJetMuonPtRel_sameVsMixedEvent_coarseCent.C`
uses that marker to refuse mismatched pairs.

**`scanningOuput`** is misspelled in the repo. Paths will fail silently if you
"correct" it.

## Z normalization

Since 2026-11-09 the nominal N_Z is the **published** CMS Z yield converted with
the luminosity, not our own Z->mumu count: PbPb from PRL 127 (2021) 102002,
pp from the 5.02 TeV total cross section times the |y_Z| < 2.1 fraction
(0.763, Pythia 8). Everything is in `headers/publishedData/CMS_ZYield_5p02TeV.h`.
`BJET_NZ_SOURCE=own` restores our count (outputs `_ownNZ`).
Since 2026-12-04 (user) the AN no longer mentions our own count at all: the published N_Z is used without
cross-checks there (own-count appendix dropped from the build; the code switch and studies stay in the repo). N_Z cancels in the
double ratio R_Z(b)/R_Z(incl). `calculateJetsPerZ.cc` and the legacy calo chains
still use our own count.
Since 2026-12-06 (user: "brush this small difference under the rug") the PbPb luminosity of the N_Z conversion is the
published 1.696 nb^-1 (`lumiAA` in `CMS_ZYield_5p02TeV.h`, was our certified 1.689): PbPb N_Z and R_Z(incl), R_Z(b) x0.9959
(0.41%), pp, double ratio, R_CP and the b fraction unchanged. Rebuilt: inclusive deck, `_pt7bins`, `_fineAxis` (+ drops, smoothSys) and the
7-bin b nominal (PbPb chain, systematics, drops, smoothSys); drivers and logs `rootFiles/systematics/log_lumi1696_2026-12-06/`,
backups `backup_2026-12-06_preLumi1696/`. The 7-bin inclusive step must run interpreted (no `+`), ACLiC does not see
`BJET_PT_7BINS`. The `_to200` files, the other tags and `inclusiveJetRAA_PF.C` outputs still carry 1.689. AN updated.
Since 2026-12-06 (user) the f_y uncertainty (pubZAcc, 1.3%) is NEGLIGIBLE and not propagated: `pubZ::relUncFy()` returns 0
(`BJET_FY_UNC=1` restores it); central values unchanged, pp R_Z / b per Z normalization 1.62 -> 0.95% (R_Z incl 7.46 / 4.94 /
3.89 / 3.76%). Same chain rebuilt, logs `rootFiles/systematics/log_pubZAccOff_2026-12-06/`, backups `backup_2026-12-06_prePubZAccOff/`. AN updated.

## N_opt = MSE minimum

Since 2026-12-07 (user: "take N_opt to be the minimum of the MSE instead of the plateau idea") the Bayes N of every
tilted-truth closure is the ABSOLUTE MSE MINIMUM (`optimalN()` in `headers/functions/dataDrivenPrior.h`; was the 5% plateau
`plateauN()`, 2026-11-05 to 12-07; `BJET_NOPT_RULE=plateau` restores it). b jets unchanged (minimum = plateau: pp 2, PbPb
2 / 2 / 2 / 1, no lower minimum to N = 50). Inclusive (derived inside `inclusiveJetsPerZSys_PF.C`): pp 2, PbPb 11 / 6 / 4 / 2
from 0-10 to 50-80% (was 6 / 5 / 3 / 2). Inclusive R_Z within 3%, double ratio within 3% (0-10%), 0-10% double-ratio total
syst. 14-29 -> 17-32% (smoothSys; inclusive JES / JER at 80-100 GeV). Rebuilt: inclusive deck, `_pt7bins`, `_fineAxis`
(+ drops, smoothSys), PbPb chain, 7-bin b systematics (+ drops, smoothSys); drivers and logs
`rootFiles/systematics/log_nOptMin_2026-12-07/`, backups `backup_2026-12-07_preNOptMin/`. AN updated.

## PbPb fakes as a fraction (inclusive jets)

Since 2026-12-10 (user: "fake subtraction should be derived from fakeJet / allJet (no-calo-match-requirement), and applied to
caloJetMatched minbias (for now)"; "at 60 GeV") the PbPb combinatorial jets are removed as a FRACTION: f(pT) = forest-CS fake estimate
/ ALL plain-PF MinBias jets (2026-10-05 scan, no calo match), both per MinBias event of the class, and the calo-matched MinBias
spectrum is scaled by 1 - f (the fakeJets source scales f by 1 +- fakeNC). Before, the absolute estimate was subtracted from the
calo-matched spectrum. `fakeFracOn()` / `applyFakeFrac()` in `inclusiveJetsPerZSys_PF.C`; `BJET_INCL_FAKE=sub` = the subtraction
(nominal classes only: slice modes and the leak-removed fit always subtract). Inclusive reco floor stays 60 GeV: switch
`inclRecoFloor()` in `purityVariant.h`, `BJET_INCL_FLOOR=0` = no floor, which breaks central PbPb (the calo-matched MinBias keeps
13-48% of the jets at 20-60 GeV in 0-10%, the calo-matched P+H response about 85%; 0-10% R_Z(incl) x0.1-1.5 at 80-180 GeV,
`log_inclNoFloor_2026-12-10/41_RZincl_threeWays.txt`; with the subtraction the data even go negative below 25-45 GeV). b-jet floor
60 unchanged. Effect: R_Z(incl) 0-10% x0.92 / 0.95 / 0.99 / 1.03 / 1.04 / 0.99 / 0.98 at 80 / 90 / 100 / 110 / 130 / 150 / 180 GeV,
10-30% within 0.6%, 30-80% within 0.1%; double ratio 0-10% x1.09 / 1.06 at 80-100 GeV, x0.96-0.98 at 110-150 GeV; inclusive
0-10% N_opt 11 -> 12 (N = 13). Rebuilt: inclusive deck, `_pt7bins`, `_fineAxis` (+ drops, smoothSys), PbPb chain, 7-bin b
systematics (+ drops, smoothSys); drivers and logs `rootFiles/systematics/log_fakeFrac_2026-12-10/`, backups
`backup_2026-12-10_preFakeFrac/`. Figures, overview PDF and the AN updated the same day (drivers `figs.sh`, `cpAN.sh`; new AN figure
`fig:fakeJetSubtraction` = `src/plots/jetPt/plotFakeJetFraction_plainMB_PF.C`; AN figures before in `figures_updated/PF/archive_preFakeFrac_2026-12-10/`).

## PbPb N = N_opt + 1

Since 2026-12-10 (user: "make it nominal", 60 GeV floor) every PbPb class unfolds with ONE ITERATION MORE than the MSE minimum
(`nOptPbPbPlus()` in `headers/functions/purityVariant.h`; `BJET_NOPT_PLUS1=0` = the MSE minimum, same output names). pp keeps
N_opt. Inclusive PbPb 12 / 7 / 5 / 3 (0-10 ... 50-80%; was 11 / 6 / 4 / 2; 13 / 7 / 5 / 3 with the fake fraction, same day), b PbPb 3 / 3 / 3 / 2 (was 2 / 2 / 2 / 1); the unfolding
non-closure (`unfoldingBias`) and the N +- 1 iterations source are taken at the new N. b non-closure on R_Z(b) 0-10% 1.0-5.8 -> 2.5%
(flat), 10-30% 2.0-4.9 -> 1.8%; R_Z(b) and double ratio 0-10% x0.94-0.98 at 80-200 GeV, other classes within 3% (50-80% 200-300 GeV
x1.10); R_Z(incl) within 1.3%. Rebuilt: inclusive deck, `_pt7bins`, `_fineAxis` (+ drops, smoothSys), PbPb chain, 7-bin b systematics
(+ drops, smoothSys), b closure; drivers and logs `rootFiles/systematics/log_nOptPlus1_2026-12-10/`, backups
`backup_2026-12-10_preNOptPlus1/`. Closure figures remade (`figures/unfolding/archive_preNOptPlus1_2026-12-10/` = before). Results,
systematics, b JES shift and MC-closure figures, overview PDF and the AN updated the same day (drivers `figs.sh`, `cpAN.sh`;
AN figures before in `figures_updated/PF/archive_preNOptPlus1_2026-12-10/`).

## b-purity buffer bins (60-80 GeV)

Since 2026-12-07 (user: "make them nominal") the unfolding buffer bins 60-70 and 70-80 GeV take the purity of the SAME
SURFACE FIT run there (`studySurfaceFitLowPt_PF.C`), not the pTrel-only purity rescaled through the four-category fit.
Rebuilding the nominal purity files by the older recipes restores the old buffers: rerun `studySurfaceFitLowPt_PF.C`,
`makeDirectBufferPurityFiles_PF.C` and `log_directBufNominal_2026-12-07/drivers/install.C` after them. Double ratio at
80-90 GeV -4 to -10%, <= 4% above; the smoothing moves the 200-300 GeV systematics (0-10% R_Z(b) total 36 -> 41%).
Chain rerun (N unchanged), drivers and logs `rootFiles/systematics/log_directBufNominal_2026-12-07/`, backups
`backup_2026-12-07_preDirectBuf/`. AN tables, figures and quoted numbers updated. Other tags keep the old buffers.

## Heavy-weight light jets removed from the PbPb templates

Since 2026-12-07 (user: "apply option 1"; they saw entries near CSVv2 = 1 in the light templates) single simulated jets with
very large weights are removed from the P+H DiJet light maps and from its allJets maps: cells with N_eff < 3 and mean
weight > 30 x the median light cell of the class and jet-pT bin (`headers/functions/lightTemplateOutliers.h`, applied
inside `p2d::fillCounts` and `migVariant`; `BJET_PH_LIGHT_OUTLIERS=keep` = before). It removes much of the central low-pT
light yield (0-10% 80-90 GeV light / non-b 29 -> 17%), but the purity moves <= 0.009, R_Z(b) <= 0.9%, pp identical, N
unchanged; 0-10% light effective jets 5-9 -> 25-42 per window and chi2 better. Rebuilt purity, sources, chain, closure,
figures, AN numbers; drivers and logs `rootFiles/systematics/log_outlierNominal_2026-12-07/`, backups
`backup_2026-12-07_preOutlier/`. Four-category / TVF / 80-200 comparison variants not rebuilt.

## PbPb light template = dijet sample only

Since 2026-12-07 (user: "make it nominal"; light jets of the enriched samples are expected to lack the decay-in-flight
muons of dijet light jets, not verified) the PbPb LIGHT template shape of the surface fit comes from the DiJet sample alone
(b: all three samples, c: DiJet + MuJet; `defaultSamples()` in `fitPtRelCSVv2Cut_PF_PbPb.C`; `BJET_PH_LIGHT=all` =
before). Purity moves -0.020 to +0.006 (30-50% 200-300 GeV +0.028), R_Z(b) and double ratio -4.7 to +4%, pp identical,
N unchanged. COST: the light template is thin in central (0-10%: 5-9 effective jets per window below 120 GeV), the fitted
model is visibly spiky and chi2 worse there (80-90 GeV 1233 -> 1396). Rebuilt purity, sources, chain, figures and AN;
drivers and logs `rootFiles/systematics/log_lightDJNominal_2026-12-07/`, backups `backup_2026-12-07_preLightDJ/`.
The four-category, TVF and 80-200 comparison variants were NOT rebuilt (three-sample light).

## b-jet JES fit order

Since 2026-12-07 (user: "make it nominal") the b-jet JES shift is applied to a FOURTH-order log-polynomial fit of the
measured b spectrum (`jeuBOrder()` in `headers/functions/jeuShift.h`; was cubic, which misses the central data above
150 GeV on the 80-300 GeV range; `BJET_JEU_ORDER=3` = before). Central values unchanged; 0-10% R_Z(b) total at
200-300 GeV 41 -> 36%. Only `_csvV2_2D7bins_nIterOpt` rebuilt (+ drops, smoothSys), logs
`rootFiles/systematics/log_jesOrd4Nominal_2026-12-07/`, backups `backup_2026-12-07_preJESord4/`. AN updated.

## PbPb b-jet response

Since 2026-12-07 (user: "make it nominal") the PbPb muon-tagged b response is the ANALYSIS-muon-tag PYTHIA+HYDJET DiJet scan of
2026-11-12 (`rootFiles/BJetPerZ_PFJets/responses/PbPb_bResponse_anaMuTag_DiJet.root`, built by
`src/calculateBJetsPerZ/makePbPbBResponse_anaMuTag_PF.C`; switch `pbpbRespVariant()` in `purityVariant.h`), not the February 2026
jet-tree-tag one (`BJET_PBPB_RESP=feb`). The MuJet + BJet combination was NOT adopted (disagrees with DiJet in 0-10% at low gen
pT). N unchanged (PbPb 2 / 2 / 2 / 1); R_Z(b) and double ratio x0.98-1.06 (largest 0-10%), pp unchanged. Rebuilt for
`_csvV2_2D7bins_nIterOpt` only; drivers and logs `rootFiles/systematics/log_anaRespNominal_2026-12-07/`, backups
`backup_2026-12-07_preAnaResp/`. AN updated. The to-200 / HF / TVF and JES-correlation comparison figures keep the February response.

## Combinatorial-jet systematic

Since 2026-12-06 (user: use the non-closure of the emulation, AN fig:csJetVsForest) the inclusive chain has a `fakeJets`
source: the PbPb fake estimate scaled by 1 +- fakeNC (`fakeNC[]` in `inclusiveJetsPerZSys_PF.C`; max |emulated / forest - 1|
over 60-150 GeV per class, 50-80 ... 0-10%: 0.7 / 0.3 / 0.4 / 1.8%), spectrum unfolded again. Central values unchanged;
0.01% (10-80%) and <= 0.13% (0-10%, R_CP) on R_Z, totals move < 0.001%. `BJET_FAKE_NC=0` = no source (before). Rebuilt:
inclusive deck, `_pt7bins`, `_fineAxis` (+ drops, smoothSys) and the 7-bin b systematics (PbPb chain not rerun); drivers and
logs `rootFiles/systematics/log_fakeNC_2026-12-06/`, backups `backup_2026-12-06_preFakeNC/`. AN updated.

## ptRel fit binning

Since 2026-11-12 the CSVv2-cut ptRel fits (`fitPtRelCSVv2_2D_pp_PF.C` and everything
that includes it) use **0.2 GeV ptRel bins** by default; 0.5 GeV before. Untagged
outputs written before that date are 0.5 GeV. `BJET_PTREL_BIN=0.5` reproduces the
old fits under a `_bin0p5` suffix.

## Nominal b purity

Since 2026-12-01 (user: "I don't like that we cant get closure with the chi2 surface fit. I think we should go back to
the poisson+bb surface fit as nominal") the 7-bin nominal purity is the **SIMPLE SURFACE FIT** again (25 x 25 muon ptRel x
CSVv2 cells, f_b free, c / light at MC, Poisson + Barlow-Beeston lite; the 11-22 to 11-30 nominal described below):
`bPuritySys_*_csvV2_2D7bins.root` are copies of `_csvV2_2D7binsSurfMinuit`, and every chain output under
`_csvV2_2D7bins_nIterOpt` is bit-identical to the 11-22 surface-nominal results (`backup_2026-11-30_preTVF/`). The
4-category HistFactory fit is the variant `_csvV2_2D7bins4cat[_nIterOpt]` (full chain), the TVF chi2 results are linked
under `_csvV2_2D7binsTvf_nIterOpt`; HistFactory-nominal outputs in `backup_2026-12-01_preSurfaceNominal/`. **The AN is
updated** (2026-12-04). Purity reruns: `PURITY_FIT_SURFACE` defined, `BJET_SS_ENGINE` unset, no fitBias.

SUPERSEDED 2026-12-01: since 2026-11-30 evening (user: "make histfactory nominal and rerun the whole thing") the 7-bin nominal purity is the
**4-CATEGORY HISTFACTORY 2D FIT** again (CSVv2 edges 0.54 / 0.84 / 0.96, MC tagger shapes, every source smoothed as on
11-19, no fitBias): `bPuritySys_*_csvV2_2D7bins.root` are copies of `_csvV2_2D7bins4cat` (the 11-19 to 11-22 nominal),
and the chain under `_csvV2_2D7bins_nIterOpt` is bit-identical to the 11-22 results. The purity and every source were
rebuilt from scratch with the current code and reproduce the 11-19 files. Variants: the TVirtualFitter chi2 surface fit
of the paragraph below is `_csvV2_2D7binsTvf[_nIterOpt]`, the Minuit2 surface fit `_csvV2_2D7binsSurfMinuit`; files of
the TVF day in `backup_2026-11-30_preHFNominal/`. The AN is updated (purity method, closure, systematics, results).

SUPERSEDED the same evening: from 2026-11-30 (user: "I think we go with TVirtual fitter") the 7-bin nominal purity was the same 25 x 25 SURFACE fit
minimized as a GLOBAL CHI2 THROUGH TVirtualFitter (ROOT tutorial fit2dHist.C pattern; sigma^2 = data + template MC
variance, N and f_b free, empty cells skipped; `src/plots/bPurity/tvfChi2Fit.h`, switch `BJET_SS_ENGINE=tvf` in
`ssurf::psimple`, outputs `_tvf`), still under the tag `_csvV2_2D7bins[_nIterOpt]`. Its sources were remeasured with it
(`_surf_tvf` files) plus a NEW uncorrelated source `fitBias` = the chi2's Poisson-toy closure bias per window, NOT
smoothed (`closureSurfaceTVF_PF.C`, `makePurityFitBias_PF.C`; the chi2 is biased low in sparse windows: 50-80% above
120 GeV up to 24%, 200-300 GeV 11-25% in PbPb). The chi2 purity also moves with any template reshaping, so its purity JER
is 6-18% (user chose to keep it as measured). The Minuit2 Poisson + Barlow-Beeston surface fit (nominal 11-22 to 11-30)
is `_csvV2_2D7binsSurfMinuit`; previous purity / chain files in `backup_2026-11-30_preTVF/`. Recipe in MACROS.md
(TVirtualFitter-nominal row). The AN is updated (purity method, closure, systematics, results).

Since 2026-11-22 (user: "i want the simple surface fit to be the nominal method") the 7-bin nominal purity is the
**SIMPLE SURFACE FIT** (`systematics_simpleSurface_PF.C`: muon ptRel x CSVv2 in 25 x 25 cells, f_b the only free
parameter, c / light at MC, Poisson + Barlow-Beeston lite), written UNDER THE SAME TAG `_csvV2_2D7bins[_nIterOpt]`, so
every downstream name is unchanged. Its sources are remeasured with the surface fit and smoothed as before (compile switch
`PURITY_FIT_SURFACE` in `refitPurityJESJER_migrate_PF.C` / `refitPurityCMult_PF.C`, outputs `_surf`); the c / light source
is the LIGHT yield x 0.8-1.2, stored under the name `cMult`. N_iter unchanged. The 4-category fit below is the variant
`_csvV2_2D7bins4cat`; previous files in `backup_2026-11-22_preSurface/`. Recipe in MACROS.md (surface-nominal row).
The 4-bin `_csvV2_2D` files and the AN still carry the 4-category fit.

Since 2026-11-12 the nominal b purity is the **2D muon ptRel x CSVv2 fit** (4 CSVv2
categories, HistFactory, MC tagger shapes), with its own purity systematics from
`src/systematics/systematics_CSVv2_2D_PF.C` and **no working-point and no fit-range source** (fitRangeHigh
zeroed 2026-11-16; the AN uses this nominal since then). Tag
`_csvV2_2D`, chain variant `BJET_PURITY_VARIANT=csvV2__2D` (double underscore). The
CSVv2-loose cut fit (`_csvV2loose`, nominal 2026-10-28 to 11-12) is untouched; several
results macros still default to its tag, so pass `_csvV2_2D` explicitly. The 2D model
is rejected by the data in pp and central 80-120 GeV. Recipe in MACROS.md.

Since 2026-11-19 (user) the purity **JES / JER** of the 7-bin nominal are the smoothed migration refit: template
jets moved between jet-pT bins (JES +-, JER = expected +15% smearing), data fixed, 2D fit redone, 50 template toys,
then a + b ln(pT/100) fitted per system (JES = (up - down)/2). It replaced the T_var / T0 template-ratio JES / JER, which
was template statistics (0-10% JER 21% at 80-100 GeV, now 2.7%). Old purity files in `backup_2026-11-19_preMigJES/`.
Also since 2026-11-19 (user) the **c-fraction** source (c yield x 0.8-1.2) is remeasured per window and smoothed
the same way, weights 1 / (purity stat. error)^2, no toys (`refitPurityCMult_PF.C`, `replacePuritySources_PF.C`).
Previous files in `backup_2026-11-19_preCMsm/`.
Since 2026-11-19 (user: "combine all three") EVERY purity source is smoothed vs pT: the g->bb share (x0.94 / 1.41)
and the uncorrelated mu-jet pairs the same way, and the c fraction with a monotonic envelope over its zero crossing
(chord of |fit| in ln pT, 85-175 GeV). Previous files in `backup_2026-11-19_preSmoothAll/`.

## Nominal reported range 80-300 GeV

Since 2026-12-04 (user: "lets stay out to 300 and make that nominal") the 7-bin b-jet results are reported at
**80-300 GeV**, bins 80 90 100 110 120 135 150 200 300, unfolding overflow [300, 500] (`bOfLo = bReportHi()`,
`headers/functions/purityVariant.h`: 300 under `BJET_PT_7BINS`, 200 on the 4-bin axis). Before, the overflow started at
200 and the drawn 200-300 point was the 200-500 average (PbPb also lacked its 300-500 jets: purity 0 there). Same tag
`_csvV2_2D7bins_nIterOpt`; N re-derived on 80-300: pp 2, PbPb **2 / 2 / 2 / 1** (0-10 ... 50-80%; was 3 / 3 / 2 / 1).
The 300-500 purity buffer = the 200-300 fit (value and abs. syst., relative sources kept). `BJET_REPORT_HI=200` = the
old range, outputs `_to200` (old nominal copied under `_csvV2_2D7bins_to200[_nIterOpt]`); `tools/smoothSysSources.C`
4th arg bHi (300; 200 for 80-200 files). Plot macros default to 300 (file names plain at 300, `_to<x>` otherwise).
Backups `rootFiles/systematics/backup_2026-12-04_preTo300/`, logs `log_to300_2026-12-04/`. The smoothing (line in ln pT)
continues the central JES rise to 300: 0-10% R_Z(b) JES 14-25% raw, 15-33% smoothed. **The AN is updated** to the full
current nominal (surface-fit purity, JES pp-PbPb uncorrelated, 80-300). `figures/systematics/systematics_7bins_overview.pdf`
(25 pages, breakdowns from the `_smoothSys` files) is rebuilt by `rootFiles/systematics/log_to300_2026-12-04/drivers/buildOverview.sh`.
The HF / TVF comparison figures are left on 80-200 (user: not needed for now).

## Nominal b-jet binning

Since 2026-11-16 (user: "make 7 bins nominal") the b-jet results are reported in **7 jet-pT bins**,
80 90 100 110 120 135 150 200 GeV, with the re-tuned N (pp 2; PbPb 1, 2, 3, 3 from 50-80% to 0-10%;
since 2026-12-04 the range is 80-300 and N is 1, 2, 2, 2, see the section above).
Results tag `_csvV2_2D7bins_nIterOpt`; the AN uses it. The **code default is still 4 bins**: every
7-bin chain step needs `root -l -b -q -e '#define BJET_PT_7BINS 1' ...` with
`BJET_PURITY_VARIANT=csvV2__2D7bins BJET_NITER=opt` (the chain refuses a tag without "7bins"),
and the purity-study macros follow the same define (`ptBinTag()` gives their outputs `_7bins`).
The 4-bin `_csvV2_2D` files remain as the previous nominal. Recipe in MACROS.md.

## Nominal trigger stitch (inclusive jets)

Since 2026-11-17 (user) the inclusive spectrum is stitched by **prescales**: Jet100 unprescaled,
Jet80 scaled by its recorded HLT prescale, MinBias by the Jet100-bit event count, switch points
pp 115 / 145 GeV, PbPb 120 / 140, 130 / 150, 145 / 155, 170 / 180 GeV from 50-80% to 0-10%. It is
the default of `inclusiveJetsPerZSys_PF.C` in mode `MBcaloMatched` with the nominal classes, under
the plain file names. `BJET_INCL_STITCH=shape` restores the spectrum-matched stitch (outputs
`_shapeStitch`). The centrality-slice modes (`cent != ""`) and `calculateJetsPerZ.cc` still use
spectrum matching. Only the `_csvV2_2D7bins_nIterOpt` and `_csvV2_2D7binsPtRelJES_nIterOpt` b-jet
files were rebuilt; every other tag's double ratio carries the old stitch. The AN is not updated.
Recipe and numbers in MACROS.md (prescale-stitch row).

## Nominal JER scheme

Since 2026-11-19 (user: "Lets go with unsmeared + 15%") every PF unfolding response (inclusive, pp b,
PbPb b) is the simulation's own, UNSMEARED, and the JER variation smears it to 1.15 x the simulated
width (`headers/functions/jerSmear.h`). 2026-11-05 to 11-19 the nominal was smeared x1.10 with a
further x1.10 variation (`BJET_JER_SCHEME=hin18014`); `old` = unsmeared + 20%. Only the 7-bin
`_csvV2_2D7bins_nIterOpt` and `_csvV2_2D7binsPtRelJES_nIterOpt` b-jet files and the inclusive deck,
`_pt7bins` and `_fineAxis` files were rebuilt; every other tag still carries the x1.10 scheme. The AN is
not updated. Numbers in MACROS.md (JER rows).

## JES correlation pp vs PbPb

Since 2026-12-03 (user, after discussion with Olga) the JES (`JEU` source) is **UNCORRELATED between pp and
PbPb**: on R_Z(incl) and R_Z(b) the two systems' shifts add in quadrature; in the double ratio b and inclusive stay
correlated WITHIN each system (PbPb(b)/PbPb(incl), pp(b)/pp(incl) per variation) and the two systems add in
quadrature. Switch `jeuPPCorrOldOn()` in `headers/functions/purityVariant.h`, used by `inclusiveJetsPerZSys_PF.C` and
`bJetsPerZSys_PF_PbPb.C`; `BJET_JEU_PPCORR=1` = the old correlated treatment (outputs `_jeuPPCorr`). File names keep
`_JEUppCorr` as a legacy label. Rebuilt: inclusive deck, `_pt7bins`, `_fineAxis` (+ drops, smoothSys) and the 7-bin
b nominal `_csvV2_2D7bins_nIterOpt` (+ drops, smoothSys); every other tag still carries the correlated JES. Backups
`rootFiles/systematics/backup_2026-12-03_preJEUppUncorr/`, logs `log_JEUppUncorr_2026-12-03/`. Figure
`src/systematics/plotJEUppCorrVsUncorr_PF.C`. AN and results figures updated 2026-12-04 (80-300 nominal).

## Muon efficiency scale factor = 1

Since 2026-12-04 (user: "assume the scale factors are 1 for now in muon reco") the data-to-simulation
muon-efficiency scale factor is ONE in pp too (PbPb never had one): `correctMuonRecoEff_caloJets_pp.C`
no longer divides by 0.9953 and assigns no uncertainty of its own (the muonEff source of
`bJetsPerZSys_PF_PbPb.C` stays). `BJET_PP_MUSF=tnp` = the tag-and-probe SF. Rerun for the 7-bin nominal
only (logs `rootFiles/systematics/log_muSF1_2026-12-04/`, backups `backup_2026-12-04_preMuSF1/`): pp b
per Z x0.9953, R_Z(b) and double ratio x1.0047, every systematic unchanged. AN updated.

## Muon efficiency uncertainty = flat 5%

Since 2026-12-07 (user: "Yes, flat 5%") the b-jet `muonEff` source is a flat 5% on EVERY quantity that depends on the muon
efficiency (spectra, b fraction, R_Z, R_CP, double ratios), NOT combined over the two systems of a ratio (`flatRel` in
`bJetsPerZSys_PF_PbPb.C`; `BJET_MUEFF=binned` = the per-system tag-and-probe values, 0.8-4.1%). Central values and systematic
bands unchanged; normalization R_Z(b) 6.3-9.0%, double ratio 5%, b R_CP 9.6-10.2%. Rebuilt for `_csvV2_2D7bins_nIterOpt` only;
drivers and logs `rootFiles/systematics/log_muEff5_2026-12-07/`, backups `backup_2026-12-07_preMuEff5/`. AN 12.2 simplified.
The 5% is a judgment (covers the old 4.1% and a ~5-point gap in 0-10% to what CMS arXiv:2404.17377 implies, not like for like).

## Key constants (`headers/AnalysisSetup/common.h`)

`etaMax = 1.6` · `jetPtCut = 20` · `muPtCut = 15` · `muPtMaxCut = 999` ·
`epsilon_mm = 0.4` (muon-jet ΔR match) · ultraFine centrality =
17 indices (C0 inclusive + 16 slices of 5%)

Coarse classes: `0-10% = slices 1-2`, `10-30% = 3-6`, `30-50% = 7-10`,
`50-80% = 11-16`. C0 is the scan's own inclusive bin and is **not** the sum of
1-16.

## Scan workflow

Scans run on lxplus and take hours, and anything that adds or changes a
histogram needs a full rescan before it can be used. The histogram set is
largely settled as of 2026-09, so this is not usually a bottleneck; if a stretch
of work starts needing several new histograms, batch them into one scan rather
than paying a round trip each.

**Type-check before submitting.** The `#ifdef DO_FASTJET` block is the
highest-risk code here to edit, and it is now checkable locally:

```bash
tools/syntaxCheck.sh                          # PbPb_pfCandAnalyzer.C
tools/syntaxCheck.sh src/scanning/pp/pp_scan.C
```

Exit 0 is clean. It is `-fsyntax-only`, so it catches typos, wrong argument
counts, out-of-scope symbols and include-order mistakes — not logic errors and
nothing that only appears at link time. It caught a real include-order bug on
its first run (`writeProvenance.h` was included before the config headers whose
globals it reads).

Needs FastJet headers; `configure` alone suffices, no build required:

```bash
cd ~/Programs && curl -LO https://fastjet.fr/repo/fastjet-3.4.3.tar.gz
tar xzf fastjet-3.4.3.tar.gz && cd fastjet-3.4.3
./configure --prefix=$HOME/Programs/fastjet
```

The pfCand scan also needs fjcontrib (ConstituentSubtractor, for the forest
akCs4PF emulation in `headers/functions/csJetEmulation.h`). `syntaxCheck.sh`
uses `~/Programs/fastjet330` (FastJet 3.3.0 + fjcontrib 1.033, the forest's
versions) when it exists; the scan's Makefile and ACLiC drivers link
`-lfastjetcontribfragile` from `FJCONTRIB` / `FJCONTRIB_HOME`, default the
FastJet prefix.

The script generates a driver adding `using namespace std;`, because ROOT's
interpreter has it in effect and `eventMap.h` relies on that (bare
`vector<Float_t>`). Without it g++ reports dozens of spurious errors.

Jet collection is chosen at load time and swaps the *tree*, not the histograms:

```
useCaloJetsOverride  -> akPu4CaloJetAnalyzer/t     (adds _caloJets to the filename)
useFlowJetsOverride  -> akFlowPuCs4PFJetAnalyzer/t
default              -> akCs4PFJetAnalyzer/t
```

So calo and PF live in **separate files** under the same histogram names; there
are no calo-specific histograms. `useCaloJetsOverride` needs its own scan.

The PF-jet calo-match ID works the same way: `requireCaloJetMatch` (PbPb,
PYTHIAHYDJET, pp and PYTHIA configs, `src/scanning/scan_calo_jet_match.h`) drops
PF jets with no calo jet (akPu4Calo in PbPb, ak4Calo in pp) within dR < 0.2
from every reco-jet histogram and adds `_caloJetMatched` to the filename. Apply
it on both sides of an R_AA or the ID's genuine-jet loss reads as suppression. Same names, different contents — compare
matched and unmatched only across files, never assume from the key list.

## Current state of the ptRel decomposition

`S = D − T2 − T3`, where `D` is the measured μ+jet ptRel and

- `T2` = `h_injMuonPtRel_donorJetPt_inject` — mixed-event μ **reclustered into**
  the next centrality-matched event's PF candidates. Ungated, so consumers must
  scale it by the trigger fraction when everything else is gated.
- `T3` = `h_fastJetMuonPtRel_fastJetPt_PF_bkgSub_RC` — mixed μ + mixed fastJet

Known open problems, all documented in
`src/plots/muonPtRel/plotPtRelTemplateDecomposition.C`:

1. **Geometry.** T2 pairs a muon against a jet axis built without it, so its
   ⟨ptRel⟩ is ~5.1 GeV against the data's ~1.6 and it barely subtracts. The
   muon-injection study measures this; it confirms the axis effect (ΔR −65%)
   but ptRel moves little in central collisions.
2. **Muon population.** Mixed-event muons are PF candidates with no tight ID and
   no W-decay filter, so they are a looser population than the data's → the
   templates over-subtract.
3. **Double subtraction.** T2's denominator is all reco jets, genuine + fake, so
   its fake-jet part overlaps T3.
4. **50-80% b-purity moves the wrong way** under subtraction (purity rises).
5. The b-purity **fit range moves the unsubtracted baseline** (0-10%, 80-90 GeV:
   0.767 / 0.821 / 0.843 at 0-3 / 0-4 / 0-5 GeV). Current range is 0-4.

The subtraction's effect on purity is **small**: T2+T3 together are ~5% of D
in 0-10% at 80-90 GeV, and purity drops 3-8% in 0-10%, 2-4% in 10-30%, <1% in
30-50%. An earlier "~20-35% drop" (and subtracted purities of ~0.62) came from a
bin-offset bug in `plotBPurity_fakeMuonSubtractionEffect.C`, fixed 2026-10-04:
the 2026-2-12 data file books jet pT on [20,500] and the template files on
[0,500], so reusing the data's bin indices read the templates 20 GeV low.
**Always project a template's jet-pT window from its own axis.**
