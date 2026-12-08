// Systematic uncertainties of the CALO-jet INCLUSIVE jets per Z: pp, the four
// PbPb classes, PbPb/pp and R_CP (0-10/10-30/30-50% over 50-80%).
//
// The chain of calculateJetsPerZ.cc is rebuilt here from the scan files, with
// every step that a source varies exposed as an option, and NOT by editing that
// file: stitch MinBias + Jet80 + Jet100 (+ Jet60 in pp), subtract the
// mixed-event fake jets from the PbPb MinBias part, floor the reco spectrum and
// the response at 60 GeV, Bayesian unfolding, divide by N_Z. The nominal is
// checked against calculateJetsPerZ.cc's own N = 1 output (all five systems)
// before anything else runs, and the largest difference is printed.
//
// NOMINAL ITERATIONS: the per-class minimum of the relative MSE in
// unfoldClosureTest.C(<sys>,15,"weighted","tilt:0.5",80.,500.,true,1,"",<odd
// half>,"_inclMetric80to500",-1,"","",false,60.), run 2026-10-05 for PbPb (odd
// half given explicitly: the calo glob otherwise picks the muon-tagged one):
//   pp 8, 0-10% 2, 10-30% 4, 30-50% 3, 50-80% 4.
// calculateJetsPerZ.cc still uses N = 1, 5-7x the minimum MSE.
//
// SOURCES, and how each enters a ratio A/B ("corr" = the same variation applied
// to A and B, ratio formed per variation; "uncorr" = quadrature):
//   iterations      N +/- 1, envelope                                     uncorr
//   responseStat    RMS over Poisson toys of the response matrix          uncorr
//   JEU             MC reco spectra shifted up/down (rootFiles/JEU), unfolded
//                   with this response and N; envelope at gen level.      corr in
//                   R_CP; in PbPb/pp set by the argument jeuPPCorr: false =
//                   quadrature (pp uses the AK4PF uncertainty, PbPb
//                   Autumn18_HI AK4Calo -- different sources), true = the same
//                   up/down shift on both sides, ratio formed per variation
//   JER             response reco axis smeared by an extra Gaussian of width
//                   0.663 x its own sigma(reco/gen) per gen bin, i.e. a 20%
//                   worse resolution (the convention of
//                   systematics_JEUJER_caloJets_pp.C); one-sided          corr
//   fakeJets        PbPb only: as-is mixed-event fakes (nominal) vs
//                   _plateauRemoved, full difference (decided 2026-10-05) corr
//   stitchWindow    MinBias->Jet80 normalisation window [130,170] moved to
//                   [140,180] and widened to [130,190]; Jet80->Jet100 window
//                   [200,500] -> [220,500]; envelope                       corr
//   stitchNormStat  statistics of the stitch normalisation factors, which
//                   Scale() does not put into the bin errors              uncorr
//   recoFloor       reco floor 60 -> 50 GeV, data and response            corr
//   NZstat          1/sqrt(N_Z raw)                                       uncorr
//   muonEff         simulation reco+ID efficiency, binomial error, x2 for the
//                   dimuon: pp 0.0103, PbPb 0.0264/0.0205/0.0114/0.0127   uncorr
//                   (PYTHIA / PYTHIAHYDJET muonReco scans, 15 GeV). Tag and
//                   probe is NOT used (its central loss is not understood).
//   zBkg            combinatorial background under the Z: the fraction of the
//                   opposite-sign count in 60-120 GeV removed by subtracting
//                   the unscaled same-sign spectrum bin by bin, a bin with
//                   OS - SS < 0 counting zero Z (sameSignFrac). N_Z itself is
//                   not background-subtracted; the scaled same-sign
//                   subtraction was dropped 2026-10-07, see
//                   calculateJetsPerZ.cc.                                 uncorr
//   massWindow      N_Z in 70-110 instead of 60-120 GeV. Ratios only: the
//                   spectra are defined per Z in 60-120, so a narrower window
//                   is a different definition, not an uncertainty there.  corr
// Before the total, every source that shows no trend with jet pT over the
// reported bins (F-test, headers/plotting/flattenSystematic.h) is replaced by
// its mean there: bin-to-bin jumps are statistics of the variation, not a pT
// dependence (flattenSources).
// Totals are the quadrature sum. NZstat and stitchNormStat are statistical in
// origin but are not in the unfolded bin errors, so they are carried here.
//
// NOT INCLUDED (no input exists yet): centrality-calibration shift (needs data
// scans with shifted hiBin), the unfolding prior / residual non-closure (the
// tilt:0.5 closure still leaves 5-11% max |r-1| at the optimum), a calo-specific
// pp JEU, and a measured PbPb calo JER scale factor.
//
// Output  rootFiles/systematics/inclJetsPerZSys_caloJets<sfx>.root, <sfx> = _JEUppUncorr
//         or _JEUppCorr (jeuPPCorr); every figure name below carries <sfx> too
//           h_nom_<q>_<ax>                  nominal, counts per Z per bin (spectra)
//                                           or the ratio; stat. errors
//           h_statRel_<q>_<ax>
//           h_sysRel_<src>_<q>_<ax>         one per source, and _total
//           q  = pp, C1..C4, PbPbOverPP_C1..C4, RCP_C1..C3
//           ax = incl (calculateJetsPerZ newAxis, 60-500), bjet (ptEdges, 50-500)
//         figures/systematics/inclJetsPerZSys_caloJets_{spectra,PbPbOverPP,RCP}.pdf
//         figures/systematics/inclJetsPerZ_caloJets_spectra_withSys.pdf    (pp overlaid in the PbPb panels)
//         figures/systematics/inclJetsPerZ_caloJets_PbPbOverPP_withSys.pdf
//         figures/systematics/inclJetsPerZ_caloJets_RCP_withSys.pdf
//
// Usage: root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");' \
//                         'inclusiveJetsPerZSys_caloJets.C(false)'   // JEU uncorrelated pp-PbPb
//        ... 'inclusiveJetsPerZSys_caloJets.C(true)'                      // JEU correlated pp-PbPb
//        ... 'inclusiveJetsPerZSys_caloJets.C(false,"7,2,3,2,4","_tilt0p3")'  // tilt:0.3 closure optimum
// Run from: src/calculateJetsPerZ/

#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "TFile.h"
#include "../../headers/plotting/flattenSystematic.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TColor.h"
#include "TLegend.h"
#include "TSystem.h"
#include "TRandom3.h"
#include "TMath.h"
#include "TObjArray.h"
#include "TObjString.h"
#include <vector>
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/caloJetBPurityFitCore.h"   // ptEdges (b-jet axis), ptReportMin

namespace ijz {

const TString scanDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/";
// the files calculateJetsPerZ.cc opens for calo jets
const TString fPPMB    = scanDir + "pp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-29.root";
const TString fPP60    = scanDir + "pp/pp_HighEGJet_caloJets_manualJEC_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root";
const TString fPP80    = scanDir + "pp/pp_HighEGJet_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root";
const TString fPP100   = scanDir + "pp/pp_HighEGJet_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root";
const TString fPPZ     = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-5-4.root";
const TString fAAMB    = scanDir + "PbPb/PbPb_MinBias_Part1_caloJets_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-29_ultraFineCentBins.root";
const TString fAA60    = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet60HLT_mu12_pTmu-15to999_tight_WDecayFilter_2026-3-11.root";
const TString fAA80    = scanDir + "PbPb/PbPb_HardProbes_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-19.root";
const TString fAA100   = scanDir + "PbPb/PbPb_HardProbes_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-20.root";
const TString fAAZ     = scanDir + "PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
const TString fRespPP  = scanDir + "PYTHIA/PYTHIA_DiJet_response_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_2026-9-22.root";
const TString fRespAA  = scanDir + "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-25.root";
const TString fFakeNom = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/fakeJets/fakeJets_caloTowerPUSub.root";
const TString fFakeAlt = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/fakeJets/fakeJets_caloTowerPUSub_plateauRemoved.root";
const TString fJEUPP   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/JEU/unfold_PYTHIA_caloJets_JEUShift.root";
const TString fJEUAA   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/JEU/unfold_PYTHIAHYDJET_caloJets_JEUShift.root";
const TString fCheck   = "/home/clayton/Analysis/code/bJetRaaAnalysis/src/calculateJetsPerZ/rootFiles/JetsPerZ/jetsPerZSpectra_caloJets_coarseMuEff_unfold1iter.root";

const TString outStem = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/inclJetsPerZSys_caloJets";
const TString figDir  = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/systematics";

const int NS = 5;                                     // pp, C1..C4
const char *sysTag[NS]   = {"pp", "C1", "C2", "C3", "C4"};
const char *sysLabel[NS] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
int        nIterNom[NS]  = {8, 2, 4, 3, 4};      // tilt:0.5 optimum; nIterOpt overrides

const double muEff[NS]    = {0.9708, 0.8627, 0.9069, 0.9856, 0.9778};   // calculateJetsPerZ.cc (coarse)
const double muEffErr[NS] = {0.0103, 0.0264, 0.0205, 0.0114, 0.0127};   // binomial, simulation

const double jerExtra = 0.663;                        // sqrt(1.2^2 - 1)
const int    nToys    = 500;
const int    toySeed  = 20261005;
const bool   flattenSources = true;   // sources without a pT trend -> their mean (flattenSystematic.h)

const int NInclE = 14;
const double inclEdges[NInclE] = {60,70,80,90,100,110,130,150,180,200,240,280,350,500};
struct Axis { const char *tag; int n; const double *edges; };
const int NAx = 2;
const Axis axes[NAx] = { {"incl", NInclE - 1, inclEdges}, {"bjet", NPt, ptEdges} };

struct Opts {
  bool   fakeAlt = false;
  double mbLo = 130., mbHi = 170., j100Lo = 200.;
  double floor = 60.;
  double zLo = 60., zHi = 120.;
};

// ---------------------------------------------------------------- inputs ------
struct Raw { TH1D *mb = nullptr, *j60 = nullptr, *j80 = nullptr, *j100 = nullptr, *fake[2] = {nullptr, nullptr}; };
Raw raw[NS];
TH2D *resp[NS];
TH1D *dimu[NS][16];                                   // pp: [0][0]; PbPb: 5% slices of the class
TH1D *dimuSS[NS][16];                                 // same sign, same layout
int   nDimu[NS];
TH1D *jeuReco[NS][3];                                 // nominal, up, down

TH1D* own(TH1D *h, const char *name){ if(!h) return nullptr; TH1D *c = (TH1D*) h->Clone(name); c->SetDirectory(nullptr); return c; }

// calculateJetsPerZ.cc's getCentHist: 5% slices summed for ultraFine files, _C<c> otherwise
TH1D* centHist(TFile *f, const char *base, int c, const char *tag){
  TH1D *h = nullptr;
  if(TString(f->GetName()).Contains("ultraFineCentBins")) h = coarseSum1(f, base, c - 1, tag);
  else { f->GetObject(Form("%s_C%d", base, c), h); h = own(h, Form("%s_%s_C%d", base, tag, c)); }
  if(!h) printf("ERROR: %s class %d missing in %s\n", base, c, f->GetName());
  return h;
}

bool loadInputs(){
  TFile *pMB = TFile::Open(fPPMB), *p60 = TFile::Open(fPP60), *p80 = TFile::Open(fPP80), *p100 = TFile::Open(fPP100), *pZ = TFile::Open(fPPZ);
  TFile *aMB = TFile::Open(fAAMB), *a60 = TFile::Open(fAA60), *a80 = TFile::Open(fAA80), *a100 = TFile::Open(fAA100), *aZ = TFile::Open(fAAZ);
  TFile *rP = TFile::Open(fRespPP), *rA = TFile::Open(fRespAA), *fk0 = TFile::Open(fFakeNom), *fk1 = TFile::Open(fFakeAlt);
  TFile *jP = TFile::Open(fJEUPP), *jA = TFile::Open(fJEUAA);
  for(TFile *f : {pMB, p60, p80, p100, pZ, aMB, a60, a80, a100, aZ, rP, rA, fk0, fk1, jP, jA})
    if(!f || f->IsZombie()){ printf("ERROR: cannot open an input file\n"); return false; }

  TH1D *t = nullptr;
  pMB->GetObject("h_inclRecoJetPt", t);  raw[0].mb   = own(t, "pp_mb");
  p60->GetObject("h_inclRecoJetPt", t);  raw[0].j60  = own(t, "pp_j60");
  p80->GetObject("h_inclRecoJetPt", t);  raw[0].j80  = own(t, "pp_j80");
  p100->GetObject("h_inclRecoJetPt", t); raw[0].j100 = own(t, "pp_j100");
  TH2D *r2 = nullptr;
  rP->GetObject("h_matchedRecoJetPt_genJetPt_allJets", r2);
  resp[0] = r2 ? (TH2D*) r2->Clone("resp_pp") : nullptr;
  pZ->GetObject("h_dimuonMass", t); dimu[0][0] = own(t, "dimu_pp"); nDimu[0] = 1;
  pZ->GetObject("h_dimuonMass_sameSign", t); dimuSS[0][0] = own(t, "dimuSS_pp");
  jP->GetObject("reco_nominal", t); jeuReco[0][0] = own(t, "jeu_pp_0");
  jP->GetObject("reco_up", t);      jeuReco[0][1] = own(t, "jeu_pp_1");
  jP->GetObject("reco_down", t);    jeuReco[0][2] = own(t, "jeu_pp_2");

  for(int c = 1; c <= 4; c++){
    Raw &R = raw[c];
    R.mb   = centHist(aMB, "h_inclRecoJetPt", c, "aaMB");
    TH1D *vz = centHist(aMB, "h_vz", c, "aaVz");
    if(!R.mb || !vz) return false;
    R.mb->Scale(1./vz->Integral());                   // per MinBias event, like the fakes
    R.j60  = centHist(a60,  "h_inclRecoJetPt", c, "aa60");
    R.j80  = centHist(a80,  "h_inclRecoJetPt", c, "aa80");
    R.j100 = centHist(a100, "h_inclRecoJetPt", c, "aa100");
    fk0->GetObject(Form("h_fakeJets_C%d", c), t); R.fake[0] = own(t, Form("fake0_C%d", c));
    fk1->GetObject(Form("h_fakeJets_C%d", c), t); R.fake[1] = own(t, Form("fake1_C%d", c));
    rA->GetObject(Form("h_matchedRecoJetPt_genJetPt_allJets_C%d", c), r2);
    resp[c] = r2 ? (TH2D*) r2->Clone(Form("resp_C%d", c)) : nullptr;
    nDimu[c] = 0;
    for(int s = coarseSliceLo[c-1]; s <= coarseSliceHi[c-1]; s++){
      aZ->GetObject(Form("h_dimuonMass_sameSign_C%d", s), t); dimuSS[c][nDimu[c]] = own(t, Form("dimuSS_C%d_%d", c, s));
      aZ->GetObject(Form("h_dimuonMass_C%d", s), t); dimu[c][nDimu[c]++] = own(t, Form("dimu_C%d_%d", c, s));
    }
    for(int k = 0; k < 3; k++){
      const char *nm[3] = {"reco_nominal", "reco_up", "reco_down"};
      jA->GetObject(Form("%s_C%d", nm[k], c), t); jeuReco[c][k] = own(t, Form("jeu_C%d_%d", c, k));
    }
  }
  for(int s = 0; s < NS; s++){
    if(!raw[s].mb || !raw[s].j60 || !raw[s].j80 || !raw[s].j100 || !resp[s] || !jeuReco[s][0] || !jeuReco[s][1] || !jeuReco[s][2]){
      printf("ERROR: missing input for %s\n", sysTag[s]); return false; }
    if(s > 0 && (!raw[s].fake[0] || !raw[s].fake[1])){ printf("ERROR: missing fakes for %s\n", sysTag[s]); return false; }
    resp[s]->SetDirectory(nullptr);
    for(int i = 0; i < nDimu[s]; i++) if(!dimu[s][i] || !dimuSS[s][i]){ printf("ERROR: missing dimuon mass for %s\n", sysTag[s]); return false; }
  }
  return true;
}

// ---------------------------------------------------------------- chain -------
double integ(TH1D *h, double lo, double hi, double *err = nullptr){
  double e = 0., v = h->IntegralAndError(h->FindBin(lo + 0.01), h->FindBin(hi - 0.01), e);
  if(err) *err = (v != 0.) ? e/v : 0.;
  return v;
}

// calculateJetsPerZ.cc's stitchSamples with its windows as options. relStat
// (optional) receives, per bin, the relative statistical error of the
// normalisation factors applied to that bin.
TH1D* stitch(int s, const Opts &o, const char *name, TH1D *relStat = nullptr){
  const Raw &R = raw[s];
  const bool isPP = (s == 0);
  const double j60Lo = 150., j80Lo = 150., hiEdge = 500.;
  TH1D *out = (TH1D*) R.j100->Clone(name); out->SetDirectory(nullptr);

  double e100, e80, e60, e80b, eMB;
  double N100 = integ(R.j100, o.j100Lo, hiEdge, &e100), N80 = integ(R.j80, o.j100Lo, hiEdge, &e80);
  const double k80 = N100/N80, rel80 = sqrt(e100*e100 + e80*e80);
  TH1D *s80 = (TH1D*) R.j80->Clone("s80tmp"); s80->Scale(k80);
  double N80s = integ(s80, j80Lo, o.j100Lo);
  double N60  = integ(R.j60, j80Lo, o.j100Lo, &e60);
  integ(R.j80, j80Lo, o.j100Lo, &e80b);
  TH1D *s60 = (TH1D*) R.j60->Clone("s60tmp"); s60->Scale(N80s/N60);
  const double rel60 = sqrt(rel80*rel80 + e60*e60 + e80b*e80b);

  double eRef;
  double Nref = isPP ? integ(s60, o.mbLo, o.mbHi, &eRef) : integ(s80, o.mbLo, o.mbHi, &eRef);
  double NMB  = integ(R.mb, o.mbLo, o.mbHi, &eMB);
  const double kMB = Nref/NMB;
  const double relMB = sqrt((isPP ? rel60*rel60 : rel80*rel80) + eRef*eRef + eMB*eMB);
  TH1D *sMB = (TH1D*) R.mb->Clone("sMBtmp"); sMB->Scale(kMB);
  if(!isPP){ TH1D *fk = (TH1D*) R.fake[o.fakeAlt ? 1 : 0]->Clone("fktmp"); fk->Scale(kMB); sMB->Add(fk, -1.); delete fk; }

  for(int i = 0; i < out->GetSize(); i++){
    double pT = out->GetBinCenter(i);
    TH1D *src = nullptr; double rs = 0.;
    if(pT < j60Lo)                       { src = sMB;    rs = relMB; }
    else if(pT > j60Lo && pT < j80Lo)    { src = s60;    rs = rel60; }
    else if(pT > j80Lo && pT < o.j100Lo) { src = s80;    rs = rel80; }
    else if(pT > o.j100Lo)               { src = R.j100; rs = 0.; }
    if(!src) continue;
    out->SetBinContent(i, src->GetBinContent(i)); out->SetBinError(i, src->GetBinError(i));
    if(relStat) relStat->SetBinContent(i, rs);
  }
  delete s80; delete s60; delete sMB;
  return out;
}

void zeroBelow(TH1D *h, double floor){
  for(int b = 0; b <= h->GetNbinsX()+1; b++)
    if(h->GetXaxis()->GetBinUpEdge(b) <= floor + 1e-6){ h->SetBinContent(b, 0.); h->SetBinError(b, 0.); }
}
TH2D* floorResp(TH2D *r, double floor, const char *name){
  TH2D *t = (TH2D*) r->Clone(name); t->SetDirectory(nullptr);
  for(int ix = 0; ix <= t->GetNbinsX()+1; ix++){
    if(t->GetXaxis()->GetBinUpEdge(ix) > floor + 1e-6) continue;
    for(int iy = 0; iy <= t->GetNbinsY()+1; iy++){ t->SetBinContent(ix, iy, 0.); t->SetBinError(ix, iy, 0.); }
  }
  return t;
}

// truth from the untruncated matrix, so jets cut by the floor are misses
TH1D* unfold(TH2D *r, TH1D *meas, int nIt, double floor, const char *name){
  TH1D *truth = r->ProjectionY(Form("%s_truth", name), 1, r->GetNbinsX()); truth->SetDirectory(nullptr);
  TH2D *rf = floorResp(r, floor, Form("%s_rf", name));
  TH1D *mMC = rf->ProjectionX(Form("%s_mMC", name), 1, rf->GetNbinsY()); mMC->SetDirectory(nullptr);
  TH1D *m = (TH1D*) meas->Clone(Form("%s_meas", name)); m->SetDirectory(nullptr); zeroBelow(m, floor);
  RooUnfoldResponse ru(mMC, truth, rf, Form("%s_ru", name), "");
  RooUnfoldBayes ub(&ru, m, nIt); ub.SetVerbose(0);
  TH1D *u = (TH1D*) ub.Hunfold(); u->SetName(name); u->SetDirectory(nullptr);
  delete truth; delete rf; delete mMC; delete m;
  return u;
}

double NZ(int s, const Opts &o, double *nRaw = nullptr){
  double raw_ = 0., corr = 0.;
  for(int i = 0; i < nDimu[s]; i++){
    TH1D *h = dimu[s][i];
    double n = h->Integral(h->FindBin(o.zLo), h->FindBin(o.zHi - 1e-6));
    raw_ += n; corr += n/(muEff[s]*muEff[s]);
  }
  if(nRaw) *nRaw = raw_;
  return corr;
}

// Fraction of the Z window removed by subtracting the same-sign spectrum bin by
// bin, raw counts (the efficiency cancels). A bin whose OS - SS is negative
// contributes no Z rather than a negative count, so it removes at most its own
// OS content: removed = sum_b min(SS_b, OS_b). PbPb bins are summed over the
// class's 5% slices first, as N_Z is.
double sameSignFrac(int s, const Opts &o){
  TH1D *h0 = dimu[s][0];
  const int bLo = h0->FindBin(o.zLo + 1e-6), bHi = h0->FindBin(o.zHi - 1e-6);
  double os = 0., removed = 0.;
  for(int b = bLo; b <= bHi; b++){
    double osB = 0., ssB = 0.;
    for(int i = 0; i < nDimu[s]; i++){ osB += dimu[s][i]->GetBinContent(b); ssB += dimuSS[s][i]->GetBinContent(b); }
    os += osB;
    removed += TMath::Max(0., TMath::Min(ssB, osB));
  }
  return os > 0. ? removed/os : 0.;
}

// unfolded jets per Z, 5 GeV scan axis, counts
TH1D* jetsPerZ(int s, const Opts &o, int nIt, TH2D *r, const char *name){
  TH1D *m = stitch(s, o, Form("%s_st", name));
  TH1D *u = unfold(r ? r : resp[s], m, nIt, o.floor, name);
  u->Scale(1./NZ(s, o));
  delete m;
  return u;
}

TH1D* rebinAx(TH1D *h, const Axis &a, const char *name){
  TH1D *o = new TH1D(name, h->GetTitle(), a.n, a.edges); o->SetDirectory(nullptr); o->Sumw2();
  for(int i = 1; i <= h->GetNbinsX(); i++){
    int j = o->FindBin(h->GetBinCenter(i)); if(j < 1 || j > a.n) continue;
    o->SetBinContent(j, o->GetBinContent(j) + h->GetBinContent(i));
    o->SetBinError(j, sqrt(pow(o->GetBinError(j), 2) + pow(h->GetBinError(i), 2)));
  }
  return o;
}

// extra Gaussian smearing of the reco axis; width jerExtra x the column's own
// relative resolution x gen pT, bin-integrated from each reco bin centre
TH2D* smearResp(TH2D *r, const char *name){
  TH2D *o = (TH2D*) r->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  TAxis *ax = r->GetXaxis();
  for(int iy = 1; iy <= r->GetNbinsY(); iy++){
    double g = r->GetYaxis()->GetBinCenter(iy), sw = 0., s1 = 0., s2 = 0.;
    for(int ix = 1; ix <= r->GetNbinsX(); ix++){
      double w = r->GetBinContent(ix, iy); if(w <= 0.) continue;
      double x = ax->GetBinCenter(ix)/g; sw += w; s1 += w*x; s2 += w*x*x;
    }
    if(sw <= 0.) continue;
    double mean = s1/sw, sig = jerExtra*sqrt(TMath::Max(0., s2/sw - mean*mean))*g;
    for(int ix = 1; ix <= r->GetNbinsX(); ix++){
      double w = r->GetBinContent(ix, iy), e2 = pow(r->GetBinError(ix, iy), 2); if(w == 0.) continue;
      double x0 = ax->GetBinCenter(ix);
      if(sig <= 0.){ o->SetBinContent(ix, iy, o->GetBinContent(ix, iy) + w); continue; }
      for(int jx = 0; jx <= r->GetNbinsX()+1; jx++){
        double lo = (jx == 0) ? -1e9 : ax->GetBinLowEdge(jx), hi = (jx == r->GetNbinsX()+1) ? 1e9 : ax->GetBinUpEdge(jx);
        double p = 0.5*(TMath::Erf((hi - x0)/(sqrt(2.)*sig)) - TMath::Erf((lo - x0)/(sqrt(2.)*sig)));
        if(p < 1e-9) continue;
        o->SetBinContent(jx, iy, o->GetBinContent(jx, iy) + p*w);
        o->SetBinError(jx, iy, sqrt(pow(o->GetBinError(jx, iy), 2) + p*p*e2));
      }
    }
  }
  return o;
}

// ---------------------------------------------------------------- sources -----
// A source is held as signed relative shifts per variation (corr) or as an
// unsigned relative uncertainty (uncorr), per system, per axis bin.
struct Source {
  TString name, label;
  bool corr = true;          // ratio formed per variation
  bool ppUncorr = false;     // corr, except quadrature between pp and PbPb
  bool ratioOnly = false;    // zero on the spectra
  std::vector<std::vector<std::vector<double>>> d[NAx];   // [ax][var][sys][bin]   (corr)
  std::vector<std::vector<double>> u[NAx];                // [ax][sys][bin]        (uncorr)
};

// quantity q: 0..4 spectra, 5..8 PbPb/pp C1..C4, 9..11 R_CP C1..C3
const int NQ = 12;
void qSys(int q, int &a, int &b){
  if(q < 5){ a = q; b = -1; } else if(q < 9){ a = q - 4; b = 0; } else { a = q - 8; b = 4; }
}
TString qTag(int q){
  if(q < 5) return sysTag[q];
  if(q < 9) return Form("PbPbOverPP_C%d", q - 4);
  return Form("RCP_C%d", q - 8);
}
TString qLabel(int q){
  if(q < 5) return sysLabel[q];
  if(q < 9) return Form("%s / pp", sysLabel[q-4] + 5);
  return Form("%s / 50-80%%", sysLabel[q-8] + 5);
}

double relOf(const Source &S, int ax, int q, int i){
  int a, b; qSys(q, a, b);
  if(S.ratioOnly && b < 0) return 0.;
  if(!S.corr){
    double ua = S.u[ax][a][i];
    return b < 0 ? ua : sqrt(ua*ua + pow(S.u[ax][b][i], 2));
  }
  double m = 0., ma = 0., mb = 0.;
  for(auto &v : S.d[ax]){
    double da = v[a][i], db = b < 0 ? 0. : v[b][i];
    m  = TMath::Max(m, fabs((1. + da)/(1. + db) - 1.));
    ma = TMath::Max(ma, fabs(da)); if(b >= 0) mb = TMath::Max(mb, fabs(db));
  }
  if(S.ppUncorr && b == 0) return sqrt(ma*ma + mb*mb);
  return m;
}

// signed shift of each system's binned per-Z spectrum, var vs nom
std::vector<std::vector<double>> shifts(TH1D *const *var, TH1D *const *nom, int ax){
  std::vector<std::vector<double>> d(NS, std::vector<double>(axes[ax].n, 0.));
  for(int s = 0; s < NS; s++){
    if(!var[s]) continue;
    TH1D *V = rebinAx(var[s], axes[ax], "shV"), *N = rebinAx(nom[s], axes[ax], "shN");
    for(int i = 1; i <= axes[ax].n; i++){
      double n = N->GetBinContent(i);
      d[s][i-1] = n > 0. ? V->GetBinContent(i)/n - 1. : 0.;
    }
    delete V; delete N;
  }
  return d;
}

} // namespace ijz

using namespace ijz;

void inclusiveJetsPerZSys_caloJets(bool jeuPPCorr = false,
                                   TString nIterOpt = "",     // "pp,C1,C2,C3,C4", e.g. "7,2,3,2,4" (tilt:0.3 optimum)
                                   TString tag = "")          // appended to every output name
{
  if(!nIterOpt.IsNull()){
    TObjArray *tok = nIterOpt.Tokenize(",");
    if(tok->GetEntries() != NS){ printf("nIterOpt needs %d comma-separated values\n", NS); delete tok; return; }
    for(int s = 0; s < NS; s++) nIterNom[s] = ((TObjString*)tok->At(s))->String().Atoi();
    delete tok;
  }
  const TString sfx = TString(jeuPPCorr ? "_JEUppCorr" : "_JEUppUncorr") + tag;
  const TString outRoot = outStem + sfx + ".root";
  initPlotStyle();
  gSystem->mkdir(gSystem->DirName(outRoot), kTRUE);
  gSystem->mkdir(figDir, kTRUE);
  if(!loadInputs()) return;
  const Opts nomO;

  // ---- reproduction check: N = 1 vs calculateJetsPerZ.cc's stored output -----
  {
    TFile *fc = TFile::Open(fCheck);
    printf("\ncheck: this chain at N = 1 vs calculateJetsPerZ.cc (%s)\n", gSystem->BaseName(fCheck.Data()));
    for(int s = 0; s < NS && fc; s++){
      TH1D *ref = nullptr; fc->GetObject(Form("jetsPerZ_fine_%s", sysTag[s]), ref);
      if(!ref){ printf("  %s: reference missing\n", sysTag[s]); continue; }
      TH1D *u = jetsPerZ(s, nomO, 1, nullptr, Form("chk_%s", sysTag[s]));
      double mx = 0.;
      for(int i = 1; i <= u->GetNbinsX(); i++)
        if(u->GetBinLowEdge(i) >= 60. && ref->GetBinContent(i) != 0.) mx = TMath::Max(mx, fabs(u->GetBinContent(i)/ref->GetBinContent(i) - 1.));
      printf("  %-3s max |rel. diff| above 60 GeV = %.2e\n", sysTag[s], mx);
      delete u;
    }
  }

  // ---- nominal -----------------------------------------------------------------
  TH1D *nom[NS];
  for(int s = 0; s < NS; s++) nom[s] = jetsPerZ(s, nomO, nIterNom[s], nullptr, Form("nom_%s", sysTag[s]));

  std::vector<Source> srcs;
  auto corrSource = [&](const char *name, const char *label, const std::vector<std::vector<TH1D*>> &vars){
    Source S; S.name = name; S.label = label; S.corr = true;
    for(int ax = 0; ax < NAx; ax++) for(auto &v : vars) S.d[ax].push_back(shifts(v.data(), nom, ax));
    return S;
  };
  auto runAll = [&](const Opts &o, const char *tag){
    std::vector<TH1D*> v(NS);
    for(int s = 0; s < NS; s++) v[s] = jetsPerZ(s, o, nIterNom[s], nullptr, Form("%s_%s", tag, sysTag[s]));
    return v;
  };

  // iterations (uncorr)
  {
    Source S; S.name = "iterations"; S.label = "iterations (#it{N} #pm 1)"; S.corr = false;
    for(int ax = 0; ax < NAx; ax++) S.u[ax].assign(NS, std::vector<double>(axes[ax].n, 0.));
    for(int s = 0; s < NS; s++){
      TH1D *lo = jetsPerZ(s, nomO, nIterNom[s] - 1, nullptr, Form("itLo_%s", sysTag[s]));
      TH1D *hi = jetsPerZ(s, nomO, nIterNom[s] + 1, nullptr, Form("itHi_%s", sysTag[s]));
      TH1D *V[NS] = {}, *W[NS] = {}; V[s] = lo; W[s] = hi;
      for(int ax = 0; ax < NAx; ax++){
        auto a = shifts(V, nom, ax), b = shifts(W, nom, ax);
        for(int i = 0; i < axes[ax].n; i++) S.u[ax][s][i] = TMath::Max(fabs(a[s][i]), fabs(b[s][i]));
      }
      delete lo; delete hi;
    }
    srcs.push_back(S);
  }

  // response MC statistics, toys (uncorr)
  {
    Source S; S.name = "responseStat"; S.label = "response MC stat."; S.corr = false;
    for(int ax = 0; ax < NAx; ax++) S.u[ax].assign(NS, std::vector<double>(axes[ax].n, 0.));
    TRandom3 rnd(toySeed);
    for(int s = 0; s < NS; s++){
      TH1D *stt = stitch(s, nomO, "toyStitch");
      const double nz = NZ(s, nomO);
      std::vector<double> s1[NAx], s2[NAx];
      TH1D *nb[NAx];
      for(int ax = 0; ax < NAx; ax++){ s1[ax].assign(axes[ax].n, 0.); s2[ax].assign(axes[ax].n, 0.); nb[ax] = rebinAx(nom[s], axes[ax], Form("toyNom_%d", ax)); }
      for(int t = 0; t < nToys; t++){
        TH2D *r2 = (TH2D*) resp[s]->Clone("toyR"); r2->SetDirectory(nullptr);
        for(int ix = 1; ix <= r2->GetNbinsX(); ix++) for(int iy = 1; iy <= r2->GetNbinsY(); iy++){
          double c = resp[s]->GetBinContent(ix, iy), e = resp[s]->GetBinError(ix, iy);
          if(c <= 0. || e <= 0.) continue;
          double ne = (c/e)*(c/e);
          r2->SetBinContent(ix, iy, rnd.Poisson(ne)*e*e/c);
        }
        TH1D *u = unfold(r2, stt, nIterNom[s], nomO.floor, "toyU"); u->Scale(1./nz);
        for(int ax = 0; ax < NAx; ax++){
          TH1D *ub = rebinAx(u, axes[ax], "toyUb");
          for(int i = 1; i <= axes[ax].n; i++){
            double n = nb[ax]->GetBinContent(i); if(n <= 0.) continue;
            double x = ub->GetBinContent(i)/n; s1[ax][i-1] += x; s2[ax][i-1] += x*x;
          }
          delete ub;
        }
        delete u; delete r2;
      }
      for(int ax = 0; ax < NAx; ax++){
        for(int i = 0; i < axes[ax].n; i++){
          double m = s1[ax][i]/nToys;
          S.u[ax][s][i] = sqrt(TMath::Max(0., s2[ax][i]/nToys - m*m));
        }
        delete nb[ax];
      }
      delete stt;
      printf("  response toys done: %s\n", sysTag[s]);
    }
    srcs.push_back(S);
  }

  // JEU: MC reco spectra shifted, unfolded with this response and N
  {
    std::vector<TH1D*> g[3];
    for(int k = 0; k < 3; k++) for(int s = 0; s < NS; s++)
      g[k].push_back(unfold(resp[s], jeuReco[s][k], nIterNom[s], nomO.floor, Form("jeu%d_%s", k, sysTag[s])));
    Source S; S.name = "JEU"; S.label = jeuPPCorr ? "jet energy scale (pp-PbPb corr.)" : "jet energy scale (pp-PbPb uncorr.)"; S.corr = true; S.ppUncorr = !jeuPPCorr;
    for(int ax = 0; ax < NAx; ax++)
      for(int k = 1; k <= 2; k++) S.d[ax].push_back(shifts(g[k].data(), g[0].data(), ax));
    srcs.push_back(S);
  }

  // JER: smeared response
  {
    std::vector<TH1D*> v(NS);
    for(int s = 0; s < NS; s++){
      TH2D *sm = smearResp(resp[s], Form("jer_%s", sysTag[s]));
      v[s] = jetsPerZ(s, nomO, nIterNom[s], sm, Form("jerU_%s", sysTag[s]));
      delete sm;
    }
    srcs.push_back(corrSource("JER", "jet energy resolution (+20%)", {v}));
  }

  // fake jets: as-is vs plateau removed (PbPb only; pp unchanged)
  {
    Opts o; o.fakeAlt = true;
    std::vector<TH1D*> v = runAll(o, "fake");
    delete v[0]; v[0] = nullptr;
    srcs.push_back(corrSource("fakeJets", "fake-jet subtraction", {v}));
  }

  // stitching windows
  {
    Opts a, b, c; a.mbLo = 140.; a.mbHi = 180.; b.mbHi = 190.; c.j100Lo = 220.;
    srcs.push_back(corrSource("stitchWindow", "stitching windows", {runAll(a, "stA"), runAll(b, "stB"), runAll(c, "stC")}));
  }

  // stitching normalisation statistics (uncorr)
  {
    Source S; S.name = "stitchNormStat"; S.label = "stitch normalisation stat."; S.corr = false;
    for(int ax = 0; ax < NAx; ax++) S.u[ax].assign(NS, std::vector<double>(axes[ax].n, 0.));
    for(int s = 0; s < NS; s++){
      TH1D *rs = (TH1D*) raw[s].j100->Clone("relStat"); rs->Reset(); rs->SetDirectory(nullptr);
      TH1D *st = stitch(s, nomO, "stStat", rs);
      // reco-level relative error, weighted by the reco content of each output bin
      for(int ax = 0; ax < NAx; ax++){
        for(int j = 1; j <= axes[ax].n; j++){
          double w = 0., we = 0.;
          for(int i = 1; i <= st->GetNbinsX(); i++){
            double x = st->GetBinCenter(i);
            if(x < axes[ax].edges[j-1] || x > axes[ax].edges[j]) continue;
            double c = TMath::Max(0., st->GetBinContent(i)); w += c; we += c*rs->GetBinContent(i);
          }
          S.u[ax][s][j-1] = w > 0. ? we/w : 0.;
        }
      }
      delete rs; delete st;
    }
    srcs.push_back(S);
  }

  // reco floor
  {
    Opts o; o.floor = 50.;
    srcs.push_back(corrSource("recoFloor", "reco floor (60 #rightarrow 50 GeV)", {runAll(o, "floor")}));
  }

  // N_Z statistics, muon efficiency (uncorr, flat in pT)
  {
    Source A; A.name = "NZstat"; A.label = "#it{N}_{Z} stat."; A.corr = false;
    Source B; B.name = "muonEff"; B.label = "muon efficiency (#it{N}_{Z})"; B.corr = false;
    for(int ax = 0; ax < NAx; ax++){
      A.u[ax].assign(NS, std::vector<double>(axes[ax].n, 0.)); B.u[ax].assign(NS, std::vector<double>(axes[ax].n, 0.));
      for(int s = 0; s < NS; s++){
        double nr; NZ(s, nomO, &nr);
        for(int i = 0; i < axes[ax].n; i++){ A.u[ax][s][i] = 1./sqrt(nr); B.u[ax][s][i] = 2.*muEffErr[s]/muEff[s]; }
      }
    }
    srcs.push_back(A); srcs.push_back(B);
  }

  // Z background from the same-sign count (uncorr, flat in pT)
  {
    Source S; S.name = "zBkg"; S.label = "#it{N}_{Z} background (same sign)"; S.corr = false;
    printf("\nzBkg: removed by OS - SS (bins < 0 -> 0) in %g-%g GeV:", nomO.zLo, nomO.zHi);
    for(int s = 0; s < NS; s++) printf("  %s %.2f%%", sysTag[s], 100.*sameSignFrac(s, nomO));
    printf("\n");
    for(int ax = 0; ax < NAx; ax++){
      S.u[ax].assign(NS, std::vector<double>(axes[ax].n, 0.));
      for(int s = 0; s < NS; s++){ const double f = sameSignFrac(s, nomO); for(int i = 0; i < axes[ax].n; i++) S.u[ax][s][i] = f; }
    }
    srcs.push_back(S);
  }

  // Z mass window, ratios only
  {
    Opts o; o.zLo = 70.; o.zHi = 110.;
    Source S; S.name = "massWindow"; S.label = "#it{N}_{Z} mass window"; S.corr = true; S.ratioOnly = true;
    for(int ax = 0; ax < NAx; ax++){
      std::vector<std::vector<double>> d(NS, std::vector<double>(axes[ax].n, 0.));
      for(int s = 0; s < NS; s++){ double f = NZ(s, nomO)/NZ(s, o) - 1.; for(int i = 0; i < axes[ax].n; i++) d[s][i] = f; }
      S.d[ax].push_back(d);
    }
    srcs.push_back(S);
  }

  // ---- outputs -----------------------------------------------------------------
  TFile *fo = TFile::Open(outRoot, "recreate");
  const int NSrc = srcs.size();
  for(int ax = 0; ax < NAx; ax++){
    const Axis &A = axes[ax];
    TH1D *nb[NS];
    for(int s = 0; s < NS; s++) nb[s] = rebinAx(nom[s], A, Form("h_nom_%s_%s", sysTag[s], A.tag));
    for(int q = 0; q < NQ; q++){
      int a, b; qSys(q, a, b);
      TH1D *v = (TH1D*) nb[a]->Clone(Form("h_nom_%s_%s", qTag(q).Data(), A.tag)); v->SetDirectory(nullptr);
      if(b >= 0) v->Divide(nb[b]);
      v->SetTitle(Form("%s;#it{p}_{T}^{jet} [GeV];%s", qLabel(q).Data(), b < 0 ? "jets per #it{N}_{Z} per bin" : "ratio of jets per #it{N}_{Z}"));
      TH1D *st = new TH1D(Form("h_statRel_%s_%s", qTag(q).Data(), A.tag), "stat.;#it{p}_{T}^{jet} [GeV];relative uncertainty", A.n, A.edges);
      TH1D *to = new TH1D(Form("h_sysRel_total_%s_%s", qTag(q).Data(), A.tag), "total systematic;#it{p}_{T}^{jet} [GeV];relative uncertainty", A.n, A.edges);
      std::vector<TH1D*> hs;
      for(int k = 0; k < NSrc; k++)
        hs.push_back(new TH1D(Form("h_sysRel_%s_%s_%s", srcs[k].name.Data(), qTag(q).Data(), A.tag), Form("%s;#it{p}_{T}^{jet} [GeV];relative uncertainty", srcs[k].label.Data()), A.n, A.edges));
      for(int i = 1; i <= A.n; i++){
        if(v->GetBinContent(i) <= 0.) continue;
        st->SetBinContent(i, v->GetBinError(i)/v->GetBinContent(i));
        for(int k = 0; k < NSrc; k++) hs[k]->SetBinContent(i, relOf(srcs[k], ax, q, i-1));
      }
      // a source with no pT trend is replaced by its mean over the reported
      // bins (headers/plotting/flattenSystematic.h); bins below ptReportMin
      // are left as they are and do not enter the fit
      if(flattenSources) for(int k = 0; k < NSrc; k++){
        double mean, F; int bLo = hs[k]->FindBin(ptReportMin + 1e-6);
        if(flattenIfNoTrend(hs[k], mean, F, bLo)) printf("  flattened %-14s %-24s %-5s mean %5.1f%%  F = %.1f\n", srcs[k].name.Data(), qLabel(q).Data(), A.tag, 100*mean, F);
      }
      for(int i = 1; i <= A.n; i++){
        if(v->GetBinContent(i) <= 0.) continue;
        double t2 = 0.;
        for(int k = 0; k < NSrc; k++){ double r = hs[k]->GetBinContent(i); t2 += r*r; }
        to->SetBinContent(i, sqrt(t2));
      }
      fo->cd(); v->Write(); st->Write(); to->Write(); for(auto h : hs) h->Write();
    }
  }

  // ---- printout (incl axis) ----------------------------------------------------
  for(int q = 0; q < NQ; q++){
    printf("\n=== %s (%%) ===\n%-8s %6s", qLabel(q).Data(), "pT", "stat");
    for(int k = 0; k < NSrc; k++) printf(" %8.8s", srcs[k].name.Data());
    printf(" %7s\n", "TOTAL");
    TH1D *st = (TH1D*) fo->Get(Form("h_statRel_%s_incl", qTag(q).Data())), *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s_incl", qTag(q).Data()));
    for(int i = 1; i <= NInclE - 1; i++){
      if(to->GetBinContent(i) <= 0.) continue;
      printf("%3.0f-%-4.0f %6.1f", inclEdges[i-1], inclEdges[i], 100*st->GetBinContent(i));
      for(int k = 0; k < NSrc; k++) printf(" %8.1f", 100*((TH1D*) fo->Get(Form("h_sysRel_%s_%s_incl", srcs[k].name.Data(), qTag(q).Data())))->GetBinContent(i));
      printf(" %7.1f\n", 100*to->GetBinContent(i));
    }
  }

  // ---- figures -----------------------------------------------------------------
  // breakdown: one panel per quantity, incl axis, reported range only
  const char *srcHex[12]  = {"#E69F00", "#CC79A7", "#0072B2", "#56B4E9", "#D55E00", "#009E73", "#009E73", "#999999", "#E69F00", "#CC79A7", "#0072B2", "#56B4E9"};
  const int   srcStyle[12] = {1, 1, 1, 2, 1, 1, 2, 3, 7, 7, 7, 7};
  // panels on top, one legend strip below shared by all of them
  auto breakdown = [&](int q0, int nq, int nx, int ny, const char *file){
    const double legH = ny > 1 ? 0.13 : 0.24;   // fraction of the canvas
    TCanvas *cv = new TCanvas(Form("cvB_%s", file), "", 520*nx, (int)(460*ny/(1. - legH)));
    TLegend *lg = nullptr;
    for(int p = 0; p < nq; p++){
      int q = q0 + p, col = p % nx, row = p / nx;
      double x1 = (double) col/nx, x2 = (double)(col + 1)/nx;
      double y2 = 1. - (1. - legH)*row/ny, y1 = 1. - (1. - legH)*(row + 1)/ny;
      cv->cd();
      TPad *pd = new TPad(Form("pd_%s_%d", file, p), "", x1, y1, x2, y2); pd->Draw(); pd->cd();
      pd->SetLeftMargin(0.14); pd->SetRightMargin(0.03); pd->SetTopMargin(0.09); pd->SetBottomMargin(0.13);
      TH1D *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s_incl", qTag(q).Data()))->Clone();
      TH1D *st = (TH1D*) fo->Get(Form("h_statRel_%s_incl", qTag(q).Data()))->Clone();
      double ymax = 0.;
      for(int i = 1; i <= to->GetNbinsX(); i++) if(to->GetBinLowEdge(i) >= ptReportMin - 1e-6) ymax = TMath::Max(ymax, TMath::Max(to->GetBinContent(i), st->GetBinContent(i)));
      TH1F *fr = pd->DrawFrame(ptReportMin, 0., inclEdges[NInclE-1], 100.*ymax*1.1);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("relative uncertainty [%]");
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.3);
      for(TH1D *h : {to, st}){ h->Scale(100.); for(int i = 0; i <= h->GetNbinsX()+1; i++) h->SetBinError(i, 0.); h->GetXaxis()->SetRangeUser(ptReportMin, inclEdges[NInclE-1]); }
      styleLine(to, "#000000", 5); to->Draw("HIST same");        // first, so the sources stay visible on it
      if(p == 0){ lg = makeLegend(0.03, 0.05, 0.99, 0.95); lg->SetTextFont(43); lg->SetTextSize(19); lg->SetNColumns(4); lg->AddEntry(to, "total syst.", "l"); }
      for(int k = 0; k < NSrc; k++){
        TH1D *h = (TH1D*) fo->Get(Form("h_sysRel_%s_%s_incl", srcs[k].name.Data(), qTag(q).Data()))->Clone();
        h->Scale(100.); for(int i = 0; i <= h->GetNbinsX()+1; i++) h->SetBinError(i, 0.);
        h->GetXaxis()->SetRangeUser(ptReportMin, inclEdges[NInclE-1]);
        styleLine(h, srcHex[k % 12], 2); h->SetLineStyle(srcStyle[k % 12]);
        h->Draw("HIST same");
        if(p == 0) lg->AddEntry(h, srcs[k].label, "l");
      }
      styleLine(st, "#000000", 2); st->SetLineStyle(2); st->Draw("HIST same");
      if(p == 0) lg->AddEntry(st, "stat.", "l");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.17, 0.935, Form("%s, calo jets: inclusive jets per #it{Z}", qLabel(q).Data()));
    }
    cv->cd();
    TPad *pl = new TPad(Form("pl_%s", file), "", 0., 0., 1., legH); pl->Draw(); pl->cd();
    lg->Draw();
    savePdfTight(cv, Form("%s/%s%s.pdf", figDir.Data(), file, sfx.Data()));
    delete cv;
  };
  breakdown(0, 5, 3, 2, "inclJetsPerZSys_caloJets_spectra");
  breakdown(5, 4, 2, 2, "inclJetsPerZSys_caloJets_PbPbOverPP");
  breakdown(9, 3, 3, 1, "inclJetsPerZSys_caloJets_RCP");

  // ratios with stat. bars and systematic boxes
  auto ratioFig = [&](int q0, int nq, int nx, int ny, const char *ytitle, const char *file){
    TCanvas *cv = new TCanvas(Form("cvR_%s", file), "", 520*nx, 460*ny);
    cv->Divide(nx, ny, 0.001, 0.001);
    for(int p = 0; p < nq; p++){
      int q = q0 + p;
      cv->cd(p + 1);
      gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
      TH1D *v  = (TH1D*) fo->Get(Form("h_nom_%s_incl", qTag(q).Data()))->Clone();
      TH1D *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s_incl", qTag(q).Data()));
      double ymax = 0.;
      for(int i = 1; i <= v->GetNbinsX(); i++) if(v->GetBinLowEdge(i) >= ptReportMin - 1e-6)
        ymax = TMath::Max(ymax, v->GetBinContent(i)*(1. + to->GetBinContent(i)) + v->GetBinError(i));
      TH1F *fr = gPad->DrawFrame(ptReportMin, 0., inclEdges[NInclE-1], TMath::Max(1.3, 1.35*ymax));
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle(ytitle);
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.3);
      TLine *one = new TLine(ptReportMin, 1., inclEdges[NInclE-1], 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
      const int col = TColor::GetColor("#D55E00");
      for(int i = 1; i <= v->GetNbinsX(); i++){
        double y = v->GetBinContent(i); if(y <= 0. || v->GetBinLowEdge(i) < ptReportMin - 1e-6) continue;
        TBox *bx = new TBox(v->GetBinLowEdge(i), y*(1. - to->GetBinContent(i)), v->GetBinLowEdge(i+1), y*(1. + to->GetBinContent(i)));
        bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
      }
      for(int i = 1; i <= v->GetNbinsX(); i++) if(v->GetBinLowEdge(i) < ptReportMin - 1e-6){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); }
      styleH(v, "#000000", markFilledCircle, 1.1); v->Draw("E1 X0 same");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.17, 0.935, Form("%s, calo jets", qLabel(q).Data()));
      if(p == 0){
        TLegend *lg = makeLegend(0.17, 0.74, 0.70, 0.88, 0.042);
        lg->AddEntry(v, "stat.", "pe");
        TBox *lb = new TBox(); lb->SetFillColorAlpha(col, 0.30); lb->SetLineColor(col);
        lg->AddEntry(lb, jeuPPCorr ? "total syst. (JEU pp-PbPb corr.)" : "total syst. (JEU pp-PbPb uncorr.)", "f"); lg->Draw();
      }
    }
    savePdfTight(cv, Form("%s/%s%s.pdf", figDir.Data(), file, sfx.Data()));
    delete cv;
  };
  // the spectra themselves: one panel per system, stat. bars and systematic
  // boxes, pp repeated as open markers in every PbPb panel; legend in the spare cell
  {
    TCanvas *cv = new TCanvas("cvSpec", "", 520*3, 460*2);
    cv->Divide(3, 2, 0.001, 0.001);
    const int col = TColor::GetColor("#D55E00");
    TH1D *ppD = nullptr;
    for(int q = 0; q < 5; q++){
      cv->cd(q + 1); gPad->SetLogy();
      gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
      TH1D *v  = (TH1D*) fo->Get(Form("h_nom_%s_incl", qTag(q).Data()))->Clone(Form("spec_%d", q)); v->SetDirectory(nullptr);
      TH1D *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s_incl", qTag(q).Data()));
      v->Scale(1., "width");
      double ymax = 0., ymin = 1e30;
      for(int i = 1; i <= v->GetNbinsX(); i++) if(v->GetBinLowEdge(i) >= ptReportMin - 1e-6 && v->GetBinContent(i) > 0.){
        ymax = TMath::Max(ymax, v->GetBinContent(i)*(1. + to->GetBinContent(i))); ymin = TMath::Min(ymin, v->GetBinContent(i)*(1. - to->GetBinContent(i))); }
      if(q == 0){ ppD = (TH1D*) v->Clone("spec_ppRef"); ppD->SetDirectory(nullptr); }
      else for(int i = 1; i <= ppD->GetNbinsX(); i++) if(ppD->GetBinLowEdge(i) >= ptReportMin - 1e-6 && ppD->GetBinContent(i) > 0.){ ymax = TMath::Max(ymax, ppD->GetBinContent(i)); ymin = TMath::Min(ymin, ppD->GetBinContent(i)); }
      TH1F *fr = gPad->DrawFrame(ptReportMin, 0.3*ymin, inclEdges[NInclE-1], 5.*ymax);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("jets per #it{N}_{Z} per GeV");
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.5);
      for(int i = 1; i <= v->GetNbinsX(); i++){
        double y = v->GetBinContent(i); if(y <= 0. || v->GetBinLowEdge(i) < ptReportMin - 1e-6) continue;
        TBox *bx = new TBox(v->GetBinLowEdge(i), y*(1. - to->GetBinContent(i)), v->GetBinLowEdge(i+1), y*(1. + to->GetBinContent(i)));
        bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
      }
      if(q > 0){
        TH1D *pr = (TH1D*) ppD->Clone(Form("spec_ppRef_%d", q)); pr->SetDirectory(nullptr);
        for(int i = 1; i <= pr->GetNbinsX(); i++) if(pr->GetBinLowEdge(i) < ptReportMin - 1e-6){ pr->SetBinContent(i, -999.); pr->SetBinError(i, 0.); }
        styleH(pr, "#999999", markOpenSquare, 1.0); pr->Draw("E1 X0 same");
      }
      for(int i = 1; i <= v->GetNbinsX(); i++) if(v->GetBinLowEdge(i) < ptReportMin - 1e-6 || v->GetBinContent(i) <= 0.){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); }
      styleH(v, "#000000", markFilledCircle, 1.1); v->Draw("E1 X0 same");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.19, 0.935, Form("%s, calo jets", qLabel(q).Data()));
    }
    cv->cd(6);
    TLegend *lg = makeLegend(0.08, 0.50, 0.95, 0.85, 0.055);
    TH1D *lv = (TH1D*) ppD->Clone("legSpec"); styleH(lv, "#000000", markFilledCircle, 1.1);
    TH1D *lp = (TH1D*) ppD->Clone("legSpecPP"); styleH(lp, "#999999", markOpenSquare, 1.0);
    TBox *lb = new TBox(); lb->SetFillColorAlpha(col, 0.30); lb->SetLineColor(col);
    lg->AddEntry(lv, "unfolded, stat.", "pe"); lg->AddEntry(lb, "total syst.", "f"); lg->AddEntry(lp, "pp, for reference", "pe"); lg->Draw();
    savePdfTight(cv, Form("%s/inclJetsPerZ_caloJets_spectra_withSys%s.pdf", figDir.Data(), sfx.Data()));
    delete cv;
  }
  ratioFig(5, 4, 2, 2, "jets per #it{N}_{Z}: PbPb / pp", "inclJetsPerZ_caloJets_PbPbOverPP_withSys");
  ratioFig(9, 3, 3, 1, "jets per #it{N}_{Z}: class / 50-80%", "inclJetsPerZ_caloJets_RCP_withSys");

  fo->cd();
  TNamed("info", Form("calo inclusive jets per Z systematics; JEU pp-PbPb %s; nominal N_iter pp/C1-C4 = %d/%d/%d/%d/%d (closure min MSE); "
                      "%d response toys; JER extra smear %.3f x sigma; fake nominal %s, variation %s; see the macro header.",
                      jeuPPCorr ? "correlated" : "uncorrelated", nIterNom[0], nIterNom[1], nIterNom[2], nIterNom[3], nIterNom[4], nToys, jerExtra,
                      gSystem->BaseName(fFakeNom.Data()), gSystem->BaseName(fFakeAlt.Data()))).Write();
  fo->Close();
  printf("\nwritten %s\nfigures in %s\n", outRoot.Data(), figDir.Data());
}
