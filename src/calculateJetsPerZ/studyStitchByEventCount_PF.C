// studyStitchByEventCount_PF.C -- 2026-10-21
//
// Does the inclusive-jet trigger stitch need spectrum matching? Normalizes
// each trigger sample to Jet100-sample units by EVENT COUNTS on the trigger
// bits instead, and compares the result with the nominal shape-matched stitch
// (calculateJetsPerZ.cc stitchSamples, MBcaloMatched mode, turn-on edges; the
// logic is copied below as stitchNominal, nothing in that file is changed).
//
// Count normalizations, per PbPb coarse class (5% slices summed) and pp:
//   k_MB = N_J100(HardProbes / HighEGJet) / N_(MB & Jet100 bit)
//          both from h_vz_jet100 (filled for every event with the bit, before
//          any jet-trigger gate). Jet100 is unprescaled, so this is L_HP/L_MB.
//   k_80 = N_J100 / N_(Jet80 & Jet100)
//          from h_leadJetPt_jet100 (Jet100 file) and
//          h_leadJetPt_jet80_and_jet100 (Jet80 file). h_vz cannot be used: the
//          Jet80 and Jet100 scans fill h_vz before the jet-trigger gate, so
//          their h_vz* are identical. Only the 2026-10-06 ultraFine HardProbes
//          scans book the and-histogram, so the old-convention set (2026-05-05
//          files) BORROWS k_80 from them. N_and/N_J100 is 0.463-0.464 in every
//          class, so the borrowed value is not where any effect hides.
//          pp: the Jet100 file's h_leadJetPt_jet80 is already Jet100-gated,
//          i.e. N_and; Jet80 is effectively unprescaled in pp (k_80 = 1.004).
//   MinBias jets in Jet100 units: k_MB x (MB counts - N_MB x fake jets/event),
//   with the nominal fake estimate (fakeJets_leakSubFit.root).
//
// Plateaus:
//   jet80OverJet100_<set>.pdf   Jet80/Jet100 inclusive-jet ratio, Jet80 scaled by
//          k_80; the raw ratio is flat at N_and/N_J100 (~0.46) once Jet100 is
//          fully efficient. Plateau = weighted mean over [200,400]; switch
//          Jet80 -> Jet100 (sw2) = lowest edge from which every bin up to 400 is
//          within 2 sigma + 1% of the plateau (one isolated outlier tolerated).
//          Errors binomial where Jet80 <= Jet100 (the Jet80&Jet100 jets are a
//          subset of the Jet100 jets), Poisson otherwise.
//   minBiasOverTriggered_<set>.pdf  top: k_MB MB / Jet100, 1 if the count
//          normalization closes; bottom: k_MB MB / (k_80 Jet80), with the
//          nominal matching window shaded. Plateaus over [max(sw2,160),300];
//          switch MB -> Jet80 (sw1) scanned down from 300 as above.
// stitchedEventCountOverNominal_<set>.pdf: count-based stitch (MB < sw1 <=
//   Jet80 < sw2 <= Jet100) over the nominal one, segments shaded by sample.
// stitchedSpectra_<set>.pdf: each stitched spectrum over its own smooth fit,
//   event-count / nominal below; chi2/ndf of each fit as a smoothness measure.
// normalizationFactors_summary.pdf: shape-matched / count-based k_MB and k_80
//   per system, both input sets; and N_J100 previous / current centrality binning.
// Figures are publication style (gridPads.h, pixel fonts, legends above the panels).
//
// Input sets:
//   "nominal"  the MBcaloMatched chain's own files: PbPb MinBias calo-matched
//              2026-10-06 ultraFine, PbPb Jet80/Jet100 plain PF 2026-05-05
//              (OLD hiBin convention, ~3% class migration), pp plain PF.
//   "UF"       the same with the 2026-10-06 caloJetMatched ultraFine
//              Jet80/Jet100 (new convention, calo-matched like the MinBias
//              leg). pp unchanged.
// HardProbes is ~2.2% short of SingleMuon (missing files, flat in centrality);
// that cancels here, since every sample is normalized to the Jet100 sample.
//
// Run from this directory:  root -l -b -q studyStitchByEventCount_PF.C
// Figures: figures/JetsPerZ/stitchByEventCount/, table also written there.

#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/ratioPanel.h"
#include "../../headers/plotting/gridPads.h"
#include "TBox.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include <fstream>
#include <algorithm>
#include <vector>

namespace sbec {

const TString outDir  = "../../figures/JetsPerZ/stitchByEventCount/";
const TString fakePath = "../../rootFiles/fakeJets/fakeJets_leakSubFit.root";
const TString sc  = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/";
const TString sib = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/";

const TString fMB      = sc + "PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
const TString fJ80old  = sib + "PbPb/latest/PbPb_HardProbes_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-5-5.root";
const TString fJ100old = sib + "PbPb/latest/PbPb_HardProbes_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-5-5.root";
const TString fJ80UF   = sc + "PbPb/PbPb_HardProbes_manualJEC_caloJetMatched_Jet80HLT_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
const TString fJ100UF  = sc + "PbPb/PbPb_HardProbes_manualJEC_caloJetMatched_Jet100HLT_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
const TString fppMB    = sc + "pp/pp_MinBias_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-6.root";
const TString fppJ60   = sib + "pp/latest/pp_HighEGJet_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_2026-3-10.root";
const TString fppJ80   = sc + "pp/pp_HighEGJet_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root";
const TString fppJ100  = sc + "pp/pp_HighEGJet_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root";

// nominal turn-on edges, index pp, 0-10, 10-30, 30-50, 50-80 (calculateJetsPerZ.cc)
const double turnOnJ80Lo[5]  = {115., 140., 145., 115., 120.};
const double turnOnJ100Lo[5] = {140., 155., 155., 140., 140.};

// display order, peripheral to central: pp, 50-80, 30-50, 10-30, 0-10 (index as above)
const int   NSys = 5;
const int   dispIdx[NSys] = {0, 4, 3, 2, 1};
const char *sysLabel[NSys] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};   // by index

const double eFine[]   = {60,65,70,75,80,85,90,95,100,105,110,115,120,125,130,135,140,145,150,155,160,
                          165,170,175,180,185,190,195,200,210,220,230,240,250,260,280,300,350,400,500};
const int    nFine     = sizeof(eFine)/sizeof(double) - 1;
const double eCoarse[] = {60,70,80,90,100,110,120,130,140,150,160,170,180,190,200,220,250,300,400,500};
const int    nCoarse   = sizeof(eCoarse)/sizeof(double) - 1;

const double tolFrac = 0.01;   // flatness: |r - P| < 2 sigma + 1% of P

struct SysResult {
  // inputs (counts unless noted)
  TH1D *mb = nullptr, *fake = nullptr /*per event*/, *j60 = nullptr, *j80 = nullptr, *j100 = nullptr;
  double nMB = 0, nMBJ100 = 0, nJ100 = 0, nAnd = 0, nJ100lead = 0;
  // normalizations
  double kMB = 0, kMBe = 0, k80 = 0, k80e = 0;
  double kMBsh = 0, kMBshe = 0, k80sh = 0, k80she = 0;
  // plateaus / switches
  double P80 = 0, P80e = 0, PMB = 0, PMBe = 0, PMB80 = 0, PMB80e = 0, sw1 = 0, sw2 = 0;
  // k_MB MB(raw, not fake-subtracted, as the nominal window) / k_80 Jet80 over
  // the nominal MinBias window [J80Lo, J80Lo+40]; for PbPb exactly
  // k_MB^shape/k_MB^count = (k_80^shape/k_80^count) / rWin
  double rWin = 0, rWinE = 0;
  TH1D *r80 = nullptr, *rMB = nullptr, *rMB80 = nullptr;
  TH1D *nom = nullptr, *cnt = nullptr;
};

// ---- run options (arguments of the main function)
// gEtaMax < 1.6: jet spectra projected from h_inclRecoJetPt_inclRecoJetEta to
// |eta| < gEtaMax (the PbPb jet triggers are HLT ...Eta1p5; jets at 1.5 < |eta| < 1.6
// enter a triggered sample only through another jet in the event). The fake-jet
// estimate (|eta| < 1.6) is scaled by gEtaMax/1.6, i.e. taken flat in eta.
// gLateSwitch: every switch point at least the nominal trigger turn-on edge
// (high-statistics trigger efficiency, deriveTriggerThresholds_PFJets.C), and
// in 0-10% at least lateSw1C1 / lateSw2C1 (the central turn-on runs later).
double gEtaMax = 1.6;
bool   gLateSwitch = false;
const double lateSw1C1 = 170., lateSw2C1 = 180.;
TString gSfx = "";

TH1D* etaProj(TH2D *h2, const char *name){
  int y1 = h2->GetYaxis()->FindBin(-gEtaMax + 1e-6), y2 = h2->GetYaxis()->FindBin(gEtaMax - 1e-6);
  TH1D *p = h2->ProjectionX(name, y1, y2, "e"); p->SetDirectory(nullptr);
  return p;
}
bool etaRestricted(){ return gEtaMax < 1.6 - 1e-6; }

TH1D* getCls(TFile *f, const char *base, int ci, const char *tag){
  if(etaRestricted()){
    TString b2 = TString(base) + "_inclRecoJetEta";
    TH2D *h2 = nullptr;
    if(TString(f->GetName()).Contains("ultraFineCentBins")) h2 = coarseSum2(f, b2, ci, tag);
    else{ f->GetObject(Form("%s_C%d", b2.Data(), ci+1), h2); }
    if(!h2){ printf("ERROR: %s class %d missing in %s\n", b2.Data(), ci, f->GetName()); return nullptr; }
    return etaProj(h2, Form("%s_eta_%s_%d", base, tag, ci));
  }
  TString n = f->GetName();
  TH1D *h = nullptr;
  if(n.Contains("ultraFineCentBins")) h = coarseSum1(f, base, ci, tag);
  else{
    TH1D *g = nullptr; f->GetObject(Form("%s_C%d", base, ci+1), g);
    if(g){ h = (TH1D*) g->Clone(Form("%s_%s_%d", base, tag, ci)); h->SetDirectory(nullptr); }
  }
  if(!h) printf("ERROR: %s class %d missing in %s\n", base, ci, n.Data());
  return h;
}
double evCls(TFile *f, const char *base, int ci){
  if(TString(f->GetName()).Contains("ultraFineCentBins")) return coarseEvents(f, ci, base);
  TH1D *g = nullptr; f->GetObject(Form("%s_C%d", base, ci+1), g);
  return g ? g->Integral(0, g->GetNbinsX()+1) : -1.;
}
TH1D* getPP(TFile *f, const char *base, const char *tag){
  if(etaRestricted()){
    TH2D *h2 = nullptr; f->GetObject(Form("%s_inclRecoJetEta", base), h2);
    if(!h2){ printf("ERROR: %s_inclRecoJetEta missing in %s\n", base, f->GetName()); return nullptr; }
    return etaProj(h2, Form("%s_eta_%s", base, tag));
  }
  TH1D *g = nullptr; f->GetObject(base, g);
  if(!g){ printf("ERROR: %s missing in %s\n", base, f->GetName()); return nullptr; }
  TH1D *h = (TH1D*) g->Clone(Form("%s_%s", base, tag)); h->SetDirectory(nullptr);
  return h;
}
double integ(TH1D *h, double lo, double hi, double &err){
  return h->IntegralAndError(h->FindBin(lo + 0.01), h->FindBin(hi - 0.01), err);
}

// ---- copy of calculateJetsPerZ.cc stitchSamples, MBcaloMatched + turn-on edges.
// h_jetMB and h_fakeJets per MinBias event, as normalizeMinBiasDataByNEvent leaves
// them. Also returns the MinBias scale s (per-event MB -> Jet100 units) and the
// Jet80 scale, with their statistical errors from the window integrals.
TH1D* stitchNominal(TH1D *h_jetMB, TH1D *h_fakeJets, TH1D *h_jet60, TH1D *h_jet80, TH1D *h_jet100,
                    bool isPP, bool isPbPb, int sysIdx, const char *name,
                    double &sMB, double &sMBe, double &k80, double &k80e){
  TH1D *h_return = (TH1D*) h_jet100->Clone(name); h_return->SetDirectory(nullptr);
  const double smallShift = 0.01;
  double jet80_pTmin  = turnOnJ80Lo[sysIdx];
  double jet60_pTmin  = jet80_pTmin;
  double jet100_pTmin = turnOnJ100Lo[sysIdx];

  double e100, e80, e60 = 0;
  double N_jet100 = h_jet100->IntegralAndError(h_jet100->FindBin(jet100_pTmin + smallShift), h_jet100->FindBin(500. - smallShift), e100);
  double N_jet80  = h_jet80 ->IntegralAndError(h_jet80 ->FindBin(jet100_pTmin + smallShift), h_jet80 ->FindBin(500. - smallShift), e80);
  const bool mbToJet80 = isPbPb || !h_jet60;
  double N_jet60 = h_jet60 ? h_jet60->IntegralAndError(h_jet60->FindBin(jet80_pTmin + smallShift), h_jet60->FindBin(jet100_pTmin - smallShift), e60) : 0.;
  double mbNormLo = jet80_pTmin, mbNormHi = jet80_pTmin + 40.;
  double eMB;
  double N_jetMB = h_jetMB->IntegralAndError(h_jetMB->FindBin(mbNormLo + smallShift), h_jetMB->FindBin(mbNormHi - smallShift), eMB);

  k80 = N_jet100 / N_jet80;
  // Jet80 jets above the Jet100 edge are ~46% a subset of the Jet100 ones in
  // PbPb; quoted as independent, a mild overestimate
  k80e = k80 * sqrt(pow(e100/N_jet100, 2) + pow(e80/N_jet80, 2));
  TH1D *h_jet80_scaled = (TH1D*) h_jet80->Clone(Form("%s_j80s", name));
  h_jet80_scaled->Scale(k80);
  double N_jet80_scaled = h_jet80_scaled->Integral(h_jet80_scaled->FindBin(jet80_pTmin + smallShift), h_jet80_scaled->FindBin(jet100_pTmin - smallShift));

  TH1D *h_jet60_scaled = nullptr;
  if(h_jet60){
    h_jet60_scaled = (TH1D*) h_jet60->Clone(Form("%s_j60s", name));
    h_jet60_scaled->Scale(N_jet80_scaled / N_jet60);
  }
  double eRef;
  TH1D *ref = mbToJet80 ? h_jet80_scaled : h_jet60_scaled;
  double N_ref = ref->IntegralAndError(ref->FindBin(mbNormLo + smallShift), ref->FindBin(mbNormHi - smallShift), eRef);

  sMB  = N_ref / N_jetMB;
  sMBe = sMB * sqrt(pow(eMB/N_jetMB, 2) + pow(eRef/N_ref, 2) + (mbToJet80 ? 0. : pow(e60/N_jet60, 2)));

  TH1D *h_jetMB_scaled = (TH1D*) h_jetMB->Clone(Form("%s_mbs", name));
  h_jetMB_scaled->Scale(sMB);
  TH1D *h_fakeJets_scaled = (TH1D*) h_fakeJets->Clone(Form("%s_fks", name));
  h_fakeJets_scaled->Scale(sMB);
  if(isPbPb) h_jetMB_scaled->Add(h_fakeJets_scaled, -1);

  for(int i = 0; i < h_return->GetSize(); i++){
    double pT = h_return->GetBinCenter(i);
    TH1D *src = nullptr;
    if(pT < jet60_pTmin) src = h_jetMB_scaled;
    else if(pT > jet60_pTmin && pT < jet80_pTmin && h_jet60_scaled) src = h_jet60_scaled;
    else if(pT > jet80_pTmin && pT < jet100_pTmin) src = h_jet80_scaled;
    else if(pT > jet100_pTmin) src = h_jet100;
    if(!src) continue;
    h_return->SetBinContent(i, src->GetBinContent(i));
    h_return->SetBinError(i, src->GetBinError(i));
  }
  delete h_jet80_scaled; delete h_jetMB_scaled; delete h_fakeJets_scaled;
  if(h_jet60_scaled) delete h_jet60_scaled;
  return h_return;
}

// MinBias in Jet100 units by event count, fake-subtracted (PbPb). Fake errors
// are not propagated: the estimate is a fit, treated as fixed here.
TH1D* mbCountUnits(SysResult &r, bool isPbPb, const char *name){
  TH1D *h = (TH1D*) r.mb->Clone(name); h->SetDirectory(nullptr);
  if(isPbPb){
    TH1D *f = (TH1D*) r.fake->Clone(Form("%s_fk", name));
    f->Scale(r.nMB);
    for(int b = 0; b <= f->GetNbinsX()+1; b++) f->SetBinError(b, 0.);
    h->Add(f, -1);
    delete f;
  }
  h->Scale(r.kMB);
  return h;
}

TH1D* stitchCount(SysResult &r, bool isPbPb, const char *name){
  TH1D *mb  = mbCountUnits(r, isPbPb, Form("%s_mb", name));
  TH1D *out = (TH1D*) r.j100->Clone(name); out->SetDirectory(nullptr);
  for(int i = 0; i < out->GetSize(); i++){
    double pT = out->GetBinCenter(i);
    double v, e;
    if(pT < r.sw1){ v = mb->GetBinContent(i); e = mb->GetBinError(i); }
    else if(pT < r.sw2){ v = r.k80*r.j80->GetBinContent(i); e = r.k80*r.j80->GetBinError(i); }
    else{ v = r.j100->GetBinContent(i); e = r.j100->GetBinError(i); }
    out->SetBinContent(i, v); out->SetBinError(i, e);
  }
  delete mb;
  return out;
}

double plateau(TH1D *r, double lo, double hi, double &err){
  double sw = 0, swx = 0;
  for(int b = 1; b <= r->GetNbinsX(); b++){
    double x = r->GetBinCenter(b);
    if(x < lo || x > hi) continue;
    double v = r->GetBinContent(b), e = r->GetBinError(b);
    if(v == kAbsent || e <= 0.) continue;
    sw += 1./(e*e); swx += v/(e*e);
  }
  if(sw <= 0.){ err = 0.; return 0.; }
  err = 1./sqrt(sw);
  return swx/sw;
}
// Lowest bin edge, scanning DOWN from hiRef, from which every bin is flat.
double flatFrom(TH1D *r, double P, double hiRef, double searchLo){
  int b = r->FindBin(hiRef - 1e-6);
  double edge = r->GetXaxis()->GetBinUpEdge(b);
  auto fails = [&](int i){
    if(i < 1) return true;
    double v = r->GetBinContent(i), e = r->GetBinError(i);
    if(v == kAbsent || e <= 0.) return false;
    return fabs(v - P) > 2.*e + tolFrac*P;
  };
  // one isolated outlier is tolerated (it is still inside the stitched range);
  // two failing bins in a row end the plateau
  for(; b >= 1; b--){
    if(r->GetXaxis()->GetBinLowEdge(b) < searchLo - 1e-6) break;
    if(fails(b) && fails(b-1)) break;
    if(!fails(b)) edge = r->GetXaxis()->GetBinLowEdge(b);
  }
  return edge;
}

// raw Jet80/Jet100 with binomial errors where the Jet80 jets are a subset
TH1D* ratio80(TH1D *j80, TH1D *j100, const char *name){
  TH1D *a = rebinTo(j80,  nFine, eFine, Form("%s_a", name));
  TH1D *b = rebinTo(j100, nFine, eFine, Form("%s_b", name));
  TH1D *r = (TH1D*) a->Clone(name); r->SetDirectory(nullptr);
  for(int i = 1; i <= r->GetNbinsX(); i++){
    double n = a->GetBinContent(i), d = b->GetBinContent(i);
    if(d <= 0.){ r->SetBinContent(i, kAbsent); r->SetBinError(i, 0.); continue; }
    double v = n/d;
    double e = (n <= d) ? sqrt(v*(1.-v)/d) : v*sqrt(1./std::max(n,1.) + 1./d);
    r->SetBinContent(i, v); r->SetBinError(i, e);
  }
  delete a; delete b;
  return r;
}
TH1D* ratioCoarse(TH1D *num, TH1D *den, const char *name){
  TH1D *a = rebinTo(num, nCoarse, eCoarse, Form("%s_a", name));
  TH1D *b = rebinTo(den, nCoarse, eCoarse, Form("%s_b", name));
  TH1D *r = makeRatio(a, b, name, RatioErr::kBoth);
  delete a; delete b;
  return r;
}

// ------------------------------------------------------------------ one set
void runSet(const TString &set, SysResult R[NSys]){
  const bool uf = (set == "UF");
  TFile *fmb  = TFile::Open(fMB);
  TFile *f80  = TFile::Open(uf ? fJ80UF  : fJ80old);
  TFile *f100 = TFile::Open(uf ? fJ100UF : fJ100old);
  TFile *f80n = TFile::Open(fJ80UF), *f100n = TFile::Open(fJ100UF);   // k_80 source
  TFile *ffk  = TFile::Open(fakePath);
  TFile *pmb = TFile::Open(fppMB), *p60 = TFile::Open(fppJ60), *p80 = TFile::Open(fppJ80), *p100 = TFile::Open(fppJ100);
  if(!fmb || !f80 || !f100 || !f80n || !f100n || !ffk || !pmb || !p60 || !p80 || !p100){
    printf("ERROR: cannot open an input file\n"); return;
  }

  for(int s = 0; s < NSys; s++){
    SysResult &r = R[s];
    const bool pp = (s == 0);
    const int ci = s - 1;
    TString tag = Form("%s_%d", set.Data(), s);
    if(pp){
      r.mb   = getPP(pmb,  "h_inclRecoJetPt", tag);
      r.j60  = getPP(p60,  "h_inclRecoJetPt", tag + "60");
      r.j80  = getPP(p80,  "h_inclRecoJetPt", tag + "80");
      r.j100 = getPP(p100, "h_inclRecoJetPt", tag + "100");
      TH1D *fk = nullptr; ffk->GetObject("h_fakeJets_C4", fk);   // passed but unused for pp, as nominal
      r.fake = (TH1D*) fk->Clone(Form("fk_%s", tag.Data())); r.fake->SetDirectory(nullptr);
      r.fake->Scale(gEtaMax/1.6);
      r.nMB     = ((TH1D*) pmb ->Get("h_vz"))->Integral(0, -1);
      r.nMBJ100 = ((TH1D*) pmb ->Get("h_vz_jet100"))->Integral(0, -1);
      r.nJ100   = ((TH1D*) p100->Get("h_vz_jet100"))->Integral(0, -1);
      r.nJ100lead = ((TH1D*) p100->Get("h_leadJetPt_jet100"))->Integral(0, -1);
      r.nAnd      = ((TH1D*) p100->Get("h_leadJetPt_jet80"))->Integral(0, -1);   // Jet100-gated file
    }
    else{
      r.mb   = getCls(fmb,  "h_inclRecoJetPt", ci, tag + "mb");
      r.j80  = getCls(f80,  "h_inclRecoJetPt", ci, tag + "80");
      r.j100 = getCls(f100, "h_inclRecoJetPt", ci, tag + "100");
      TH1D *fk = nullptr; ffk->GetObject(Form("h_fakeJets_C%d", ci+1), fk);
      r.fake = (TH1D*) fk->Clone(Form("fk_%s", tag.Data())); r.fake->SetDirectory(nullptr);
      r.fake->Scale(gEtaMax/1.6);
      r.nMB     = evCls(fmb,  "h_vz", ci);
      r.nMBJ100 = evCls(fmb,  "h_vz_jet100", ci);
      r.nJ100   = evCls(f100, "h_vz_jet100", ci);
      TH1D *l100 = coarseSum1(f100n, "h_leadJetPt_jet100", ci, tag + "l100");
      TH1D *land = coarseSum1(f80n,  "h_leadJetPt_jet80_and_jet100", ci, tag + "land");
      r.nJ100lead = l100->Integral(0, -1);
      r.nAnd      = land->Integral(0, -1);
      delete l100; delete land;
    }

    // count normalizations, binomial (the numerator events are a subset)
    double fMBc = r.nMBJ100 / r.nJ100;
    r.kMB  = 1./fMBc;
    r.kMBe = r.kMB * sqrt((1. - fMBc)/r.nMBJ100);
    double f80c = r.nAnd / r.nJ100lead;
    r.k80  = 1./f80c;
    r.k80e = r.k80 * sqrt((1. - f80c)/r.nAnd);

    // nominal stitch on per-event MinBias
    TH1D *mbEvt = (TH1D*) r.mb->Clone(Form("mbEvt_%s", tag.Data())); mbEvt->SetDirectory(nullptr);
    mbEvt->Scale(1./r.nMB);
    double sMB, sMBe;
    r.nom = stitchNominal(mbEvt, r.fake, pp ? r.j60 : nullptr, r.j80, r.j100, pp, !pp, s,
                          Form("nom_%s", tag.Data()), sMB, sMBe, r.k80sh, r.k80she);
    r.kMBsh  = sMB / r.nMB;
    r.kMBshe = sMBe / r.nMB;
    delete mbEvt;

    // plateaus and switch points
    r.r80 = ratio80(r.j80, r.j100, Form("r80_%s", tag.Data()));
    r.P80 = plateau(r.r80, 200., 400., r.P80e);           // raw, ~1/prescale
    r.sw2 = flatFrom(r.r80, r.P80, 400., 100.);
    if(gLateSwitch) r.sw2 = std::max({r.sw2, turnOnJ100Lo[s], s == 1 ? lateSw2C1 : 0.});
    r.r80->Scale(r.k80);                                    // drawn as count closure

    TH1D *mbU  = mbCountUnits(r, !pp, Form("mbU_%s", tag.Data()));
    TH1D *j80U = (TH1D*) r.j80->Clone(Form("j80U_%s", tag.Data())); j80U->SetDirectory(nullptr);
    j80U->Scale(r.k80);
    r.rMB   = ratioCoarse(mbU, r.j100, Form("rMB_%s", tag.Data()));
    r.rMB80 = ratioCoarse(mbU, j80U,   Form("rMB80_%s", tag.Data()));
    const double refLo = std::max(r.sw2, 160.), refHi = 300.;
    r.PMB   = plateau(r.rMB,   refLo, refHi, r.PMBe);
    r.PMB80 = plateau(r.rMB80, refLo, refHi, r.PMB80e);
    r.sw1 = flatFrom(r.rMB80, r.PMB80, refHi, 70.);
    if(gLateSwitch) r.sw1 = std::max({r.sw1, turnOnJ80Lo[s], s == 1 ? lateSw1C1 : 0.});
    if(r.sw1 > r.sw2) r.sw1 = r.sw2;
    if(!pp){
      const double wLo = turnOnJ80Lo[s], wHi = wLo + 40.;
      double eM, e8;
      double nM = integ(r.mb, wLo, wHi, eM), n8 = integ(r.j80, wLo, wHi, e8);
      r.rWin  = r.kMB*nM / (r.k80*n8);
      r.rWinE = r.rWin*sqrt(pow(eM/nM, 2) + pow(e8/n8, 2));
    }
    delete mbU; delete j80U;

    r.cnt = stitchCount(r, !pp, Form("cnt_%s", tag.Data()));
  }
}

// ------------------------------------------------------------------ figures
// Publication style: panels sharing borders (gridPads.h), peripheral -> central,
// thick lines, large markers. All text in pixel fonts (43), so every panel of a
// row carries the same text size; legends and descriptions sit in a band above
// the panels instead of on top of the data.
const char *sysTitle[NSys] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};   // by index
TString jetDefS(){ return Form("anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < %.1f", gEtaMax); }
#define jetDef jetDefS().Data()
const int pxLabel = 32, pxTitle = 40, pxPanel = 36, pxLeg = 32, pxInfo = 30;

const char* binningNote(const TString &set){
  return set == "UF" ? "current centrality binning, calo-matched" : "previous centrality binning";
}

// shared-border frame with pixel-size labels on the outer edges only
TH1F* frameAt(GridPads &g, int ix, int iy, double x1, double y1, double x2, double y2){
  g.at(ix, iy)->cd();
  TH1F *fr = gPad->DrawFrame(x1, y1, x2, y2);
  g.styleFrame(fr, ix, iy);
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetTickLength(0.025); }
  fr->GetXaxis()->SetLabelSize(g.bottom(iy) ? pxLabel : 0);
  fr->GetYaxis()->SetLabelSize(g.left(ix)   ? pxLabel : 0);
  fr->GetXaxis()->SetLabelOffset(0.015);
  return fr;
}
void ptext(GridPads &g, int ix, int iy, double down, const char *s, int px, int font = 43, int align = 13){
  TLatex la; la.SetNDC(); la.SetTextFont(font); la.SetTextSize(px); la.SetTextAlign(align);
  la.DrawLatex(g.frameLeft(ix) + 0.06, g.frameTop(iy) - down, s);
}
void ptextR(GridPads &g, int ix, int iy, double down, const char *s, int px){
  TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(px); la.SetTextAlign(33);
  la.DrawLatex(1. - gPad->GetRightMargin() - 0.05, g.frameTop(iy) - down, s);
}
void ctext(double x, double y, const char *s, int px, int align = 11, double angle = 0.){
  TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(px); la.SetTextAlign(align); la.SetTextAngle(angle);
  la.DrawLatex(x, y, s);
}
void infoBlock(const TString &set, double yTop, double dy){
  ctext(0.988, yTop,        jetDef, pxInfo, 31);
  ctext(0.988, yTop - dy,   "PbPb jet-triggered samples:", pxInfo, 31);
  ctext(0.988, yTop - 2*dy, binningNote(set), pxInfo, 31);
}
TLegend* bandLegend(double x1, double y1, double x2, double y2, int ncol){
  TLegend *l = new TLegend(x1, y1, x2, y2);
  l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextFont(43); l->SetTextSize(pxLeg); l->SetNColumns(ncol);
  l->SetMargin(0.18);
  return l;
}
void header(TCanvas *cv, GridPads g, double scale){
  g.tm = 0.06;
  g.cmsLabel(cv, "Internal", "pp, PbPb (5.02 TeV)", scale);
}
TLine* vline(double x, double y1, double y2, const char *hex, int style, int width = 5){
  TLine *l = new TLine(x, y1, x, y2);
  l->SetLineColor(TColor::GetColor(hex)); l->SetLineStyle(style); l->SetLineWidth(width);
  l->Draw(); return l;
}
TLine* hline(double x1, double x2, double y, int col, int style, int width){
  TLine *l = new TLine(x1, y, x2, y); l->SetLineColor(col); l->SetLineStyle(style); l->SetLineWidth(width);
  l->Draw(); return l;
}
// plateau: shaded +-1 sigma band plus central line, only over its fit range
TBox* plateauBand(double x1, double x2, double P, double Pe, double yLo, double yHi){
  const int c = TColor::GetColor(okabeHex[1]);
  double b1 = std::max(P - std::max(Pe, 0.002), yLo), b2 = std::min(P + std::max(Pe, 0.002), yHi);
  TBox *b = new TBox(x1, b1, x2, b2); b->SetFillColorAlpha(c, 0.45); b->SetLineColor(c); b->SetLineWidth(4); b->Draw();
  hline(x1, x2, P, c, 1, 5);
  return b;
}
TH1D* dataPoints(TH1D *src, const char *name, double xLo, double xHi){
  TH1D *h = (TH1D*) src->Clone(name); h->SetDirectory(nullptr);
  for(int b = 1; b <= h->GetNbinsX(); b++)
    if(h->GetXaxis()->GetBinLowEdge(b) < xLo - 1e-6 || h->GetXaxis()->GetBinUpEdge(b) > xHi + 1e-6){ h->SetBinContent(b, kAbsent); h->SetBinError(b, 0.); }
  styleH(h, hexData, markFilledCircle, 2.6);   // marker sizes are pixels: 2000-px canvases need ~2.5
  h->SetLineWidth(4);
  h->Draw("E1 X0 same");
  return h;
}

// display binning of Jet80/Jet100: 5 GeV through the turn-on, wider in the plateau
const double eDisp80[] = {80,85,90,95,100,105,110,115,120,125,130,135,140,145,150,155,160,165,170,175,180,
                          190,200,220,240,260,280,300,350,400};
const int    nDisp80   = sizeof(eDisp80)/sizeof(double) - 1;

// ---- Figure 1: Jet80 / Jet100, event-count normalized
void drawJet80Plateau(const TString &set, SysResult R[NSys]){
  TCanvas *cv = new TCanvas(Form("cJ80_%s", set.Data()), "", 2000, 860);
  GridPads g = makeGridPads(cv, NSys, 1, 0.075, 0.012, 0.15, 0.24);
  const double xLo = 100., xHi = 400., yLo = 0.94, yHi = 1.16;
  TH1D *hLeg = nullptr; TLine *lC = nullptr, *lN = nullptr; TBox *bP = nullptr;
  for(int col = 0; col < NSys; col++){
    SysResult &r = R[dispIdx[col]];
    const int s = dispIdx[col];
    TH1F *fr = frameAt(g, col, 0, xLo, yLo, xHi, yHi);
    fr->GetXaxis()->SetNdivisions(503);
    hline(xLo, xHi, 1., kGray+1, 3, 3);
    bP = plateauBand(200., 400., r.P80*r.k80, r.P80e*r.k80, yLo, yHi);
    lN = vline(turnOnJ100Lo[s], yLo, yHi, "#8C8C8C", 7);
    lC = vline(r.sw2, yLo, yHi, okabeHex[6], 1);
    TH1D *rd = ratio80(r.j80, r.j100, Form("r80d_%s_%d", set.Data(), col));   // same ratio, display bins
    TH1D *rdd = rebinTo(r.j80, nDisp80, eDisp80, Form("a80_%s_%d", set.Data(), col));
    TH1D *rdn = rebinTo(r.j100, nDisp80, eDisp80, Form("a100_%s_%d", set.Data(), col));
    TH1D *disp = (TH1D*) rdd->Clone(Form("d80_%s_%d", set.Data(), col));
    for(int b = 1; b <= disp->GetNbinsX(); b++){
      double n = rdd->GetBinContent(b), d = rdn->GetBinContent(b);
      if(d <= 0.){ disp->SetBinContent(b, kAbsent); disp->SetBinError(b, 0.); continue; }
      double v = n/d, e = (n <= d) ? sqrt(v*(1.-v)/d) : v*sqrt(1./std::max(n,1.) + 1./d);
      disp->SetBinContent(b, v*r.k80); disp->SetBinError(b, e*r.k80);
    }
    delete rd;
    hLeg = dataPoints(disp, Form("dJ80_%s_%d", set.Data(), col), xLo, xHi);
    gPad->RedrawAxis();
    ptextR(g, col, 0, 0.05, sysTitle[s], pxPanel);
  }
  cv->cd();
  TLegend *lg = bandLegend(0.075, 0.775, 0.68, 0.905, 2);
  lg->AddEntry(hLeg, "Data, Jet80 scaled by #it{N}_{evt}^{Jet100} / #it{N}_{evt}^{Jet80 & Jet100}", "pe");
  lg->AddEntry(lC, "Jet100 fully efficient (this study)", "l");
  lg->AddEntry(bP, "Plateau fit, 200-400 GeV", "lf");
  lg->AddEntry(lN, "Nominal Jet80 #rightarrow Jet100 switch", "l");
  lg->Draw();
  infoBlock(set, 0.885, 0.045);
  ctext(0.075 + (1. - 0.075 - 0.012)/2., 0.02, "Jet #it{p}_{T} (GeV)", pxTitle, 21);
  ctext(0.022, 0.15 + (1. - 0.15 - 0.24)/2., "Jet80 / Jet100 jet yield", pxTitle, 21, 90.);
  header(cv, g, 1.35);
  savePdfTight(cv, outDir + "jet80OverJet100_" + set + gSfx + ".pdf");
}

// ---- Figure 2: MinBias / Jet100 and MinBias / Jet80, event-count normalized
void drawMinBiasPlateau(const TString &set, SysResult R[NSys]){
  TCanvas *cv = new TCanvas(Form("cMB_%s", set.Data()), "", 2000, 1300);
  GridPads g = makeGridPads(cv, NSys, 2, 0.085, 0.012, 0.10, 0.165);
  const double xLo = 80., xHi = 300., yLo = 0.4, yHi = 1.7;
  TH1D *hLeg = nullptr; TLine *lC = nullptr; TBox *bP = nullptr, *bW = nullptr;
  for(int row = 0; row < 2; row++){
    for(int col = 0; col < NSys; col++){
      SysResult &r = R[dispIdx[col]];
      const int s = dispIdx[col];
      TH1F *fr = frameAt(g, col, row, xLo, yLo, xHi, yHi);
      fr->GetXaxis()->SetNdivisions(503);
      if(row == 1 && s != 0){   // nominal shape-matching window (MinBias vs Jet80)
        bW = new TBox(turnOnJ80Lo[s], yLo, turnOnJ80Lo[s] + 40., yHi);
        bW->SetFillColorAlpha(TColor::GetColor("#8C8C8C"), 0.28); bW->SetLineWidth(0); bW->Draw();
      }
      hline(xLo, xHi, 1., kGray+1, 3, 3);
      const double refLo = std::max(r.sw2, 160.);
      if(row == 0) bP = plateauBand(refLo, 300., r.PMB, r.PMBe, yLo, yHi);
      else         plateauBand(refLo, 300., r.PMB80, r.PMB80e, yLo, yHi);
      if(row == 1) lC = vline(r.sw1, yLo, yHi, okabeHex[6], 1);
      hLeg = dataPoints(row == 0 ? r.rMB : r.rMB80, Form("dMB_%s_%d_%d", set.Data(), row, col), xLo, xHi);
      gPad->RedrawAxis();
      if(row == 0) ptextR(g, col, row, 0.05, sysTitle[s], pxPanel);
    }
  }
  cv->cd();
  TLegend *lg = bandLegend(0.085, 0.85, 0.64, 0.935, 2);
  lg->AddEntry(hLeg, "Data", "pe");
  lg->AddEntry(lC, "Jet80 fully efficient (this study)", "l");
  lg->AddEntry(bP, "Plateau fit", "lf");
  lg->AddEntry(bW, "Nominal MinBias-to-Jet80 matching window", "f");
  lg->Draw();
  ctext(0.988, 0.918, "MinBias (Jet80) scaled by #it{N}_{evt}^{Jet100} / #it{N}_{evt}^{MinBias (Jet80) & Jet100}", pxInfo, 31);
  ctext(0.988, 0.884, jetDef, pxInfo, 31);
  ctext(0.988, 0.850, Form("PbPb jet triggers: %s", binningNote(set)), pxInfo, 31);
  ctext(0.085 + (1. - 0.085 - 0.012)/2., 0.015, "Jet #it{p}_{T} (GeV)", pxTitle, 21);
  const double ih = (1. - 0.10 - 0.165)/2.;
  ctext(0.025, 1. - 0.165 - 0.5*ih, "MinBias / Jet100 jet yield", pxTitle, 21, 90.);
  ctext(0.025, 0.10 + 0.5*ih,       "MinBias / Jet80 jet yield",  pxTitle, 21, 90.);
  header(cv, g, 1.05);
  savePdfTight(cv, outDir + "minBiasOverTriggered_" + set + gSfx + ".pdf");
}

// ---- Figure 3: event-count stitch / nominal stitch, with the samples used
void drawStitched(const TString &set, SysResult R[NSys]){
  TCanvas *cv = new TCanvas(Form("cSt_%s", set.Data()), "", 2000, 860);
  GridPads g = makeGridPads(cv, NSys, 1, 0.075, 0.012, 0.15, 0.24);
  const double xLo = 60., xHi = 300., yLo = 0.85, yHi = 1.25;
  const char *hexSeg[3] = {okabeHex[2], okabeHex[7], okabeHex[3]};   // MinBias, Jet80, Jet100
  TBox *bs[3] = {nullptr, nullptr, nullptr}; TLine *lN = nullptr; TH1D *hLeg = nullptr;
  for(int col = 0; col < NSys; col++){
    SysResult &r = R[dispIdx[col]];
    const int s = dispIdx[col];
    TH1F *fr = frameAt(g, col, 0, xLo, yLo, xHi, yHi);
    fr->GetXaxis()->SetNdivisions(503);
    double edges[4] = {xLo, r.sw1, r.sw2, xHi};
    for(int k = 0; k < 3; k++){
      if(edges[k+1] <= edges[k]) continue;
      bs[k] = new TBox(edges[k], yLo, edges[k+1], yHi);
      bs[k]->SetFillColorAlpha(TColor::GetColor(hexSeg[k]), 0.25); bs[k]->SetLineWidth(0); bs[k]->Draw();
    }
    hline(xLo, xHi, 1., kGray+1, 3, 3);
    lN = vline(turnOnJ80Lo[s],  yLo, yHi, "#8C8C8C", 7);
    vline(turnOnJ100Lo[s], yLo, yHi, "#8C8C8C", 7);
    TH1D *rr = makeRatio(r.cnt, r.nom, Form("rSt_%s_%d", set.Data(), col), RatioErr::kNumerator);
    for(int b = 1; b <= rr->GetNbinsX(); b++){
      rr->SetBinError(b, 0.);
      if(rr->GetBinCenter(b) < xLo || rr->GetBinCenter(b) > xHi) rr->SetBinContent(b, kAbsent);
    }
    styleLine(rr, hexData, 5);
    rr->Draw("hist same");
    hLeg = rr;
    gPad->RedrawAxis();
    ptextR(g, col, 0, 0.05, sysTitle[s], pxPanel);
  }
  cv->cd();
  TLegend *l1 = bandLegend(0.075, 0.775, 0.43, 0.905, 1);
  l1->AddEntry(hLeg, "Event-count stitch / nominal stitch", "l");
  l1->AddEntry(lN, "Nominal switch points", "l");
  l1->Draw();
  TLegend *l2 = bandLegend(0.42, 0.775, 0.70, 0.905, 3);
  l2->SetHeader("Event-count stitch uses:");
  l2->AddEntry(bs[0], "MinBias", "f");
  l2->AddEntry(bs[1], "Jet80", "f");
  l2->AddEntry(bs[2], "Jet100", "f");
  l2->Draw();
  infoBlock(set, 0.885, 0.045);
  ctext(0.075 + (1. - 0.075 - 0.012)/2., 0.02, "Jet #it{p}_{T} (GeV)", pxTitle, 21);
  ctext(0.022, 0.15 + (1. - 0.15 - 0.24)/2., "Ratio of stitched spectra", pxTitle, 21, 90.);
  header(cv, g, 1.35);
  savePdfTight(cv, outDir + "stitchedEventCountOverNominal_" + set + gSfx + ".pdf");
}

// ---- Figure 5: are the stitched spectra smooth? Each stitch divided by its OWN
// smooth fit (top), event-count / nominal (bottom). A few-percent step at a switch
// point is invisible on a log axis; over a smooth fit it is a jump.
//   fit: ln(dN/dpT) = 5th-order polynomial in u = ln(pT / 150 GeV), 60-400 GeV,
//   on the native 5 GeV bins (a linear fit in log space, so it always converges).
// chi2/ndf (statistical errors only) is printed per panel as a smoothness measure.
// Display bins: 10 GeV to 200, wider above, with every switch point of both
// stitches added as an edge so no bin mixes two trigger samples.
TF1* smoothFit(TH1D *h, const char *name, double &chi2ndf){
  TGraphErrors gr;
  int n = 0;
  for(int b = 1; b <= h->GetNbinsX(); b++){
    double x = h->GetBinCenter(b), y = h->GetBinContent(b), e = h->GetBinError(b);
    if(x < 60. || x > 400. || y <= 0. || e <= 0.) continue;
    gr.SetPoint(n, log(x/150.), log(y)); gr.SetPointError(n, 0., e/y); n++;
  }
  TF1 *pl = new TF1(Form("%s_log", name), "pol5", -2., 2.);
  gr.Fit(pl, "QN0");
  chi2ndf = pl->GetNDF() > 0 ? pl->GetChisquare()/pl->GetNDF() : 0.;
  TF1 *f = new TF1(name, [pl](double *x, double *){ return exp(pl->Eval(log(x[0]/150.))); }, 60., 400., 0);
  return f;
}
TH1D* overFit(TH1D *h, TF1 *f, const char *name){
  TH1D *r = (TH1D*) h->Clone(name); r->SetDirectory(nullptr);
  for(int b = 1; b <= r->GetNbinsX(); b++){
    double lo = r->GetXaxis()->GetBinLowEdge(b), hi = r->GetXaxis()->GetBinUpEdge(b);
    double v = (lo < 60. - 1e-6 || hi > 400. + 1e-6) ? 0. : f->Integral(lo, hi) / (hi - lo);
    if(v <= 0.){ r->SetBinContent(b, kAbsent); r->SetBinError(b, 0.); continue; }
    r->SetBinContent(b, h->GetBinContent(b)/v); r->SetBinError(b, h->GetBinError(b)/v);
  }
  return r;
}
std::vector<double> displayEdges(const std::vector<double> &sw){
  std::vector<double> e = {60,70,80,90,100,110,120,130,140,150,160,170,180,190,200,220,240,260,280,300,340,400};
  for(double x : sw) if(x > 60. && x < 400.) e.push_back(x);
  std::sort(e.begin(), e.end());
  std::vector<double> out;
  for(double x : e) if(out.empty() || x - out.back() > 4.9) out.push_back(x);
  return out;
}

void drawStitchedSpectra(const TString &set, SysResult R[NSys]){
  TCanvas *cv = new TCanvas(Form("cSm_%s", set.Data()), "", 2000, 1250);
  GridPads g = makeGridPads(cv, NSys, 2, 0.085, 0.012, 0.10, 0.17);
  const double xLo = 60., xHi = 400.;
  TH1D *lNew = nullptr, *lOld = nullptr; TLine *lsN = nullptr, *lsO = nullptr;
  for(int col = 0; col < NSys; col++){
    SysResult &r = R[dispIdx[col]];
    const int s = dispIdx[col];
    // fits on the native 5 GeV bins, per GeV
    TH1D *nc = (TH1D*) r.cnt->Clone(Form("smNC_%s_%d", set.Data(), col)); nc->SetDirectory(nullptr); nc->Scale(1., "width");
    TH1D *nn = (TH1D*) r.nom->Clone(Form("smNN_%s_%d", set.Data(), col)); nn->SetDirectory(nullptr); nn->Scale(1., "width");
    double chiC, chiN;
    TF1 *fC = smoothFit(nc, Form("fSmC_%s_%d", set.Data(), col), chiC);
    TF1 *fN = smoothFit(nn, Form("fSmN_%s_%d", set.Data(), col), chiN);
    printf("  smoothness %-8s %-12s chi2/ndf  event-count %6.1f   nominal %6.1f\n", set.Data(), sysTitle[s], chiC, chiN);
    // display bins
    std::vector<double> ed = displayEdges({r.sw1, r.sw2, turnOnJ80Lo[s], turnOnJ100Lo[s]});
    TH1D *hc = (TH1D*) r.cnt->Rebin(ed.size()-1, Form("smC_%s_%d", set.Data(), col), ed.data()); hc->SetDirectory(nullptr);
    TH1D *hn = (TH1D*) r.nom->Rebin(ed.size()-1, Form("smN_%s_%d", set.Data(), col), ed.data()); hn->SetDirectory(nullptr);
    TH1D *rr = makeRatio(hc, hn, Form("smRR_%s_%d", set.Data(), col), RatioErr::kNumerator);   // counts: before the width scaling
    hc->Scale(1., "width"); hn->Scale(1., "width");
    TH1D *rc = overFit(hc, fC, Form("smRC_%s_%d", set.Data(), col));
    TH1D *rn = overFit(hn, fN, Form("smRN_%s_%d", set.Data(), col));

    // top: each stitch / its own smooth fit
    const double yLo = 0.84, yHi = 1.20;
    TH1F *fr = frameAt(g, col, 0, xLo, yLo, xHi, yHi);
    fr->GetXaxis()->SetNdivisions(504);
    hline(xLo, xHi, 1., kGray+1, 3, 3);
    vline(turnOnJ80Lo[s],  yLo, yHi, "#8C8C8C", 7, 3);
    lsO = vline(turnOnJ100Lo[s], yLo, yHi, "#8C8C8C", 7, 3);
    vline(r.sw1, yLo, yHi, okabeHex[6], 1, 3);
    lsN = vline(r.sw2, yLo, yHi, okabeHex[6], 1, 3);
    TH1D *dn = dataPoints(rn, Form("smDN_%s_%d", set.Data(), col), xLo, xHi);
    styleH(dn, hexData, markOpenSquare, 3.0); dn->SetLineWidth(4);
    TH1D *dc = dataPoints(rc, Form("smDC_%s_%d", set.Data(), col), xLo, xHi);
    styleH(dc, okabeHex[5], markFilledCircle, 2.6); dc->SetLineWidth(4);
    lNew = dc; lOld = dn;
    gPad->RedrawAxis();
    ptextR(g, col, 0, 0.05, sysTitle[s], pxPanel);
    TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(pxInfo - 4); la.SetTextAlign(31);
    const double xr = 1. - gPad->GetRightMargin() - 0.05;
    la.DrawLatex(xr, gPad->GetBottomMargin() + 0.12, "#chi^{2}/ndf of smooth fit");
    la.DrawLatex(xr, gPad->GetBottomMargin() + 0.04, Form("count %.1f, nominal %.1f", chiC, chiN));

    // bottom: event-count / nominal
    const double rLo = 0.86, rHi = 1.20;
    TH1F *fb = frameAt(g, col, 1, xLo, rLo, xHi, rHi);
    fb->GetXaxis()->SetNdivisions(504);
    hline(xLo, xHi, 1., kGray+1, 3, 3);
    vline(turnOnJ80Lo[s],  rLo, rHi, "#8C8C8C", 7, 3);
    vline(turnOnJ100Lo[s], rLo, rHi, "#8C8C8C", 7, 3);
    vline(r.sw1, rLo, rHi, okabeHex[6], 1, 3);
    vline(r.sw2, rLo, rHi, okabeHex[6], 1, 3);
    // piecewise constant (same jets in both, one scale factor per segment): a step line
    for(int b = 1; b <= rr->GetNbinsX(); b++){
      rr->SetBinError(b, 0.);
      if(rr->GetBinCenter(b) < xLo || rr->GetBinCenter(b) > xHi) rr->SetBinContent(b, kAbsent);
    }
    styleLine(rr, okabeHex[5], 5);
    rr->Draw("hist same");
    gPad->RedrawAxis();
  }
  cv->cd();
  TLegend *lg = bandLegend(0.085, 0.855, 0.58, 0.945, 2);
  lg->AddEntry(lNew, "Event-count stitch", "pe");
  lg->AddEntry(lsN, "Event-count switch points", "l");
  lg->AddEntry(lOld, "Nominal (shape-matched) stitch", "pe");
  lg->AddEntry(lsO, "Nominal switch points", "l");
  lg->Draw();
  ctext(0.988, 0.920, jetDef, pxInfo, 31);
  ctext(0.988, 0.886, Form("PbPb jet triggers: %s", binningNote(set)), pxInfo, 31);
  ctext(0.988, 0.852, "smooth fit (each stitch): ln(d#it{N}/d#it{p}_{T}) = pol5(ln #it{p}_{T})", pxInfo, 31);
  ctext(0.085 + (1. - 0.085 - 0.012)/2., 0.015, "Jet #it{p}_{T} (GeV)", pxTitle, 21);
  const double ih = (1. - 0.10 - 0.17)/2.;
  ctext(0.025, 1. - 0.17 - 0.5*ih, "Spectrum / smooth fit", pxTitle, 21, 90.);
  ctext(0.025, 0.10 + 0.5*ih,      "Event-count / nominal", pxTitle, 21, 90.);
  header(cv, g, 1.05);
  savePdfTight(cv, outDir + "stitchedSpectra_" + set + gSfx + ".pdf");
}

// ---- Figure 4: shape-matched / event-count factors, and the centrality-binning effect
void drawSummary(SysResult A[NSys], SysResult B[NSys]){
  TCanvas *cv = new TCanvas("cSum", "", 1100, 1250);
  GridPads g = makeGridPads(cv, 1, 2, 0.15, 0.03, 0.08, 0.075);
  auto frame = [&](int iy, double lo, double hi){
    g.at(0, iy)->cd();
    TH1F *fr = new TH1F(Form("frSum_%d", iy), "", NSys, -0.5, NSys - 0.5);
    fr->SetMinimum(lo); fr->SetMaximum(hi); fr->SetStats(0);
    for(int col = 0; col < NSys; col++) fr->GetXaxis()->SetBinLabel(col+1, dispIdx[col] == 0 ? "pp" : coarseLabel[dispIdx[col]-1]);
    fr->Draw("axis");
    g.styleFrame(fr, 0, iy);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}) ax->SetLabelFont(43);
    fr->GetYaxis()->SetLabelSize(pxLabel);
    fr->GetXaxis()->SetLabelSize(iy == 1 ? pxTitle : 0);
    fr->GetXaxis()->SetLabelOffset(0.012);
    fr->GetXaxis()->SetTickLength(0.);
    hline(-0.5, NSys - 0.5, 1., kGray+1, 3, 3);
    return fr;
  };
  auto mk = [&](SysResult *S, bool mb, const char *hex, int mark, double size, const char *name){
    TH1D *h = new TH1D(name, "", NSys, -0.5, NSys - 0.5); h->SetDirectory(nullptr);
    for(int col = 0; col < NSys; col++){
      SysResult &r = S[dispIdx[col]];
      double a = mb ? r.kMBsh : r.k80sh, ae = mb ? r.kMBshe : r.k80she;
      double b = mb ? r.kMB   : r.k80,   be = mb ? r.kMBe   : r.k80e;
      double v = a/b;
      h->SetBinContent(col+1, v); h->SetBinError(col+1, v*sqrt(pow(ae/a,2) + pow(be/b,2)));
    }
    styleH(h, hex, mark, size); h->SetLineWidth(4);
    h->Draw("E1 X0 same");
    return h;
  };
  frame(0, 0.705, 1.12);
  TH1D *hA  = mk(A, true,  hexData,     markFilledCircle, 2.2, "sumMB_A");
  TH1D *hB  = mk(B, true,  okabeHex[6], markOpenCircle,   3.4, "sumMB_B");
  TH1D *h8A = mk(A, false, okabeHex[5], markFilledSquare, 2.0, "sum80_A");
  TH1D *h8B = mk(B, false, okabeHex[3], markOpenSquare,   3.2, "sum80_B");
  gPad->RedrawAxis();
  ptext(g, 0, 0, 0.04, "Scale factor to Jet100-sample units:", pxLeg);
  ptext(g, 0, 0, 0.10, "spectrum matching / trigger-event counting", pxLeg);
  TLegend *la = bandLegend(0.22, 0.03, 0.55, 0.24, 1);
  la->SetHeader("previous binning"); la->AddEntry(hA, "MinBias", "pe"); la->AddEntry(h8A, "Jet80", "pe");
  la->Draw();
  TLegend *lb = bandLegend(0.60, 0.03, 0.93, 0.24, 1);
  lb->SetHeader("current binning"); lb->AddEntry(hB, "MinBias", "pe"); lb->AddEntry(h8B, "Jet80", "pe");
  lb->Draw();

  frame(1, 0.94, 1.07);
  TH1D *hc = new TH1D("sumConv", "", NSys, -0.5, NSys - 0.5); hc->SetDirectory(nullptr);
  for(int col = 0; col < NSys; col++){
    SysResult &a = A[dispIdx[col]], &b = B[dispIdx[col]];
    if(dispIdx[col] == 0){ hc->SetBinContent(col+1, kAbsent); continue; }
    double v = a.nJ100 / b.nJ100;
    hc->SetBinContent(col+1, v);
    hc->SetBinError(col+1, v*sqrt(1./a.nJ100 + 1./b.nJ100));
  }
  styleH(hc, hexData, markFilledDiamond, 3.0); hc->SetLineWidth(4);
  hc->Draw("E1 X0 same");
  gPad->RedrawAxis();
  ptext(g, 0, 1, 0.04, "Jet100-triggered PbPb events per class:", pxLeg);
  ptext(g, 0, 1, 0.10, "previous / current centrality binning", pxLeg);

  cv->cd();
  const double ih = (1. - g.bm - g.tm)/2.;
  ctext(0.04, 1. - g.tm - 0.5*ih, "#it{k}^{shape} / #it{k}^{count}", pxTitle + 4, 21, 90.);
  ctext(0.04, g.bm + 0.5*ih, "Event-count ratio", pxTitle + 4, 21, 90.);
  ctext(0.97, 1. - g.tm + 0.012, "PF jets, pp, PbPb (5.02 TeV)", pxInfo + 2, 31);
  GridPads gh = g; gh.tm = g.tm;
  TLatex t; t.SetNDC(); t.SetTextFont(62); t.SetTextSize(0.034); t.DrawLatex(g.lm, 1. - g.tm + 0.012, "CMS Internal");
  savePdfTight(cv, outDir + "normalizationFactors_summary" + gSfx + ".pdf");
}

void printTable(const TString &set, SysResult R[NSys], const char *setLabel, std::ofstream &txt){
  TString s;
  s += Form("\n=== %s ===\n", setLabel);
  s += Form("%-7s %9s %7s %9s | %16s %16s %15s | %14s %14s %15s\n", "system", "N_MB", "N_MB&100", "N_J100",
            "kMB count", "kMB shape", "shape/count", "k80 count", "k80 shape", "shape/count");
  for(int col = 0; col < NSys; col++){
    SysResult &r = R[dispIdx[col]];
    double q1 = r.kMBsh/r.kMB, q1e = q1*sqrt(pow(r.kMBshe/r.kMBsh,2) + pow(r.kMBe/r.kMB,2));
    double q2 = r.k80sh/r.k80, q2e = q2*sqrt(pow(r.k80she/r.k80sh,2) + pow(r.k80e/r.k80,2));
    s += Form("%-7s %9.0f %7.0f %9.0f | %8.4g +- %5.2g %8.4g +- %5.2g %6.3f +- %5.3f | %6.4f +- %5.1e %6.4f +- %5.4f %6.4f +- %5.4f\n",
              sysLabel[dispIdx[col]], r.nMB, r.nMBJ100, r.nJ100, r.kMB, r.kMBe, r.kMBsh, r.kMBshe, q1, q1e,
              r.k80, r.k80e, r.k80sh, r.k80she, q2, q2e);
  }
  s += Form("%-7s | %22s %6s %6s | %16s %16s %6s | %16s | %s\n", "system", "J80/J100 plateau", "1/k80", "sw2",
            "kMB MB/J100", "kMB MB/k80 J80", "sw1", "same, nom. window", "count/nominal: MB seg, J80 seg, J100 seg");
  for(int col = 0; col < NSys; col++){
    SysResult &r = R[dispIdx[col]];
    auto seg = [&](double lo, double hi){
      double en, ed;
      double a = integ(r.cnt, lo, hi, en), b = integ(r.nom, lo, hi, ed);
      return b != 0. ? a/b : 0.;
    };
    TString win = dispIdx[col] == 0 ? TString("  n/a (pp MB -> Jet60)  ")
      : TString(Form("%.3f +- %.3f [%3.0f,%3.0f]", r.rWin, r.rWinE, turnOnJ80Lo[dispIdx[col]], turnOnJ80Lo[dispIdx[col]] + 40.));
    s += Form("%-7s | %.4f +- %.4f   %.4f %6.0f | %.3f +- %.3f    %.3f +- %.3f    %6.0f | %s | %.3f (60-%.0f) %.3f (%.0f-%.0f) %.3f (>%.0f)\n",
              sysLabel[dispIdx[col]], r.P80, r.P80e, 1./r.k80, r.sw2, r.PMB, r.PMBe, r.PMB80, r.PMB80e, r.sw1,
              win.Data(),
              seg(60., r.sw1), r.sw1, seg(r.sw1, r.sw2), r.sw1, r.sw2, seg(r.sw2, 500.), r.sw2);
  }
  printf("%s", s.Data());
  txt << s.Data();
}

} // namespace sbec

// (1.6, false): the original study. (1.5, true): |eta| < 1.5 and later switches,
// outputs suffixed _eta1p5_lateSwitch.
void studyStitchByEventCount_PF(double etaMax = 1.6, bool lateSwitch = false){
  using namespace sbec;
  gEtaMax = etaMax; gLateSwitch = lateSwitch;
  gSfx = "";
  if(etaRestricted()) gSfx += Form("_eta%.0fp%.0f", floor(etaMax), 10.*(etaMax - floor(etaMax)));
  if(lateSwitch)      gSfx += "_lateSwitch";
  printf("|eta| < %.1f, late switches %s, output suffix '%s'\n", gEtaMax, gLateSwitch ? "on" : "off", gSfx.Data());
  initPlotStyle();
  gSystem->mkdir(outDir, true);

  static SysResult A[NSys], B[NSys];
  runSet("nominal", A);
  runSet("UF", B);

  const char *labA = "nominal files (PbPb Jet80/Jet100 2026-05-05, old hiBin convention)";
  const char *labB = "2026-10-06 caloJetMatched ultraFine Jet80/Jet100 (new convention)";
  for(const char *set : {"nominal", "UF"}){
    SysResult *R = TString(set) == "UF" ? B : A;
    drawJet80Plateau(set, R);
    drawMinBiasPlateau(set, R);
    drawStitched(set, R);
    drawStitchedSpectra(set, R);
  }
  drawSummary(A, B);

  std::ofstream txt((outDir + "stitchByEventCount_table" + gSfx + ".txt").Data());
  txt << "studyStitchByEventCount_PF.C, " << "k_MB in Jet100 units per raw MinBias event count;"
      << " shape = nominal stitchSamples (MBcaloMatched, turn-on edges)\n";
  printTable("nominal", A, labA, txt);
  printTable("UF", B, labB, txt);
  txt.close();
}
