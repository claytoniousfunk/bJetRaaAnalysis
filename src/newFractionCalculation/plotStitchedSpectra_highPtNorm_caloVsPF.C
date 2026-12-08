// Stitched jet spectra, PbPb per centrality class and pp, each normalized to
// unit integral over a high-pT window, calo (left) vs PF (right). No Z.
//
// Normalizing at high pT removes every per-class normalization (N_Z, N_evt,
// T_AA, trigger scale) and leaves only the SHAPE. The lower panels divide each
// class by 50-80% (middle) and by pp (bottom).
//
// ---------------------------------------------------------- STITCHING ----
// All four spectra (calo PbPb, calo pp, PF PbPb, PF pp) are built HERE from the
// raw scan histograms by one function, so they are stitched identically:
//
//   MinBias  50-150 GeV   scaled to Jet80  by the raw-count ratio in [150,200]
//   Jet80   150-200 GeV   scaled to Jet100 by the raw-count ratio in [200,280]
//   Jet100  200-500 GeV   sets the scale
//
// No Jet60. The switch points are fixed rather than measured per class because
// the PF scans carry no turn-on histograms (h_leadJetPt_jet80_*); they sit
// above every measured calo turn-on (Jet80 100-120, Jet100 140-170 GeV), and
// the run prints each trigger ratio by window so the plateau can be checked.
//
// Raw counts, not per-event rates, on every sample: the MinBias -> Jet80 ratio
// is then a luminosity ratio, the same in every centrality class whatever its
// width, so ONE factor (the inverse-variance average over classes) serves all
// of them. The per-class values are printed as a check. (A per-event MinBias
// rate would make the factor scale with class width, which is why
// jetsPerZ_caloJets_10pctBins.C refuses coarse classes with MinBias.)
//
// Inputs, no unfolding, no fake-jet subtraction:
//   calo : manual AK4Calo JEC; PbPb ultra-fine scans summed into classes with
//          coarseCent.h; pp the manual-JEC HighEGJet / MinBias scans
//   PF   : forest JEC (= AK4PF); PbPb 4-class scans, pp HighEGJet / MinBias --
//          the same files calculateJetsPerZ_caloJets.C(false) reads
//
// An older note (plotJetsPerZ_caloVsPF_manualJEC_coarse.C) says the PF pp
// MinBias piece below 150 GeV undershoots by ~1.9. Checked 2026-10-05 and it
// does not: pp Jet80/MinBias in the PF inputs is flat from 100 GeV up
// (22.9k, 24.2k, 22.7k, 24.4k, 24.7k, 23.9k +- 5-9% over 100-200 GeV). The note
// most likely described the bin-offset bug fixed in f9d56d7b.
//
// Usage, from src/newFractionCalculation/:
//   root -l -b -q plotStitchedSpectra_highPtNorm_caloVsPF.C          // stitched
//   root -l -b -q 'plotStitchedSpectra_highPtNorm_caloVsPF.C(1)'     // MinBias only
//   root -l -b -q 'plotStitchedSpectra_highPtNorm_caloVsPF.C(2)'     // MC
//   root -l -b -q 'plotStitchedSpectra_highPtNorm_caloVsPF.C(3)'     // MC, matched jets only
//   root -l -b -q 'plotStitchedSpectra_highPtNorm_caloVsPF.C(4)'     // MinBias only, 2026-10-05 PF PbPb MinBias

#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/ratioPanel.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/functions/triggerStitch.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include <cstdio>
#include <vector>

namespace {

const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *sib  = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis";  // read-only

struct Inputs { const char *name; TString mb, j80, j100; bool ultraFine; };

const Inputs caloPbPb = {"calo PbPb",
  Form("%s/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_caloJets_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-29_ultraFineCentBins.root", repo),
  Form("%s/rootFiles/scanningOuput/PbPb/PbPb_HardProbes_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-19_ultraFineCentBins.root", repo),
  Form("%s/rootFiles/scanningOuput/PbPb/PbPb_HardProbes_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-20_ultraFineCentBins.root", repo),
  true};
const Inputs caloPP = {"calo pp",
  Form("%s/rootFiles/scanningOuput/pp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-29.root", repo),
  Form("%s/rootFiles/scanningOuput/pp/pp_HighEGJet_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root", repo),
  Form("%s/rootFiles/scanningOuput/pp/pp_HighEGJet_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root", repo),
  false};
const Inputs pfPbPb = {"PF PbPb",
  Form("%s/rootFiles/scanningOutput/PbPb/latest/PbPb_MinBias_mu12_pTmu-15to999_tight_WDecayFilter_2026-4-8.root", sib),
  Form("%s/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-5-5.root", sib),
  Form("%s/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-5-5.root", sib),
  false};
// PF PbPb MinBias rescan of 2026-10-05: manual JEC (AK4PF, as the forest),
// jetTrkMaxFilter ON -- the 2026-04-08 file above has no jetTrkMaxFilter, unlike
// every other sample here -- and ultra-fine centrality. MinBias-only use
// (mode 4); its Jet80/Jet100 entries are never read.
const Inputs pfPbPb_MB1005 = {"PF PbPb",
  Form("%s/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-5_ultraFineCentBins.root", repo),
  "", "", true};
const Inputs pfPP = {"PF pp",
  Form("%s/rootFiles/scanningOuput/pp/pp_MinBias_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-6.root", repo),
  Form("%s/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root", repo),
  Form("%s/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root", repo),
  false};

const char *outStitched = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/"
                          "JetsPerZ/StitchedSpectra_highPtNorm_caloVsPF.pdf";
const char *outMBOnly   = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/"
                          "JetsPerZ/MinBiasSpectra_highPtNorm_caloVsPF.pdf";

const char *outMBOnly1005 = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/"
                            "JetsPerZ/MinBiasSpectra_highPtNorm_caloVsPF_PFPbPbMB-2026-10-5.pdf";
const char *outMC       = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/"
                          "JetsPerZ/MCRecoSpectra_highPtNorm_caloVsPF.pdf";
const char *outMCMatched = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/"
                           "JetsPerZ/MCMatchedRecoSpectra_highPtNorm_caloVsPF.pdf";
// MC matched-only mode: reco jets with a gen jet within recoGenMatchDr
// (h_recoJetPt_matchedDr_C<k>) in PYTHIA+HYDJET, and the matched projection
// alone in PYTHIA. Removes HYDJET-only (fake) jets by construction.
static bool g_mcMatched = false;

// MinBias-only mode: no triggers, no stitch, no scale factors at all. MinBias
// runs out of jets above ~200 GeV (pp calo holds ~290 in 150-200), so the
// normalization window moves down to [150,200] and the axis stops at 300.
static bool g_mbOnly = false;

// MC mode: the same figure from PYTHIA+HYDJET (PbPb) and PYTHIA (pp) DiJet
// pThat > 15, reco jets, no trigger. The four response scans of 2026-09-21
// are used because they are one matched set: same date, same config, manual
// JEC on both calo and PF, 4-class centrality (hiBin 0-20-60-100-160 =
// 0-10/10-30/30-50/50-80%, hiBinShift-10 in PYTHIA+HYDJET).
//   PbPb : h_recoJetPt_all_C<k> -- every accepted reco jet, matched or not, so
//          HYDJET-only (fake) jets are included exactly as in data
//   pp   : the PYTHIA response scan has no h_recoJetPt_all, so the reco
//          spectrum is h_matchedRecoJetPt_genJetPt_allJets projected on reco
//          pT plus h_unmatchedRecoJetPt_allJets. The matched part comes from a
//          gen-jet loop (gen |eta| < 1.6, one reco jet per gen jet), so it
//          can differ from a reco-jet loop at the percent level near the eta
//          edge; unmatched jets are 1-4% of the total at 50-80 GeV.
//
// WEIGHTS. These are pThat-weighted samples, and in PYTHIA+HYDJET a handful of
// low-pThat, very high-weight events put reco jets (mostly unmatched) between
// ~100 and ~250 GeV in every class: effective entries (sum w)^2/sum w^2 drop
// to 7-60 per 5 GeV bin there, against >1e4 below 80 and above 250 GeV. Such
// bins measure a few events, not a spectrum, so after rebinning any bin with
// fewer than mcMinNeff effective entries is dropped (drawn as absent), and the
// normalization window is [250,500], which is clean in every class.
const double mcMinNeff = 100.;
const char *mcDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput";
const char *mcPH_PF   = "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-21.root";
const char *mcPH_calo = "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-21.root";
const char *mcPY_PF   = "PYTHIA/PYTHIA_DiJet_response_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-21.root";
const char *mcPY_calo = "PYTHIA/PYTHIA_DiJet_response_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-21.root";

// stitch
const double mbFrom = 50., sw80 = 150., sw100 = 200., ptCeiling = 500.;
const double winMB_lo = 150., winMB_hi = 200.;   // MinBias -> Jet80
const double win80_lo = 200., win80_hi = 280.;   // Jet80   -> Jet100

static double normLo = 200., normHi = 500.;   // normalization window
const double xLo = 50.;
static double xHi = 500.;
const int    NEdge = 23;
const double edges[NEdge] = {50,55,60,65,70,75,80,85,90,95,100,110,120,130,140,
                             150,160,180,200,240,280,350,500};

const int   NCls = 4;
const char *clsLabel[NCls] = {"0-10%","10-30%","30-50%","50-80%"};
const char *clsHex[NCls]   = {okabeHex[0], okabeHex[6], okabeHex[5], okabeHex[3]};
const int   clsMark[NCls]  = {markFilledCircle, markOpenSquare, markFilledDiamond, markOpenCircle};

// h_inclRecoJetPt for class ci (0-3) or, with ci < 0, the pp histogram
TH1D *getSpec(TFile *f, const Inputs &in, int ci, const char *tag)
{
  TH1D *h = nullptr;
  if(ci < 0) f->GetObject("h_inclRecoJetPt", h);
  else if(in.ultraFine) return coarseSum1(f, "h_inclRecoJetPt", ci, tag);
  else f->GetObject(Form("h_inclRecoJetPt_C%d", ci + 1), h);   // 4-class scan: C1..C4
  if(!h) return nullptr;
  h = (TH1D*) h->Clone(Form("%s_%s", h->GetName(), tag)); h->SetDirectory(nullptr);
  return h;
}

double winCount(TH1D *h, double lo, double hi)
{ return h->Integral(h->FindBin(lo + 0.01), h->FindBin(hi - 0.01)); }

// Inverse-variance average of the raw-count ratio hi/lo in [wLo,wHi] over the
// given (lo, hi) pairs, printing each.
double commonRatio(const std::vector<TH1D*> &lo, const std::vector<TH1D*> &hi,
                   double wLo, double wHi, const char *label)
{
  double sw = 0., swk = 0.;
  printf("    %s in [%.0f,%.0f]:", label, wLo, wHi);
  for(size_t i = 0; i < lo.size(); i++){
    const double nl = winCount(lo[i], wLo, wHi), nh = winCount(hi[i], wLo, wHi);
    if(nl <= 0. || nh <= 0.){ printf("  (empty)"); continue; }
    const double k = nh/nl, sk = k*sqrt(1./nl + 1./nh);
    printf("  %.4g+-%.1f%%", k, 100.*sk/k);
    sw += 1./(sk*sk); swk += k/(sk*sk);
  }
  const double k = sw > 0. ? swk/sw : -1.;
  printf("  ->  %.4g\n", k);
  return k;
}

// Trigger-ratio flatness check, summed over classes.
void plateauCheck(const std::vector<TH1D*> &lo, const std::vector<TH1D*> &hi,
                  const std::vector<double> &w, const char *label)
{
  printf("    %-16s", label);
  for(size_t j = 0; j + 1 < w.size(); j++){
    double nl = 0., nh = 0.;
    for(size_t i = 0; i < lo.size(); i++){ nl += winCount(lo[i], w[j], w[j+1]); nh += winCount(hi[i], w[j], w[j+1]); }
    if(nl > 0.) printf("  %3.0f-%3.0f: %.4g+-%.0f%%", w[j], w[j+1], nh/nl, 100./sqrt(nl));
  }
  printf("\n");
}

// Stitch nSpec spectra (1 for pp, 4 for PbPb) with ONE pair of factors.
// Output: per GeV on the common edges.
bool stitchSystem(const Inputs &in, int nSpec, TH1D **out)
{
  TFile *fMB = TFile::Open(in.mb);
  if(!fMB || fMB->IsZombie()){ printf("ERROR: %s: cannot open %s\n", in.name, in.mb.Data()); return false; }
  printf("\n  %s  (MinBias: %s)\n", in.name, gSystem->BaseName(in.mb.Data()));
  if(g_mbOnly){
    for(int i = 0; i < nSpec; i++){
      TH1D *mb = getSpec(fMB, in, nSpec == 1 ? -1 : i, Form("%s_mb_%d", in.name, i));
      if(!mb){ printf("ERROR: %s: h_inclRecoJetPt missing\n", in.name); return false; }
      printf("    %s: MinBias jets in [%.0f,%.0f] = %.0f\n", nSpec == 1 ? "pp" : clsLabel[i],
             normLo, normHi, winCount(mb, normLo, normHi));
      out[i] = (TH1D*) mb->Rebin(NEdge - 1, Form("%s_spec_%d", in.name, i), edges);
      out[i]->SetDirectory(nullptr);
      out[i]->Scale(1., "width");
      delete mb;
    }
    return true;
  }
  TFile *f80 = TFile::Open(in.j80), *f100 = TFile::Open(in.j100);
  if(!f80 || f80->IsZombie() || !f100 || f100->IsZombie()){
    printf("ERROR: %s: cannot open trigger inputs\n", in.name); return false;
  }
  std::vector<TH1D*> mb, j80, j100;
  for(int i = 0; i < nSpec; i++){
    const int ci = nSpec == 1 ? -1 : i;
    mb.push_back  (getSpec(fMB,  in, ci, Form("%s_mb_%d",   in.name, i)));
    j80.push_back (getSpec(f80,  in, ci, Form("%s_j80_%d",  in.name, i)));
    j100.push_back(getSpec(f100, in, ci, Form("%s_j100_%d", in.name, i)));
    if(!mb[i] || !j80[i] || !j100[i]){ printf("ERROR: %s: h_inclRecoJetPt missing\n", in.name); return false; }
  }
  plateauCheck(mb,  j80,  {100,120,150,175,200,250}, "Jet80 / MinBias");
  plateauCheck(j80, j100, {150,175,200,240,280,350,500}, "Jet100 / Jet80");
  const double kMB = commonRatio(mb,  j80,  winMB_lo, winMB_hi, "MinBias -> Jet80 ");
  const double k80 = commonRatio(j80, j100, win80_lo, win80_hi, "Jet80   -> Jet100");
  if(kMB <= 0. || k80 <= 0.){ printf("ERROR: %s: empty normalization window\n", in.name); return false; }

  for(int i = 0; i < nSpec; i++){
    std::vector<StitchSample> s = { {"MinBias", mbFrom, mb[i],  kMB},
                                    {"Jet80",   sw80,   j80[i], k80},
                                    {"Jet100",  sw100,  j100[i], 0.} };
    TH1D *st = stitchTriggerSamples(s, Form("%s_stitched_%d", in.name, i), 0., ptCeiling, false);
    if(!st) return false;
    out[i] = (TH1D*) st->Rebin(NEdge - 1, Form("%s_spec_%d", in.name, i), edges);
    out[i]->SetDirectory(nullptr);
    out[i]->Scale(1., "width");
    delete st;
  }
  return true;
}

// MC reco spectra, per GeV on the common edges. nSpec = 4: PYTHIA+HYDJET
// classes; nSpec = 1: PYTHIA.
bool mcSystem(const char *file, int nSpec, TH1D **out, const char *name)
{
  TFile *f = TFile::Open(Form("%s/%s", mcDir, file));
  if(!f || f->IsZombie()){ printf("ERROR: %s: cannot open %s\n", name, file); return false; }
  for(int i = 0; i < nSpec; i++){
    TH1D *h = nullptr;
    if(nSpec > 1){
      const char *base = g_mcMatched ? "h_recoJetPt_matchedDr" : "h_recoJetPt_all";
      f->GetObject(Form("%s_C%d", base, i + 1), h);
      if(!h){ printf("ERROR: %s: %s_C%d missing\n", name, base, i + 1); return false; }
      h = (TH1D*) h->Clone(Form("%s_reco_%d", name, i));
    } else {
      TH2D *m = nullptr; TH1D *u = nullptr;
      f->GetObject("h_matchedRecoJetPt_genJetPt_allJets", m);
      f->GetObject("h_unmatchedRecoJetPt_allJets", u);
      if(!m || !u){ printf("ERROR: %s: matched/unmatched reco histograms missing\n", name); return false; }
      h = m->ProjectionX(Form("%s_reco", name), 0, -1, "e");   // all gen pT, incl. under/overflow
      if(!g_mcMatched) h->Add(u);
    }
    h->SetDirectory(nullptr);
    out[i] = (TH1D*) h->Rebin(NEdge - 1, Form("%s_spec_%d", name, i), edges);
    out[i]->SetDirectory(nullptr);
    int nDrop = 0;
    for(int b = 1; b <= out[i]->GetNbinsX(); b++){
      const double v = out[i]->GetBinContent(b), e = out[i]->GetBinError(b);
      if(v > 0. && e > 0. && v*v/(e*e) < mcMinNeff){
        out[i]->SetBinContent(b, 0.); out[i]->SetBinError(b, 0.); nDrop++;
        printf("    %s %s: dropped %.0f-%.0f GeV (N_eff = %.0f)\n", name,
               nSpec > 1 ? clsLabel[i] : "pp", out[i]->GetBinLowEdge(b),
               out[i]->GetBinLowEdge(b+1), v*v/(e*e));
      }
    }
    out[i]->Scale(1., "width");
    delete h;
  }
  return true;
}

// Unit integral over [normLo, normHi] for a per-GeV histogram.
void normalizeHighPt(TH1D *h)
{
  const double I = h->Integral(h->FindBin(normLo + 1e-6), h->FindBin(normHi - 1e-6), "width");
  if(I > 0.) h->Scale(1./I);
}

// Lower-pad ratio of each class to a reference, linear y. Bins with an empty
// numerator, or below ratioFrom, are absent rather than zero.
void drawRatios(TPad *pad, TH1D *h[NCls], TH1D *ref, int nDraw, const char *name,
                const char *yTitle, bool yLabels, bool xLabels, double ratioFrom)
{
  pad->cd();
  // linear: ratio panels are always linear here (the low-pT excess reaches
  // ~9, so the range is wide and the percent-level high-pT agreement is not
  // resolved -- the printed tables carry that)
  TH1D *fb = new TH1D(Form("fr_%s", name), "", 1, xLo, xHi);
  fb->SetStats(0);
  styleRatioAxes(fb, "jet p_{T} [GeV]", yLabels ? yTitle : "");
  if(!yLabels) fb->GetYaxis()->SetLabelSize(0.);
  if(!xLabels){ fb->GetXaxis()->SetLabelSize(0.); fb->GetXaxis()->SetTitle(""); }
  fb->GetYaxis()->SetRangeUser(0., 10.);
  fb->Draw("axis");
  unityLine(xLo, xHi)->Draw();
  for(int c = 0; c < nDraw; c++){
    TH1D *r = makeRatio(h[c], ref, Form("r_%s_%d", name, c), RatioErr::kBoth);
    for(int b = 1; b <= r->GetNbinsX(); b++)
      if(h[c]->GetBinContent(b) <= 0. || r->GetBinLowEdge(b) < ratioFrom - 1e-6){
        r->SetBinContent(b, kAbsent); r->SetBinError(b, 0.);
      }
    r->Draw("e1 x0 same");
  }
}

void drawPanel(TPad *top, TPad *mid, TPad *bot, TH1D *h[NCls], TH1D *pp,
               const char *title, const char *algos, bool yTitles, double ppRatioFrom)
{
  top->cd(); top->SetLogy();   // log: the spectra fall by ~5 orders of magnitude
  TH1D *fr = new TH1D(Form("frT_%s", title), "", 1, xLo, xHi);
  fr->SetStats(0);
  fr->GetYaxis()->SetRangeUser(2e-6, 5e2);
  fr->GetXaxis()->SetLabelSize(0.);
  fr->GetYaxis()->SetTitle(yTitles ? Form("dN/dp_{T}, unit integral over %.0f-%.0f GeV", normLo, normHi) : "");
  fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.30);
  fr->GetYaxis()->SetLabelSize(yTitles ? 0.050 : 0.);
  fr->Draw("axis");
  pp->Draw("e1 x0 same");
  for(int c = NCls - 1; c >= 0; c--) h[c]->Draw("e1 x0 same");

  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.064);
  t.DrawLatex(yTitles ? 0.45 : 0.40, 0.82, title);
  t.SetTextSize(0.045);
  t.DrawLatex(yTitles ? 0.45 : 0.40, 0.75, algos);

  drawRatios(mid, h, h[NCls-1], NCls - 1, Form("cls_%s", title), "class / 50-80%",
             yTitles, false, 0.);
  drawRatios(bot, h, pp, NCls, Form("pp_%s", title), "PbPb / pp", yTitles, true, ppRatioFrom);
}

} // namespace

// mode 0: stitched data; 1: MinBias data alone, normalized over [150,200];
// 2: MC (PYTHIA+HYDJET / PYTHIA reco jets), normalized over [250,500];
// 3: MC, gen-matched reco jets only, normalized over [200,280];
// 4: as 1, with the 2026-10-05 PF PbPb MinBias rescan.
void plotStitchedSpectra_highPtNorm_caloVsPF(int mode = 0)
{
  const bool minBiasOnly = (mode == 1 || mode == 4), isMC = (mode == 2 || mode == 3);
  g_mcMatched = (mode == 3);
  g_mbOnly = minBiasOnly;
  if(minBiasOnly){ normLo = 150.; normHi = 200.; xHi = 300.; }
  if(isMC){ normLo = 250.; normHi = 500.; }
  // matched mode: [200,280] is the one window with no weight-dominated bin in
  // any class or collection (250-500 loses 280-350 in calo 10-30% and 350-500
  // in PF 10-30%). The run aborts if that ever stops being true.
  if(g_mcMatched){ normLo = 200.; normHi = 280.; }
  const char *outPath = g_mcMatched ? outMCMatched : isMC ? outMC : mode == 4 ? outMBOnly1005
                      : minBiasOnly ? outMBOnly : outStitched;
  initPlotStyle();
  TH1::AddDirectory(false);

  TH1D *hCalo[NCls], *hPF[NCls], *ppCalo = nullptr, *ppPF = nullptr;
  if(isMC){
    if(!mcSystem(mcPH_calo, NCls, hCalo, "PH_calo") || !mcSystem(mcPY_calo, 1, &ppCalo, "PY_calo") ||
       !mcSystem(mcPH_PF,   NCls, hPF,   "PH_PF")   || !mcSystem(mcPY_PF,   1, &ppPF,   "PY_PF")) return;
  }
  else if(!stitchSystem(caloPbPb, NCls, hCalo) || !stitchSystem(caloPP, 1, &ppCalo) ||
          !stitchSystem(mode == 4 ? pfPbPb_MB1005 : pfPbPb, NCls, hPF) || !stitchSystem(pfPP, 1, &ppPF)) return;
  if(isMC){   // a dropped bin inside the window would bias the normalization
    std::vector<TH1D*> all = {ppCalo, ppPF};
    for(int c = 0; c < NCls; c++){ all.push_back(hCalo[c]); all.push_back(hPF[c]); }
    for(TH1D *h : all)
      for(int b = h->FindBin(normLo + 1e-6); b <= h->FindBin(normHi - 1e-6); b++)
        if(h->GetBinContent(b) <= 0.){
          printf("ERROR: %s has a dropped bin at %.0f GeV inside the normalization window\n",
                 h->GetName(), h->GetBinLowEdge(b));
          if(g_mcMatched) return;
        }
  }
  for(int c = 0; c < NCls; c++)
    for(TH1D *h : {hPF[c], hCalo[c]}){ normalizeHighPt(h); styleH(h, clsHex[c], clsMark[c], 1.3); }
  for(TH1D *h : {ppCalo, ppPF}){ normalizeHighPt(h); styleH(h, okabeHex[7], markCross, 1.5); }

  for(int sys = 0; sys < 2; sys++){
    TH1D **h = sys ? hPF : hCalo; TH1D *pp = sys ? ppPF : ppCalo;
    printf("\n  PbPb class / pp (%s), both normalized over %.0f-%.0f GeV\n",
           sys ? "PF" : "calo", normLo, normHi);
    for(int c = 0; c < NCls; c++){
      printf("  %-8s", clsLabel[c]);
      for(double x : {50., 60., 70., 80., 90., 100., 120., 150., 200., 300.}){
        const int b = pp->FindBin(x + 1e-3);
        printf("  %3.0f:%.3f", x, h[c]->GetBinContent(b)/pp->GetBinContent(b));
      }
      printf("\n");
    }
  }

  // Shape summary: fraction of the normalized spectrum at 150-200 relative to
  // 50-80%, i.e. how much steeper each class is.
  printf("\n  normalized to unit integral over %.0f-%.0f GeV; ratio to 50-80%%\n", normLo, normHi);
  printf("  %-8s", "class");
  const double show[] = {50, 70, 90, 100, 120, 150, 200, 300};
  for(double x : show) printf("   calo@%3.0f  PF@%3.0f", x, x);
  printf("\n");
  for(int c = 0; c < NCls; c++){
    printf("  %-8s", clsLabel[c]);
    for(double x : show){
      const int bc = hCalo[c]->FindBin(x + 1e-3), bp = hPF[c]->FindBin(x + 1e-3);
      const double rc = hCalo[NCls-1]->GetBinContent(bc) > 0 && hCalo[c]->GetBinContent(bc) > 0 ?
                        hCalo[c]->GetBinContent(bc)/hCalo[NCls-1]->GetBinContent(bc) : -1;
      const double rp = hPF[c]->GetBinContent(bp)/hPF[NCls-1]->GetBinContent(bp);
      if(rc > 0) printf("   %8.3f", rc); else printf("   %8s", "-");
      printf(" %7.3f", rp);
    }
    printf("\n");
  }

  TCanvas *cv = new TCanvas("cSpec", "", 1300, 1150);
  const double xs = 0.535, y1 = 0.27, y2 = 0.46;   // bottom pad carries the x axis
  TPad *tL = new TPad("tL", "", 0., y2, xs, 1.), *mL = new TPad("mL", "", 0., y1, xs, y2),
       *bL = new TPad("bL", "", 0., 0., xs, y1);
  TPad *tR = new TPad("tR", "", xs, y2, 1., 1.), *mR = new TPad("mR", "", xs, y1, 1., y2),
       *bR = new TPad("bR", "", xs, 0., 1., y1);
  for(TPad *p : {tL, mL, bL}){ p->SetLeftMargin(0.15); p->SetRightMargin(0.01); }
  for(TPad *p : {tR, mR, bR}){ p->SetLeftMargin(0.02); p->SetRightMargin(0.03); }
  for(TPad *p : {tL, tR}){ p->SetTopMargin(0.08); p->SetBottomMargin(0.02); }
  for(TPad *p : {mL, mR}){ p->SetTopMargin(0.02); p->SetBottomMargin(0.02); }
  for(TPad *p : {bL, bR}){ p->SetTopMargin(0.02); p->SetBottomMargin(0.30); }
  for(TPad *p : {tL, mL, bL, tR, mR, bR}) p->Draw();

  // jet collections as loaded by the scans (pp_scan.C / PbPb_scan.C loadJet):
  // pp is unsubtracted, PbPb carries its own UE subtraction
  drawPanel(tL, mL, bL, hCalo, ppCalo, "calo jets, AK4Calo JEC",
            "pp: ak4Calo,  PbPb: akPu4Calo", true,  0.);
  drawPanel(tR, mR, bR, hPF,   ppPF,   "PF jets, AK4PF JEC",
            "pp: ak4PF,  PbPb: akCs4PF", false, 0.);

  // the ratio pads are not all the same height, so match their y-axis text
  for(TPad *p : {mL, bL}){
    TH1D *f = (TH1D*) p->GetListOfPrimitives()->At(0);
    const double hFrac = (p == mL) ? (y2 - y1) : y1;
    const double s = 0.085 * 0.27 / hFrac;
    f->GetYaxis()->SetTitleSize(s); f->GetYaxis()->SetLabelSize(s);
    f->GetYaxis()->SetTitleOffset(0.80 * hFrac / 0.27);
    p->Modified();
  }

  tL->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.046);
  if(isMC) t.SetTextSize(0.040);
  t.DrawLatex(0.15, 0.94, isMC
    ? "PYTHIA+HYDJET / PYTHIA, anti-k_{T} R = 0.4, |#eta| < 1.6"
    : "PbPb, pp #sqrt{s_{NN}} = 5.02 TeV, anti-k_{T} R = 0.4, |#eta| < 1.6");
  TLegend *leg = makeLegend(0.20, 0.05, 0.50, 0.38, 0.052);
  for(int c = 0; c < NCls; c++) leg->AddEntry(hCalo[c], clsLabel[c], "p");
  leg->AddEntry(ppCalo, "pp", "p");
  leg->Draw();

  tR->cd();
  t.SetTextSize(0.038); t.SetTextColor(kGray+2);
  if(isMC){
    t.DrawLatex(0.06, 0.20, g_mcMatched ? "MC gen-matched reco jets, DiJet #hat{p}_{T} > 15 GeV"
                                        : "MC reco jets, DiJet #hat{p}_{T} > 15 GeV, no trigger");
    t.DrawLatex(0.06, 0.13, "No unfolding, no fake-jet subtraction");
  } else if(minBiasOnly){
    t.DrawLatex(0.06, 0.20, "MinBias only, no unfolding, no fake-jet subtraction");
  } else {
    t.DrawLatex(0.06, 0.20, "Stitched spectra, no unfolding, no fake-jet subtraction");
    t.DrawLatex(0.06, 0.13, "All: MinBias < 150 < Jet80 < 200 < Jet100 GeV");
  }

  savePdfTight(cv, outPath);
  printf("\n  figure: %s\n", outPath);
}
