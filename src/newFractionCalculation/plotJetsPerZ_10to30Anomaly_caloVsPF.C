// The 10-30% anomaly, calo vs PF, in one figure for the conveners.
//
//   top    : (jets per Z)_PbPb / (jets per Z)_pp in 0-10% and 10-30%, for both
//            jet collections
//   bottom : the 10-30% ratio divided by the 0-10% ratio, per collection
//
// The point of the figure: 10-30% sits only ~1-6% above 0-10%, and the jet
// collection does not change that. For reference (not drawn), ATLAS R_AA
// 10-20% / 0-10% is ~1.11-1.14 over 150-500 GeV (PLB 790 (2019) 108,
// Tables 19/20), and 10-30% should separate at least as much.
//
// Inputs, both trigger-only, no unfolding, no fake-jet subtraction:
//   calo : jetsPerZ_caloJets_10pctBins.C(true) -- manual AK4Calo JEC, nominal
//          classes from the ultra-fine scans.
//   PF   : calculateJetsPerZ_caloJets.C(false,false,false,false) -- forest JEC,
//          which is the correct payload for PF jets.
// The old forest-JEC calo curve (histograms_JetsPerZ_caloJets_trigOnly_*)
// separates the classes better (~1.08-1.10) but is mis-calibrated by the
// AK4PF payload and is deliberately NOT used.
//
// Only pT >= 150 GeV: below that the PF chain's pp comes from a MinBias
// normalization that undershoots by ~1.9 (see
// plotJetsPerZ_caloVsPF_manualJEC_coarse.C). Above 150 both chains share the
// edges {150, 200, 300, 500}.
//
// Errors on the double ratio: the two PbPb classes are independent events, so
// both are propagated (RatioErr::kBoth). The pp spectrum cancels exactly in the
// double ratio; its statistical error is negligible, so propagating it through
// both single ratios overstates nothing visible.
//
// Usage, from src/newFractionCalculation/:
//   root -l -b -q plotJetsPerZ_10to30Anomaly_caloVsPF.C

#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/ratioPanel.h"
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include <cstdio>

namespace {

const char *f_calo = "./rootFiles/JetsPerZ/jetsPerZ_caloJets_coarseBins.root";
const char *f_PF   = "./rootFiles/JetsPerZ/histograms_JetsPerZ_PFJets_trigOnly_noUnfold.root";
const char *outPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/"
                      "JetsPerZ/JetsPerZ_10to30Anomaly_caloVsPF.pdf";

const double ptLo = 150., ptHi = 500.;
const double edges[] = {150., 200., 300., 500.};
const int    nB = 3;

// Copy onto the common {150,200,300,500} axis, pairing by edge, not index.
TH1D *onCommonAxis(TH1D *h, const char *name)
{
  TH1D *o = new TH1D(name, "", nB, edges);
  o->SetDirectory(nullptr);
  for(int b = 1; b <= nB; b++){
    const int j = h->FindBin(0.5*(edges[b-1] + edges[b]));
    if(fabs(h->GetBinLowEdge(j) - edges[b-1]) > 1e-6 ||
       fabs(h->GetBinLowEdge(j+1) - edges[b]) > 1e-6){
      printf("ERROR: %s has no bin [%g,%g]\n", h->GetName(), edges[b-1], edges[b]);
      continue;
    }
    o->SetBinContent(b, h->GetBinContent(j));
    o->SetBinError(b, h->GetBinError(j));
  }
  return o;
}

} // namespace

void plotJetsPerZ_10to30Anomaly_caloVsPF()
{
  initPlotStyle();

  TFile *fc = TFile::Open(f_calo);
  TFile *fp = TFile::Open(f_PF);
  if(!fc || fc->IsZombie()){ printf("ERROR: run jetsPerZ_caloJets_10pctBins.C(true) first\n"); return; }
  if(!fp || fp->IsZombie()){ printf("ERROR: run calculateJetsPerZ_caloJets.C(false,false,false,false) first\n"); return; }

  TH1D *c1 = onCommonAxis((TH1D*) fc->Get("ratio_0to10"),  "calo_0to10");
  TH1D *c2 = onCommonAxis((TH1D*) fc->Get("ratio_10to30"), "calo_10to30");
  TH1D *p1 = onCommonAxis((TH1D*) fp->Get("r_C1_r"),       "PF_0to10");
  TH1D *p2 = onCommonAxis((TH1D*) fp->Get("r_C2_r"),       "PF_10to30");

  TH1D *dCalo = makeRatio(c2, c1, "dCalo", RatioErr::kBoth);
  TH1D *dPF   = makeRatio(p2, p1, "dPF",   RatioErr::kBoth);

  const char *hexCalo = okabeHex[5];   // blue
  const char *hexPF   = okabeHex[6];   // vermillion
  styleH(c1, hexCalo, markFilledCircle, 1.4);
  styleH(c2, hexCalo, markOpenCircle,   1.4);
  styleH(p1, hexPF,   markFilledSquare, 1.4);
  styleH(p2, hexPF,   markOpenSquare,   1.4);
  styleH(dCalo, hexCalo, markFilledCircle, 1.4);
  styleH(dPF,   hexPF,   markFilledSquare, 1.4);
  for(TH1D *h : {c1, c2, p1, p2, dCalo, dPF}) h->SetLineWidth(2);

  TCanvas *c = new TCanvas("c10to30", "", 800, 900);
  TPad *top, *bot;
  splitPads(top, bot, 0.36);

  // ---- top: the two classes, both collections -----------------------------
  top->cd();
  TH1D *fr = new TH1D("frTop", "", 1, ptLo, ptHi);
  fr->SetStats(0);
  fr->GetYaxis()->SetRangeUser(0.35, 0.80);
  fr->GetXaxis()->SetLabelSize(0.);
  fr->GetYaxis()->SetTitle("(jets per Z)_{PbPb} / (jets per Z)_{pp}");
  fr->GetYaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleOffset(1.35);
  fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetNdivisions(505);
  fr->Draw("axis");
  p1->Draw("e1 x0 same"); p2->Draw("e1 x0 same");
  c1->Draw("e1 x0 same"); c2->Draw("e1 x0 same");

  TLegend *leg = makeLegend(0.20, 0.60, 0.62, 0.88, 0.042);
  leg->SetNColumns(2);
  leg->SetHeader("            0-10%      10-30%");
  leg->AddEntry(c1, " ", "p"); leg->AddEntry(c2, "calo jets, AK4Calo JEC", "p");
  leg->AddEntry(p1, " ", "p"); leg->AddEntry(p2, "PF jets, AK4PF JEC", "p");
  leg->Draw();

  TLatex t; t.SetNDC(); t.SetTextFont(42);
  t.SetTextSize(0.042);
  t.DrawLatex(0.17, 0.945, "PbPb / pp, #sqrt{s_{NN}} = 5.02 TeV, anti-k_{T} R = 0.4, |#eta| < 1.6");
  t.SetTextSize(0.034); t.SetTextColor(kGray+2);
  t.DrawLatex(0.20, 0.10, "Jet80 + Jet100 triggers, no unfolding, no fake-jet subtraction");
  t.DrawLatex(0.20, 0.05, "Statistical errors only");

  // ---- bottom: 10-30 over 0-10 --------------------------------------------
  bot->cd();
  TH1D *fb = new TH1D("frBot", "", 1, ptLo, ptHi);
  fb->SetStats(0);
  styleRatioAxes(fb, "jet p_{T} [GeV]", "10-30% / 0-10%");
  fb->GetYaxis()->SetRangeUser(0.96, 1.16);
  fb->Draw("axis");
  unityLine(ptLo, ptHi)->Draw();
  dPF->Draw("e1 x0 same");
  dCalo->Draw("e1 x0 same");

  c->cd();
  savePdfTight(c, outPath);

  printf("\n  pT bin      calo 0-10  calo 10-30  calo ratio |  PF 0-10  PF 10-30  PF ratio\n");
  for(int b = 1; b <= nB; b++)
    printf("  %3.0f-%3.0f   %8.3f  %9.3f  %5.3f+-%.3f | %7.3f  %8.3f  %5.3f+-%.3f\n",
           edges[b-1], edges[b], c1->GetBinContent(b), c2->GetBinContent(b),
           dCalo->GetBinContent(b), dCalo->GetBinError(b),
           p1->GetBinContent(b), p2->GetBinContent(b),
           dPF->GetBinContent(b), dPF->GetBinError(b));
  printf("\n  figure: %s\n", outPath);
}
