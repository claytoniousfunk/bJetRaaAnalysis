// PbPb/pp jets per Z from the stitched spectra, as a function of CENTRALITY,
// one series per jet-pT bin. Left panel calo jets, right panel PF jets.
//
// The question is how the ratio evolves from central to peripheral. A smooth
// rise is expected; the anomaly is 10-30% sitting on top of 0-10%.
//
// Inputs (no unfolding, no fake-jet subtraction):
//   calo : jetsPerZ_caloJets_10pctBins.C, manual AK4Calo JEC.
//            coarse classes -> jetsPerZ_caloJets_coarseBins.root  (filled)
//            10% classes    -> jetsPerZ_caloJets_10pctBins.root   (open)
//   PF   : calculateJetsPerZ_caloJets.C(false), forest (= AK4PF) JEC,
//          MinBias + Jet60/80/100 stitch -> histograms_JetsPerZ_PFJets_noUnfold.root
//          Only the four coarse classes exist for PF.
//
// pT >= 150 GeV only: below 150 the PF pp normalization comes from MinBias and
// undershoots by ~1.9 (see plotJetsPerZ_caloVsPF_manualJEC_coarse.C). The three
// pT bins {150-200, 200-300, 300-500} are shared by every input.
//
// The 10% calo classes stop at 80% to match the coarse range; 80-90% exists in
// the file but is not part of the analysis.
//
// Usage, from src/newFractionCalculation/:
//   root -l -b -q plotJetsPerZ_vsCentrality_caloVsPF.C

#include "../../headers/plotting/plotStyle.h"
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include <cstdio>

namespace {

const char *f_caloCoarse = "./rootFiles/JetsPerZ/jetsPerZ_caloJets_coarseBins.root";
const char *f_calo10     = "./rootFiles/JetsPerZ/jetsPerZ_caloJets_10pctBins.root";
const char *f_PF         = "./rootFiles/JetsPerZ/histograms_JetsPerZ_PFJets_noUnfold.root";
const char *outPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/"
                      "JetsPerZ/JetsPerZ_vsCentrality_caloVsPF.pdf";

const int    NCoarse = 4;
const double coarseLo[NCoarse] = {0, 10, 30, 50};
const double coarseHi[NCoarse] = {10, 30, 50, 80};
const char  *caloCoarseTag[NCoarse] = {"0to10","10to30","30to50","50to80"};

const int    N10 = 8;   // 0-80%

const int    NPt = 3;
const double ptLo[NPt] = {150, 200, 300};
const double ptHi[NPt] = {200, 300, 500};
const char  *ptHex[NPt] = {okabeHex[5], okabeHex[6], okabeHex[3]};  // blue, vermillion, green

// Value and error of h in the bin [lo,hi]; the bin must exist exactly.
bool binValue(TH1D *h, double lo, double hi, double &v, double &e)
{
  if(!h) return false;
  const int j = h->FindBin(0.5*(lo+hi));
  if(j < 1 || j > h->GetNbinsX()) return false;
  if(fabs(h->GetBinLowEdge(j) - lo) > 1e-6 || fabs(h->GetBinLowEdge(j+1) - hi) > 1e-6){
    printf("ERROR: %s has no bin [%g,%g]\n", h->GetName(), lo, hi);
    return false;
  }
  v = h->GetBinContent(j); e = h->GetBinError(j);
  return v > 0.;
}

TH1D *frame(const char *name, bool yLabels)
{
  TH1D *f = new TH1D(name, "", 1, 0., 80.);
  f->SetStats(0);
  f->GetYaxis()->SetRangeUser(0.35, 0.90);
  f->GetXaxis()->SetTitle("centrality [%]");
  f->GetXaxis()->SetTitleSize(0.055); f->GetXaxis()->SetLabelSize(0.050);
  f->GetXaxis()->SetTitleOffset(1.05);
  f->GetYaxis()->SetTitle(yLabels ? "(jets per Z)_{PbPb} / (jets per Z)_{pp}" : "");
  f->GetYaxis()->SetTitleSize(0.055); f->GetYaxis()->SetLabelSize(yLabels ? 0.050 : 0.);
  f->GetYaxis()->SetTitleOffset(1.35);
  f->GetYaxis()->SetNdivisions(510);
  return f;
}

} // namespace

void plotJetsPerZ_vsCentrality_caloVsPF()
{
  initPlotStyle();

  TFile *fcc = TFile::Open(f_caloCoarse);
  TFile *fc10 = TFile::Open(f_calo10);
  TFile *fp = TFile::Open(f_PF);
  if(!fcc || fcc->IsZombie() || !fc10 || fc10->IsZombie()){
    printf("ERROR: run jetsPerZ_caloJets_10pctBins.C(true) and (false) first\n"); return; }
  if(!fp || fp->IsZombie()){ printf("ERROR: run calculateJetsPerZ_caloJets.C(false) first\n"); return; }

  TGraphErrors *gCaloC[NPt], *gCalo10[NPt], *gPF[NPt];
  for(int k = 0; k < NPt; k++){
    gCaloC[k] = new TGraphErrors(); gCalo10[k] = new TGraphErrors(); gPF[k] = new TGraphErrors();
    const int col = TColor::GetColor(ptHex[k]);
    for(TGraphErrors *g : {gCaloC[k], gCalo10[k], gPF[k]}){
      g->SetLineColor(col); g->SetMarkerColor(col); g->SetLineWidth(2); g->SetMarkerSize(1.5);
    }
    gCaloC[k]->SetMarkerStyle(markFilledCircle);
    gCalo10[k]->SetMarkerStyle(markOpenDiamond); gCalo10[k]->SetMarkerSize(1.8);
    gPF[k]->SetMarkerStyle(markFilledSquare);
  }

  printf("\n  PbPb/pp jets per Z\n  %-8s", "class");
  for(int k = 0; k < NPt; k++) printf("   calo %3.0f-%3.0f   PF %3.0f-%3.0f ", ptLo[k], ptHi[k], ptLo[k], ptHi[k]);
  printf("\n");

  for(int c = 0; c < NCoarse; c++){
    const double x = 0.5*(coarseLo[c]+coarseHi[c]), ex = 0.5*(coarseHi[c]-coarseLo[c]);
    TH1D *hc = (TH1D*) fcc->Get(Form("ratio_%s", caloCoarseTag[c]));
    TH1D *hp = (TH1D*) fp->Get(Form("r_C%d_r", c+1));
    printf("  %2.0f-%2.0f%%  ", coarseLo[c], coarseHi[c]);
    for(int k = 0; k < NPt; k++){
      double v, e;
      if(binValue(hc, ptLo[k], ptHi[k], v, e)){
        const int n = gCaloC[k]->GetN(); gCaloC[k]->SetPoint(n, x, v); gCaloC[k]->SetPointError(n, ex, e);
        printf("  %.3f+-%.3f", v, e);
      } else printf("  %11s", "-");
      if(binValue(hp, ptLo[k], ptHi[k], v, e)){
        const int n = gPF[k]->GetN(); gPF[k]->SetPoint(n, x, v); gPF[k]->SetPointError(n, ex, e);
        printf("  %.3f+-%.3f ", v, e);
      } else printf("  %12s", "-");
    }
    printf("\n");
  }

  printf("\n  calo, 10%% classes\n");
  for(int c = 0; c < N10; c++){
    TH1D *h = (TH1D*) fc10->Get(Form("ratio_%dto%d", 10*c, 10*(c+1)));
    printf("  %2d-%2d%%  ", 10*c, 10*(c+1));
    for(int k = 0; k < NPt; k++){
      double v, e;
      if(!binValue(h, ptLo[k], ptHi[k], v, e)){ printf("  %11s", "-"); continue; }
      const int n = gCalo10[k]->GetN();
      gCalo10[k]->SetPoint(n, 10.*c + 5., v); gCalo10[k]->SetPointError(n, 0., e);
      printf("  %.3f+-%.3f", v, e);
    }
    printf("\n");
  }

  TCanvas *cv = new TCanvas("cCent", "", 1300, 650);
  const double xSplit = 0.535;
  TPad *pL = new TPad("pL", "", 0., 0., xSplit, 1.);
  TPad *pR = new TPad("pR", "", xSplit, 0., 1., 1.);
  pL->SetLeftMargin(0.15); pL->SetRightMargin(0.01);
  pR->SetLeftMargin(0.02); pR->SetRightMargin(0.03);
  for(TPad *p : {pL, pR}){ p->SetTopMargin(0.08); p->SetBottomMargin(0.13); }
  pL->Draw(); pR->Draw();

  TLatex t; t.SetNDC(); t.SetTextFont(42);

  // ---- calo ----------------------------------------------------------------
  pL->cd();
  frame("frL", true)->Draw("axis");
  for(int k = 0; k < NPt; k++){ gCalo10[k]->Draw("pz same"); gCaloC[k]->Draw("pz same"); }
  t.SetTextSize(0.052); t.DrawLatex(0.19, 0.85, "calo jets, AK4Calo JEC");
  t.SetTextSize(0.040);
  t.DrawLatex(0.15, 0.94, "PbPb / pp, #sqrt{s_{NN}} = 5.02 TeV, anti-k_{T} R = 0.4, |#eta| < 1.6");

  TLegend *lc = makeLegend(0.19, 0.60, 0.70, 0.81, 0.040);
  for(int k = 0; k < NPt; k++)
    lc->AddEntry(gCaloC[k], Form("%.0f < p_{T} < %.0f GeV", ptLo[k], ptHi[k]), "lp");
  lc->Draw();
  TLegend *lc2 = makeLegend(0.19, 0.17, 0.75, 0.27, 0.038);
  lc2->AddEntry(gCaloC[0],  "analysis classes (bar = class width)", "p");
  lc2->AddEntry(gCalo10[0], "10% classes", "p");
  lc2->Draw();

  // ---- PF ------------------------------------------------------------------
  pR->cd();
  frame("frR", false)->Draw("axis");
  for(int k = 0; k < NPt; k++) gPF[k]->Draw("pz same");
  t.SetTextSize(0.057); t.DrawLatex(0.06, 0.85, "PF jets, AK4PF JEC");
  t.SetTextSize(0.040); t.SetTextColor(kGray+2);
  t.DrawLatex(0.06, 0.22, "Stitched trigger spectra, p_{T} > 150 GeV");
  t.DrawLatex(0.06, 0.17, "No unfolding, no fake-jet subtraction; stat. errors only");

  savePdfTight(cv, outPath);
  printf("\n  figure: %s\n", outPath);
}
