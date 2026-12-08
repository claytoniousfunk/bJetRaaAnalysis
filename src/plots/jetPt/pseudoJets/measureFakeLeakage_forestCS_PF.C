// Leakage of real-jet fragments into the forest-CS mixed-event combinatorial-jet
// estimate, MEASURED per coarse class (2026-11-05, user: "remeasure the leakage").
//
// The mixed events copy PF candidates out of real events, so a real jet's leading
// fragments can seed a mixed-event jet; that gives a constant fraction of the real
// spectrum at high pT, where genuine combinatorial jets are absent. The leakage is
// the plateau of
//   L(pT) = fake / MinBias          (per event, the chain's denominator: the calo-
//                                    matched MinBias Part1 scan, h_inclRecoJetPt)
// fitted with a constant over a window where the combinatorial part is negligible,
// with a straight line as the flatness test (slope per 100 GeV), and the same
// against the same-event emulated jets (h_csJetPt_JEC of the same-event forest-CS
// scan: the like-for-like denominator without the calo match).
//
// Fit window: 80-200 GeV in 10-80% (the fitted combinatorial remainder is < 0.2% at
// 70 GeV there), 110-200 GeV in 0-10% (0.24% at 100 GeV); both scanned below.
//
// Inputs: rootFiles/fakeJets/fakeJets_forestCS.root (the chain's estimate, per
// event), the 2026-10-06 calo-matched MinBias scan, the 2026-10-29 same-event
// forest-CS scan. Usage, from src/plots/jetPt/pseudoJets/:
//   root -l -b -q measureFakeLeakage_forestCS_PF.C
// Writes figures/jetKinematics/fakeJets/fakeLeakage_forestCS_PF.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TFitResult.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include "../../../../headers/plotting/plotStyle.h"
#include "../../../../headers/plotting/coarseCent.h"
#include "../../../../headers/plotting/gridPads.h"
#include "../../../../headers/functions/fakeJetLeakFit.h"

namespace lkm {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const double edges[] = {60, 70, 80, 90, 100, 110, 120, 140, 160, 200, 250, 300};
const int nE = sizeof(edges)/sizeof(edges[0]) - 1;

TH1D* perEvent(TFile *f, const char *base, int c, const char *tag){
  TH1D *h = coarseSum1(f, base, c, tag); const double n = coarseEvents(f, c, "h_vz");
  if(!h || n <= 0.) return nullptr;
  h->Scale(1./n); return h;
}
// ratio num/den summed in the coarse edges, as a graph (bins with no fake entry get the one-entry error)
TGraphErrors* ratioGraph(TH1D *num, TH1D *den){
  double eOne = 0.;
  for(int b = 1; b <= num->GetNbinsX(); b++){ const double e = num->GetBinError(b); if(e > 0. && (eOne == 0. || e < eOne)) eOne = e; }
  TGraphErrors *g = new TGraphErrors();
  for(int k = 0; k < nE; k++){
    double n = 0., n2 = 0., d = 0., d2 = 0.;
    for(int b = 1; b <= den->GetNbinsX(); b++){
      const double x = den->GetBinCenter(b); if(x < edges[k] || x > edges[k+1]) continue;
      n += num->GetBinContent(b); n2 += pow(num->GetBinError(b), 2);
      d += den->GetBinContent(b); d2 += pow(den->GetBinError(b), 2);
    }
    if(d <= 0.) continue;
    if(n2 <= 0.) n2 = eOne*eOne;
    const double r = n/d, e = r*sqrt(n2/TMath::Max(n*n, 1e-300) + d2/(d*d));
    const int i = g->GetN(); g->SetPoint(i, 0.5*(edges[k] + edges[k+1]), r);
    g->SetPointError(i, 0.5*(edges[k+1] - edges[k]), n > 0. ? e : sqrt(n2)/d);
  }
  return g;
}
struct Fit { double c, ec, chi2c; int ndfc; double slope, eslope, chi2l; };
Fit fitPlateau(TGraphErrors *g, double lo, double hi){
  // x errors are bin half-widths for drawing; fit with y errors only
  TGraphErrors gy;
  for(int i = 0; i < g->GetN(); i++){ const double x = g->GetX()[i]; if(x < lo || x > hi) continue;
    const int n = gy.GetN(); gy.SetPoint(n, x, g->GetY()[i]); gy.SetPointError(n, 0., g->GetEY()[i]); }
  Fit F{};
  TF1 c0("c0", "[0]", lo, hi); gy.Fit(&c0, "Q0N");
  F.c = c0.GetParameter(0); F.ec = c0.GetParError(0); F.chi2c = c0.GetChisquare(); F.ndfc = c0.GetNDF();
  TF1 l1("l1", "[0] + [1]*(x - 100.)/100.", lo, hi); gy.Fit(&l1, "Q0N");
  F.slope = l1.GetParameter(1); F.eslope = l1.GetParError(1); F.chi2l = l1.GetChisquare();
  return F;
}
}

void measureFakeLeakage_forestCS_PF(){
  using namespace lkm;
  initPlotStyle();
  const TString scan = Form("%s/rootFiles/scanningOuput/PbPb/", repo);
  TFile *fFake = TFile::Open(Form("%s/rootFiles/fakeJets/fakeJets_forestCS.root", repo));
  TFile *fCM   = TFile::Open(scan + "PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root");
  TFile *fSame = TFile::Open(scan + "PbPb_MinBias_Part1_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_sameEventPFClustering_pseudoJetCandPtMin-0.0_caloConstituents_bkgMapOverride_2026-10-29_forestCS_ultraFineCentBins.root");
  if(!fFake || !fCM || !fSame){ printf("ERROR: an input did not open\n"); return; }

  const int order[4] = {3, 2, 1, 0};
  const char *lab[4] = {"PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const double winLo[4] = {110., 80., 80., 80.}, winHi = 200.;
  TGraphErrors *gCM[4], *gSE[4]; Fit fCMf[4], fSEf[4];
  double sw = 0., swx = 0.;   // inverse-variance mean of 10-80%
  printf("\n  leakage = plateau of fake / denominator, constant fit; slope = straight-line fit, per 100 GeV\n");
  printf("  %-7s %-11s  %-18s %-10s %-18s | %-18s %-10s %-18s\n", "class", "window", "L (calo-matched MB)", "chi2/ndf", "slope", "L (same-event CS)", "chi2/ndf", "slope");
  for(int c = 0; c < 4; c++){
    TH1D *fk = nullptr; fFake->GetObject(Form("h_fakeJets_C%d", c + 1), fk);
    TH1D *cm = perEvent(fCM, "h_inclRecoJetPt", c, "cm"), *se = perEvent(fSame, "h_csJetPt_JEC", c, "se");
    if(!fk || !cm || !se){ printf("ERROR: class %s incomplete\n", lab[c]); return; }
    gCM[c] = ratioGraph(fk, cm); gSE[c] = ratioGraph(fk, se);
    fCMf[c] = fitPlateau(gCM[c], winLo[c], winHi); fSEf[c] = fitPlateau(gSE[c], winLo[c], winHi);
    printf("  %-7s %3.0f-%3.0f GeV  %.4f +- %.4f    %5.1f/%-4d %+.4f +- %.4f  | %.4f +- %.4f    %5.1f/%-4d %+.4f +- %.4f\n",
           coarseLabel[c], winLo[c], winHi, fCMf[c].c, fCMf[c].ec, fCMf[c].chi2c, fCMf[c].ndfc, fCMf[c].slope, fCMf[c].eslope,
           fSEf[c].c, fSEf[c].ec, fSEf[c].chi2c, fSEf[c].ndfc, fSEf[c].slope, fSEf[c].eslope);
    if(c > 0){ const double w = 1./pow(fCMf[c].ec, 2); sw += w; swx += w*fCMf[c].c; }
  }
  // the mixed-event entries are not independent: each pool event's real jet fragments enter
  // many mixed events, so the per-bin Poisson errors undercount and single bins spike. The
  // plateau errors are therefore scaled by sqrt(chi2/ndf) where that exceeds 1 (PDG).
  printf("\n  with errors scaled by sqrt(chi2/ndf) (> 1 only):\n");
  sw = 0.; swx = 0.;
  for(int c = 0; c < 4; c++){
    const double sc = TMath::Max(1., sqrt(fCMf[c].chi2c/fCMf[c].ndfc));
    fCMf[c].ec *= sc;
    printf("  %-7s L = %.4f +- %.4f   (scale %.2f)\n", coarseLabel[c], fCMf[c].c, fCMf[c].ec, sc);
    if(c > 0){ const double w = 1./pow(fCMf[c].ec, 2); sw += w; swx += w*fCMf[c].c; }
  }
  const double mean = swx/sw, emean = 1./sqrt(sw);
  double chiM = 0.; for(int c = 1; c < 4; c++) chiM += pow((fCMf[c].c - mean)/fCMf[c].ec, 2);
  printf("\n  10-80%% inverse-variance mean (calo-matched MB): %.4f +- %.4f, chi2/ndf of the three classes about it %.1f/2\n", mean, emean, chiM);
  printf("  0-10%% / 10-80%% mean: %.2f\n", fCMf[0].c/mean);

  // what the leakage does to the chain's exp(a + b pT) fit of the remainder (fakeJetLeakFit.h)
  printf("\n  chain fit exp(a + b pT), 60-140 GeV, of (fake - L x MB)/MB: chi2/ndf and fit at 70 / 100 GeV\n");
  for(int c = 0; c < 4; c++){
    TH1D *fk = nullptr; fFake->GetObject(Form("h_fakeJets_C%d", c + 1), fk);
    TH1D *cm = perEvent(fCM, "h_inclRecoJetPt", c, "cmF");
    printf("  %-7s", coarseLabel[c]);
    for(double L : {0.026, mean, fCMf[c].c}){
      double par[4]; TH1D *o = fakeLeakFit(fk, cm, L, 0, Form("lf_%d_%.4f", c, L), par);
      printf("   L %.4f: %5.1f/%.0f, %.2f%% / %.3f%%", L, par[2], par[3], 100.*exp(par[0] + par[1]*70.), 100.*exp(par[0] + par[1]*100.));
      delete o;
    }
    printf("\n");
  }

  // window scan: lower edge of the constant fit
  printf("\n  lower edge of the fit window (upper 200 GeV), L against the calo-matched MB:\n  %-7s", "class");
  const double los[] = {60., 70., 80., 90., 100., 110., 120.};
  for(double lo : los) printf("   %3.0f GeV       ", lo);
  printf("\n");
  for(int c = 0; c < 4; c++){
    printf("  %-7s", coarseLabel[c]);
    for(double lo : los){ Fit F = fitPlateau(gCM[c], lo, winHi); printf("  %.4f (%4.1f/%d)", F.c, F.chi2c, F.ndfc); }
    printf("\n");
  }

  // ---- figure: fake / MB per class, peripheral to central, both denominators, fitted plateau ----
  gSystem->mkdir(Form("%s/figures/jetKinematics/fakeJets", repo), kTRUE);
  TCanvas *cv = new TCanvas("cLeak", "", 2000, 700);
  GridPads g = makeGridPads(cv, 4, 1, 0.075, 0.012, 0.17, 0.10);
  const double xLo = 60., xHi = 300., yLo = 0., yHi = 0.10;
  TGraphErrors *legA = nullptr, *legB = nullptr; TLine *legL = nullptr;
  for(int ix = 0; ix < 4; ix++){
    const int c = order[ix];
    g.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(xLo, yLo, xHi, yHi); g.styleFrame(fr, ix, 0, 0.070);
    fr->GetXaxis()->SetLabelSize(0.070*g.padW(0)/g.padW(ix)); fr->GetXaxis()->SetNdivisions(505);
    TBox *bx = new TBox(winLo[c], fCMf[c].c - fCMf[c].ec, winHi, fCMf[c].c + fCMf[c].ec);
    bx->SetFillColorAlpha(TColor::GetColor(hexData), 0.25); bx->SetLineWidth(0); bx->Draw();
    TLine *l = new TLine(winLo[c], fCMf[c].c, winHi, fCMf[c].c); l->SetLineColor(TColor::GetColor(hexData)); l->SetLineWidth(3); l->Draw();
    TLine *ln = new TLine(xLo, 0.026, xHi, 0.026); ln->SetLineStyle(7); ln->SetLineWidth(2); ln->SetLineColor(kGray + 1); ln->Draw();
    TGraphErrors *a = gCM[c], *b = gSE[c];
    a->SetMarkerStyle(markFilledCircle); a->SetMarkerSize(1.8); a->SetMarkerColor(TColor::GetColor(hexData)); a->SetLineColor(TColor::GetColor(hexData)); a->SetLineWidth(2);
    b->SetMarkerStyle(markOpenSquare); b->SetMarkerSize(1.8); b->SetMarkerColor(TColor::GetColor(okabeHex[5])); b->SetLineColor(TColor::GetColor(okabeHex[5])); b->SetLineWidth(2);
    b->Draw("P same"); a->Draw("P same");
    if(ix == 0){ legA = a; legB = b; legL = ln; }
    g.text(ix, 0, 0.10, lab[c], 0.070);
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.055*g.sizeScale()); t.SetTextAlign(11);
    t.DrawLatex(g.frameLeft(ix) + 0.05, g.frameTop(0) - 0.20, Form("#it{L} = %.4f #pm %.4f", fCMf[c].c, fCMf[c].ec));
    gPad->RedrawAxis();
  }
  g.at(1, 0)->cd();
  TLegend *lg = makeLegend(0.05, 0.50, 0.98, 0.72, 0.050*g.sizeScale());
  lg->AddEntry(legA, "Fake / calo-matched MB", "pe");
  lg->AddEntry(legB, "Fake / same-event CS jets", "pe");
  lg->Draw();
  g.at(2, 0)->cd();
  TLegend *lg2 = makeLegend(0.05, 0.50, 0.98, 0.72, 0.050*g.sizeScale());
  TLine *dum = new TLine(); dum->SetLineColor(TColor::GetColor(hexData)); dum->SetLineWidth(3);
  lg2->AddEntry(dum, "Plateau fit (window)", "l");
  lg2->AddEntry(legL, "Previous 0.026", "l");
  lg2->Draw();
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "Mixed-event estimate / MinBias", 0.060, 0.020, 0.030);
  g.cmsLabel(cv, "Internal", "PbPb #sqrt{#it{s}_{NN}} = 5.02 TeV   forest-CS mixed events, |#it{#eta}^{jet}| < 1.6", 1.4);
  savePdfTight(cv, Form("%s/figures/jetKinematics/fakeJets/fakeLeakage_forestCS_PF.pdf", repo));
}
