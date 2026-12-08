// Z+jet pT balance, pp vs the four PbPb classes (2026-11-18, user): an in-situ
// look at the PbPb jet energy scale against pp, motivated by the inclusive R_Z
// deficit against ATLAS. Reads the maps of `doZJetBalance` (pp_scan.C,
// PbPb_scan.C; definitions in headers/AnalysisSetup/zJetBalance.h):
//   h_zJetXjz_zPt[_C<i>]  x_jZ = pT^jet / pT^Z of the leading back-to-back jet
//                         (|dphi| > 7 pi / 8, pT > jetPtCut = 20 GeV) x Z pT
//   h_zPt_zJet[_C<i>]     every Z candidate (70-110 GeV), the per-Z normalization
//
// Figure 1: 1/N_Z dN/dx_jZ for Z pT > zPtMin, PbPb class against pp, 1x4 row
//           peripheral to central, PbPb / pp below. Per Z, so the integral is
//           the fraction of Z with such a jet (R_jZ).
// Figure 2: <x_jZ> for x_jZ > xCut per class against pp, and PbPb / pp.
//
// x_jZ is truncated at jetPtCut / pT^Z (0.33 at 60 GeV): xCut must be >= 20 /
// zPtMin so every Z pT bin is read above its threshold. x_jZ in PbPb is lowered
// by quenching as well as by a scale offset (the two are degenerate here), and
// in central PbPb a combinatorial jet can take the leading back-to-back slot at
// low x_jZ (no mixed-event subtraction, unlike CMS PRL 119 (2017) 082301); a
// higher xCut suppresses it.
//
// Run from this directory:
//   root -l -b -q 'plotZJetBalance_ppVsPbPb.C'            (xCut 0.4)
//   root -l -b -q 'plotZJetBalance_ppVsPbPb.C(0.7)'
// Figures: figures/zJetBalance/xjZ_ppVsPbPb_ZpT<zPtMin>[_xCut<c>].pdf

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"
#include "TGaxis.h"
#include "TSystem.h"
#include <vector>

#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

namespace zjp {
const char *ppFile   = "../../../rootFiles/scanningOuput/pp/pp_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-11-19.root";
const char *pbFile   = "../../../rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-11-19_ultraFineCentBins.root";
const char *outDir   = "../../../figures/zJetBalance";
const double jetPtCut = 20.;
// display binning of x_jZ: the maps have 0.02 bins
const double xBinW = 0.2;          // display bins above xCut (multiples of the maps' 0.02)
const double xDrawMax = 2.0;
// peripheral to central
const int clsOrder[NCoarse] = {3, 2, 1, 0};

// x_jZ projection for Z pT in [lo, hi), and the Z count there
TH1D* projX(TH2D *h, double lo, double hi, const char *name){
  int j1 = h->GetYaxis()->FindBin(lo + 1e-6), j2 = h->GetYaxis()->FindBin(hi - 1e-6);
  TH1D *p = h->ProjectionX(name, j1, j2); p->SetDirectory(nullptr); return p;
}
double zCount(TH1D *z, double lo, double hi){
  return z->Integral(z->FindBin(lo + 1e-6), z->FindBin(hi - 1e-6));
}
// mean of x_jZ above xCut and its error (weighted, from the bin contents)
void meanAbove(TH1D *p, double xCut, double &mu, double &err, double &n){
  double sw = 0, swx = 0, swx2 = 0, sw2 = 0;
  for(int b = p->FindBin(xCut + 1e-6); b <= p->GetNbinsX(); b++){
    double w = p->GetBinContent(b), x = p->GetBinCenter(b);
    sw += w; swx += w*x; swx2 += w*x*x; sw2 += pow(p->GetBinError(b), 2);
  }
  n = sw; mu = sw > 0 ? swx/sw : 0;
  double var = sw > 0 ? swx2/sw - mu*mu : 0, neff = sw2 > 0 ? sw*sw/sw2 : 0;
  err = neff > 1 ? sqrt(var/neff) : 0;
}
}

void plotZJetBalance_ppVsPbPb(double xCut = 0.4, double zPtMin = 60., double zPtMax = 500.){
  using namespace zjp;
  initPlotStyle();
  if(xCut < jetPtCut/zPtMin - 1e-9){ printf("ERROR: xCut %.3f below the jet-threshold truncation %.3f at Z pT %.0f\n", xCut, jetPtCut/zPtMin, zPtMin); return; }
  TFile *fpp = TFile::Open(ppFile), *fpb = TFile::Open(pbFile);
  if(!fpp || !fpb){ printf("ERROR: input missing\n"); return; }
  gSystem->mkdir(outDir, true);
  TString sfx = Form("_ZpT%.0f%s", zPtMin, fabs(xCut - 0.4) > 1e-6 ? Form("_xCut%s", TString::Format("%.1f", xCut).ReplaceAll(".", "p").Data()) : "");

  TH2D *hpp = nullptr; TH1D *zpp = nullptr;
  fpp->GetObject("h_zJetXjz_zPt", hpp); fpp->GetObject("h_zPt_zJet", zpp);
  if(!hpp || !zpp){ printf("ERROR: pp file has no Z+jet maps (scan without doZJetBalance?)\n"); return; }
  TH2D *hpb[NCoarse]; TH1D *zpb[NCoarse];
  for(int c = 0; c < NCoarse; c++){
    hpb[c] = coarseSum2(fpb, "h_zJetXjz_zPt", c, "xjz");
    zpb[c] = coarseSum1(fpb, "h_zPt_zJet", c, "zpt");
    if(!hpb[c] || !zpb[c]){ printf("ERROR: PbPb class %s maps missing\n", coarseLabel[c]); return; }
  }

  // ---- numbers
  double muPP, erPP, nPP; TH1D *ppX = projX(hpp, zPtMin, zPtMax, "ppX");
  meanAbove(ppX, xCut, muPP, erPP, nPP);
  const double nzPP = zCount(zpp, zPtMin, zPtMax);
  double mu[NCoarse], er[NCoarse], nj[NCoarse], nz[NCoarse]; TH1D *pbX[NCoarse];
  printf("\nZ pT %.0f-%.0f GeV, x_jZ > %.2f\n  system   N_Z     N_Zjet(x>cut)  R_jZ   <x_jZ>          PbPb / pp\n", zPtMin, zPtMax, xCut);
  printf("  %-7s %7.1f %8.1f      %.3f  %.3f +- %.3f\n", "pp", nzPP, nPP, nPP/nzPP, muPP, erPP);
  for(int k = 0; k < NCoarse; k++){
    int c = clsOrder[k];
    pbX[c] = projX(hpb[c], zPtMin, zPtMax, Form("pbX%d", c));
    meanAbove(pbX[c], xCut, mu[c], er[c], nj[c]); nz[c] = zCount(zpb[c], zPtMin, zPtMax);
    double r = muPP > 0 ? mu[c]/muPP : 0, re = r*sqrt(pow(er[c]/mu[c], 2) + pow(erPP/muPP, 2));
    printf("  %-7s %7.1f %8.1f      %.3f  %.3f +- %.3f  %.3f +- %.3f\n", coarseLabel[c], nz[c], nj[c], nj[c]/nz[c], mu[c], er[c], r, re);
  }

  // ---- figure 1: distributions, 1x4 row with ratio row
  auto perZ = [&](TH1D *p, double nZ, const char *name){
    // edges start AT xCut, so no displayed bin straddles the cut (every edge is on the 0.02 grid)
    std::vector<double> e = {0., xCut};
    while(e.back() + xBinW < xDrawMax + 1e-6) e.push_back(e.back() + xBinW);
    e.push_back(2.5);
    TH1D *r = (TH1D*) p->Rebin(e.size() - 1, name, e.data()); r->SetDirectory(nullptr);
    r->SetBinContent(1, 0); r->SetBinError(1, 0);   // below xCut: truncated by the jet threshold, not drawn
    r->Scale(1./nZ, "width"); return r;
  };
  TH1D *dPP = perZ(ppX, nzPP, "dPP");
  TCanvas *cv = new TCanvas("cv", "", 1700, 850);
  GridPads g = makeGridPads(cv, 4, 2, 0.075, 0.015, 0.14, 0.09);
  // the ratio row is shorter: resize the pads by hand
  const double split = 0.36;   // fraction of the inner height for the ratio row
  for(int ix = 0; ix < 4; ix++){
    TPad *pt = g.at(ix, 0), *pb = g.at(ix, 1);
    double yS = g.bm + (1. - g.bm - g.tm)*split;
    pt->SetPad(pt->GetXlowNDC(), yS, pt->GetXlowNDC() + pt->GetWNDC(), 1.);
    pt->SetTopMargin(g.tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetPad(pb->GetXlowNDC(), 0., pb->GetXlowNDC() + pb->GetWNDC(), yS);
    pb->SetBottomMargin(g.bm/yS); pb->SetTopMargin(0.);
  }
  double yMax = 0;
  for(int b = 1; b <= dPP->GetNbinsX(); b++) yMax = TMath::Max(yMax, dPP->GetBinContent(b) + dPP->GetBinError(b));
  TH1D *dPb[NCoarse], *rat[NCoarse];
  for(int c = 0; c < NCoarse; c++){
    dPb[c] = perZ(pbX[c], nz[c], Form("dPb%d", c));
    for(int b = 1; b <= dPb[c]->GetNbinsX(); b++) yMax = TMath::Max(yMax, dPb[c]->GetBinContent(b) + dPb[c]->GetBinError(b));
  }
  yMax *= 2.6;   // room for the text above the points
  for(int k = 0; k < NCoarse; k++){
    int c = clsOrder[k];
    g.at(k, 0)->cd();
    TH1F *fr = gPad->DrawFrame(0., 0., xDrawMax, yMax); g.styleFrame(fr, k, 0, 0.065);
    fr->GetXaxis()->SetLabelSize(0.);
    TH1D *a = (TH1D*) dPP->Clone(Form("dPPc%d", c));
    a->SetFillColorAlpha(TColor::GetColor("#999999"), 0.45); a->SetLineColor(TColor::GetColor("#666666")); a->SetMarkerSize(0); a->SetLineWidth(2);
    a->GetXaxis()->SetRangeUser(xCut, xDrawMax); a->Draw("E2 same");
    TH1D *aL = (TH1D*) a->Clone(Form("dPPl%d", c)); aL->SetFillStyle(0); aL->Draw("hist same");
    styleH(dPb[c], hexData, markFilledCircle, 1.6); dPb[c]->SetLineWidth(3);
    dPb[c]->GetXaxis()->SetRangeUser(xCut, xDrawMax); dPb[c]->Draw("E1 X0 same");
    g.text(k, 0, 0.11, Form("PbPb %s", coarseLabel[c]), 0.075, 62);
    g.text(k, 0, 0.21, Form("#LT#it{x}_{jZ}#GT = %.2f #pm %.2f", mu[c], er[c]), 0.062);
    g.text(k, 0, 0.30, Form("pp: %.3f #pm %.3f", muPP, erPP), 0.062);
    g.text(k, 0, 0.39, Form("%.0f Z+jet / %.0f Z", nj[c], nz[c]), 0.062);
    if(k == 3){
      TLegend *l = makeLegend(0.66, 0.44, 0.97, 0.62, 0.062*g.sizeScale());
      l->AddEntry(dPb[c], "PbPb", "pe"); l->AddEntry(a, "pp", "fl"); l->Draw();
    }
    if(k == 1) g.text(k, 0, 0.48, "#it{p}_{T}^{jet} > 20 GeV, |#eta^{jet}| < 1.6", 0.058);
    if(k == 2) g.text(k, 0, 0.48, Form("#it{p}_{T}^{Z} > %.0f GeV, #Delta#phi_{jZ} > 7#pi/8", zPtMin), 0.058);
    g.at(k, 1)->cd();
    TH1F *fr2 = gPad->DrawFrame(0., 0., xDrawMax, 2.2); g.styleFrame(fr2, k, 1, 0.065*(1. - split)/split);
    fr2->GetYaxis()->SetNdivisions(503);
    if(k < 3) fr2->GetXaxis()->ChangeLabel(-1, -1, 0.);
    rat[c] = (TH1D*) dPb[c]->Clone(Form("rat%d", c)); rat[c]->Reset();
    for(int b = 1; b <= rat[c]->GetNbinsX(); b++){
      double d = dPP->GetBinContent(b), n = dPb[c]->GetBinContent(b);
      if(d <= 0 || n <= 0 || rat[c]->GetXaxis()->GetBinLowEdge(b) < xCut - 1e-6){ rat[c]->SetBinContent(b, -99); continue; }   // undefined: not drawn
      rat[c]->SetBinContent(b, n/d); rat[c]->SetBinError(b, n/d*sqrt(pow(dPb[c]->GetBinError(b)/n, 2) + pow(dPP->GetBinError(b)/d, 2)));
    }
    TLine l1; l1.SetLineStyle(2); l1.SetLineWidth(2); l1.DrawLine(0., 1., xDrawMax, 1.);
    rat[c]->Draw("E1 X0 same");
  }
  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.050); t.SetTextAlign(21);
  t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.02, "#it{x}_{jZ} = #it{p}_{T}^{jet} / #it{p}_{T}^{Z}");
  t.SetTextAngle(90); t.SetTextSize(0.046);
  const double yS = g.bm + (1. - g.bm - g.tm)*split;
  t.DrawLatex(0.022, yS + (1. - g.tm - yS)/2., "1/#it{N}_{Z} d#it{N}_{jZ}/d#it{x}_{jZ}");
  t.DrawLatex(0.022, g.bm + (yS - g.bm)/2., "PbPb / pp");
  g.cmsLabel(cv, "Internal", "PbPb 1.7 nb^{-1}, pp 300 pb^{-1} (5.02 TeV)", 1.25);
  savePdfTight(cv, Form("%s/xjZ_ppVsPbPb%s.pdf", outDir, sfx.Data()));

  // ---- figure 2: <x_jZ> per class against pp
  TCanvas *c2 = new TCanvas("c2", "", 800, 800);
  TPad *pt = new TPad("pt", "", 0, 0.34, 1, 1), *pb = new TPad("pb", "", 0, 0, 1, 0.34);
  pt->SetBottomMargin(0.); pt->SetTopMargin(0.08); pt->SetLeftMargin(0.16); pt->SetRightMargin(0.04);
  pb->SetTopMargin(0.); pb->SetBottomMargin(0.30); pb->SetLeftMargin(0.16); pb->SetRightMargin(0.04);
  pt->SetTicks(1, 1); pb->SetTicks(1, 1); pt->Draw(); pb->Draw();
  TH1D *hm = new TH1D("hm", "", NCoarse, 0, NCoarse), *hr = new TH1D("hr", "", NCoarse, 0, NCoarse);
  for(int k = 0; k < NCoarse; k++){
    int c = clsOrder[k];
    hm->SetBinContent(k + 1, mu[c]); hm->SetBinError(k + 1, er[c]);
    double r = mu[c]/muPP; hr->SetBinContent(k + 1, r); hr->SetBinError(k + 1, r*sqrt(pow(er[c]/mu[c], 2) + pow(erPP/muPP, 2)));
    hr->GetXaxis()->SetBinLabel(k + 1, coarseLabel[c]);
  }
  const double lo = 0.62, hi = 1.18;
  pt->cd();
  TH1F *f2 = gPad->DrawFrame(0, lo, NCoarse, hi);
  f2->GetYaxis()->SetTitle(Form("#LT#it{x}_{jZ}#GT  (#it{x}_{jZ} > %.2g)", xCut)); f2->GetYaxis()->SetTitleSize(0.060); f2->GetYaxis()->SetLabelSize(0.052); f2->GetYaxis()->SetTitleOffset(1.20);
  f2->GetXaxis()->SetLabelSize(0); f2->GetXaxis()->SetNdivisions(NCoarse, false);
  TBox bx(0, muPP - erPP, NCoarse, muPP + erPP); bx.SetFillColorAlpha(TColor::GetColor("#999999"), 0.5); bx.Draw();
  TLine lpp; lpp.SetLineColor(TColor::GetColor("#666666")); lpp.SetLineWidth(3); lpp.DrawLine(0, muPP, NCoarse, muPP);
  styleH(hm, hexData, markFilledCircle, 2.0); hm->SetLineWidth(3); hm->Draw("E1 X0 same");
  TLegend *l2 = makeLegend(0.66, 0.62, 0.94, 0.77, 0.050);
  l2->AddEntry(hm, "PbPb", "pe"); l2->AddEntry(&bx, "pp", "f"); l2->Draw();
  TLatex t2; t2.SetNDC(); t2.SetTextFont(42); t2.SetTextSize(0.045);
  t2.DrawLatex(0.20, 0.84, "#it{p}_{T}^{jet} > 20 GeV, |#eta^{jet}| < 1.6");
  t2.DrawLatex(0.20, 0.77, Form("#it{p}_{T}^{Z} > %.0f GeV, #Delta#phi_{jZ} > 7#pi/8", zPtMin));
  t2.SetTextFont(61); t2.SetTextSize(0.060); t2.DrawLatex(0.16, 0.935, "CMS");
  t2.SetTextFont(52); t2.SetTextSize(0.046); t2.DrawLatex(0.29, 0.935, "Internal");
  t2.SetTextFont(42); t2.SetTextSize(0.042); t2.SetTextAlign(31); t2.DrawLatex(0.96, 0.935, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  pb->cd();
  hr->SetStats(0); hr->SetMinimum(0.6); hr->SetMaximum(1.25);
  styleH(hr, hexData, markFilledCircle, 2.0); hr->SetLineWidth(3);
  hr->GetYaxis()->SetTitle("PbPb / pp"); hr->GetYaxis()->SetTitleSize(0.11); hr->GetYaxis()->SetTitleOffset(0.62); hr->GetYaxis()->SetLabelSize(0.10); hr->GetYaxis()->SetNdivisions(505);
  hr->GetXaxis()->SetLabelSize(0.14); hr->GetXaxis()->SetLabelOffset(0.02);
  hr->Draw("E1 X0");
  TLine l3; l3.SetLineStyle(2); l3.SetLineWidth(2); l3.DrawLine(0, 1, NCoarse, 1);
  savePdfTight(c2, Form("%s/xjZMean_ppVsPbPb%s.pdf", outDir, sfx.Data()));
}
