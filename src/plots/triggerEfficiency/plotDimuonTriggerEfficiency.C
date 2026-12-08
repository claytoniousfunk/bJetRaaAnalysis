// Dimuon trigger efficiency for Z -> mu mu counting,
//
//   eps_HLT(pT1, pT2) = 1 - [1 - eps(pT1)] [1 - eps(pT2)],
//
// the probability that at least one of the two muons fires HLT_HIL3Mu12. This
// is what the scans divide each Z candidate pair by (PbPb_scan.C, pp_scan.C).
// It is built from the single-muon efficiency eps(pT) in two independent ways:
//
//   fit       the fitted curves the scans actually apply
//               PbPb: headers/fitParameters/HLTFitParams_PbPb_MinBias.h
//               pp:   headers/fitParameters/HLTFitParams_pp.h (HighEGJet + Jet60)
//   measured  eps(pT) counted directly in the unbiased samples (h_muTrigEff
//             pass/all, |eta| < 2.0, prescale-1 events, other-muon veto)
//               PbPb: HIMinimumBias0 Parts 1-4, merged into nominal classes
//               pp:   HIZeroBias1, 2026-09-21 scan
//             with binomial errors propagated through the product.
//
// Per sample (pp, PbPb 0-10/10-30/30-50/50-80%, and 0-80%) three figures:
//   _map       eps_HLT over the (pT1, pT2) plane from the fit       -- inclusive view
//   _map_logxy the same with logarithmic pT axes
//   _ranges    4 x 4 matrix of pT-range combinations, measured, values printed
//   _slices    eps_HLT vs pT1 in four pT2 ranges: measured points and fit curves
//
// eps_HLT is symmetric in the two muons; the maps show the full plane.
//
// Usage: root -l -b -q plotDimuonTriggerEfficiency.C

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <string>
#include <cmath>
#include <cstdio>
#include "../../../headers/plotting/plotStyle.h"

namespace dm {

const char *outDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/triggerEfficiency/dimuon/";
const char *filePbPb = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/triggerEfficiency/PbPb_MinBias_Parts1-4_muTrigEff_nominalCentBins_2026-9-21.root";
const char *filePP   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-21.root";

const double etaMax = 2.0;
// pT-range combinations for the matrix and the slices
const std::vector<double> rangeEdges = {15, 20, 30, 50, 100};
// fine pT1 binning for the measured points in the slice plots
const std::vector<double> ptEdges = {15, 17.5, 20, 25, 30, 40, 50, 70, 100};

// fit parameters (a, b, k) of f = a - (a - b) exp(-k pT), copied from the
// headers the scans include; see the header comment for which file is which
struct Fit { double a, b, k; };
const Fit fitPP = {0.956957, 1.16729e-08, 0.306607};       // HLTFitParams_pp.h
// PbPb fits are read from HLTFitParams_PbPb_MinBias.h at run time (readPbPbFit);
// there is no 0-80% fit, so that sample is shown from the measured eps only

double effFit(const Fit &f, double pt) { return f.a - (f.a - f.b) * std::exp(-f.k * pt); }
double pairEff(double e1, double e2) { return 1. - (1. - e1) * (1. - e2); }

// measured single-muon efficiency and error in [lo, hi), projected over |eta| < etaMax
void measEff(TH2D *pass, TH2D *all, double lo, double hi, double &e, double &de)
{
  int x1 = all->GetXaxis()->FindBin(lo + 1e-6), x2 = all->GetXaxis()->FindBin(hi - 1e-6);
  int y1 = all->GetYaxis()->FindBin(-etaMax + 1e-6), y2 = all->GetYaxis()->FindBin(etaMax - 1e-6);
  double N = all->Integral(x1, x2, y1, y2), k = pass->Integral(x1, x2, y1, y2);
  e  = N > 0 ? k / N : 0;
  de = N > 0 ? std::sqrt(std::max(e * (1 - e), 1. / N) / N) : 0;   // floor avoids 0 error at e = 1
}

// read (a, b, k) for class c from HLTFitParams_PbPb_MinBias.h so the numbers
// cannot drift from what the scan uses
bool readPbPbFit(int c, Fit &f)
{
  FILE *fp = fopen("/home/clayton/Analysis/code/bJetRaaAnalysis/headers/fitParameters/HLTFitParams_PbPb_MinBias.h", "r");
  if (!fp) return false;
  char line[512]; double v; int got = 0;
  while (fgets(line, sizeof line, fp)) {
    for (int i = 0; i < 3; i++)
      if (sscanf(line, Form(" double HLTFitParam_C%d_%d = %%lf;", c, i), &v) == 1) {
        (i == 0 ? f.a : i == 1 ? f.b : f.k) = v; got++;
      }
  }
  fclose(fp);
  return got == 3;
}

void drawHeader(const char *title, const char *sub, double x = 0.15, double y = 0.955)
{
  TLatex t; t.SetNDC(); t.SetTextFont(42);
  t.SetTextSize(0.040); t.DrawLatex(x, y, title);
  t.SetTextSize(0.030); t.DrawLatex(x, y - 0.04, sub);
}

void doSample(TH2D *pass, TH2D *all, bool haveFit, const Fit &fit, const std::string &tag,
              const char *title, const char *fitSrc, const char *measSrc)
{
  const int nR = rangeEdges.size() - 1;

  // ---- measured single-muon eps in the ranges, and the matrix ----
  std::vector<double> eR(nR), dR(nR);
  for (int i = 0; i < nR; i++) measEff(pass, all, rangeEdges[i], rangeEdges[i + 1], eR[i], dR[i]);

  printf("\n== %s  (single-muon eps measured, |eta| < %.1f)\n", title, etaMax);
  for (int i = 0; i < nR; i++) printf("   eps(%3.0f-%-3.0f) = %.4f +- %.4f\n", rangeEdges[i], rangeEdges[i + 1], eR[i], dR[i]);
  printf("   eps_HLT(pT1, pT2), measured (fit in brackets):\n        ");
  for (int j = 0; j < nR; j++) printf("   %3.0f-%-3.0f        ", rangeEdges[j], rangeEdges[j + 1]);
  printf("\n");

  TH2D hR(Form("hR_%s", tag.c_str()), "", nR, rangeEdges.data(), nR, rangeEdges.data());
  TH2D hRtext(Form("hRt_%s", tag.c_str()), "", nR, rangeEdges.data(), nR, rangeEdges.data());
  for (int i = 0; i < nR; i++) {
    printf("  %3.0f-%-3.0f", rangeEdges[i], rangeEdges[i + 1]);
    for (int j = 0; j < nR; j++) {
      double P = pairEff(eR[i], eR[j]);
      // independent muons: dP/de_i = (1 - e_j); same range still two independent muons
      // + second-order term, which is all that is left when both eps are 1
      double dP = std::sqrt(std::pow((1 - eR[j]) * dR[i], 2) + std::pow((1 - eR[i]) * dR[j], 2) + std::pow(dR[i] * dR[j], 2));
      hR.SetBinContent(i + 1, j + 1, P);
      hR.SetBinError(i + 1, j + 1, dP);
      double Pfit = 0;
      if (haveFit) {   // average of the fitted pair efficiency over the cell
        int n = 0;
        for (double x = rangeEdges[i] + 0.25; x < rangeEdges[i + 1]; x += 0.5)
          for (double y = rangeEdges[j] + 0.25; y < rangeEdges[j + 1]; y += 0.5) { Pfit += pairEff(effFit(fit, x), effFit(fit, y)); n++; }
        Pfit /= n;
      }
      printf("  %.4f+-%.4f (%.4f)", P, dP, Pfit);
    }
    printf("\n");
  }

  double zmin = 1.;
  for (int i = 1; i <= nR; i++) for (int j = 1; j <= nR; j++) zmin = std::min(zmin, hR.GetBinContent(i, j));
  zmin = std::floor((zmin - 0.005) * 100.) / 100.;

  // ---- _ranges: measured matrix with values ----
  {
    TCanvas c("c", "c", 760, 700);
    c.SetLeftMargin(0.20); c.SetRightMargin(0.21); c.SetBottomMargin(0.12); c.SetTopMargin(0.12);
    // equal-size cells, one per pT-range combination, labeled by range
    TH2D hD(Form("hD_%s", tag.c_str()), "", nR, 0, nR, nR, 0, nR);
    for (int i = 1; i <= nR; i++) {
      TString lab = Form("%.0f-%.0f", rangeEdges[i - 1], rangeEdges[i]);
      hD.GetXaxis()->SetBinLabel(i, lab); hD.GetYaxis()->SetBinLabel(i, lab);
      for (int j = 1; j <= nR; j++) hD.SetBinContent(i, j, hR.GetBinContent(i, j));
    }
    hD.SetStats(0); hD.SetMinimum(zmin); hD.SetMaximum(1.0);
    hD.GetXaxis()->SetTitle("#it{p}_{T}^{#mu_{1}} [GeV]"); hD.GetYaxis()->SetTitle("#it{p}_{T}^{#mu_{2}} [GeV]");
    hD.GetXaxis()->SetLabelSize(0.045); hD.GetYaxis()->SetLabelSize(0.045);
    hD.GetXaxis()->SetTitleOffset(1.3); hD.GetYaxis()->SetTitleOffset(2.3);
    hD.GetZaxis()->SetTitle("#varepsilon_{HLT}(#it{p}_{T}^{#mu_{1}}, #it{p}_{T}^{#mu_{2}})");
    hD.GetZaxis()->SetTitleOffset(1.9);
    gStyle->SetPalette(kViridis);
    hD.Draw("colz");
    TLatex t; t.SetTextFont(42); t.SetTextSize(0.034); t.SetTextAlign(22);
    for (int i = 1; i <= nR; i++) for (int j = 1; j <= nR; j++) {
      double x = i - 0.5, y = j - 0.5;
      double v = hR.GetBinContent(i, j);
      t.SetTextColor(v < zmin + 0.6 * (1 - zmin) ? kWhite : kBlack);
      t.DrawLatex(x, y + 0.1, Form("%.3f", v));
      t.DrawLatex(x, y - 0.13, Form("#pm %.3f", hR.GetBinError(i, j)));
    }
    drawHeader(title, Form("measured single-#mu #varepsilon: %s", measSrc), 0.20);
    c.SaveAs(Form("%sdimuonTrigEff_ranges_%s.pdf", outDir, tag.c_str()));
  }

  // ---- _map (linear axes) and _map_logxy: fitted pair efficiency over the plane ----
  // The log-axis version uses log-spaced bins so every cell has the same
  // on-screen size; it stretches the 15-30 GeV corner where eps_HLT varies.
  if (haveFit) for (int logAxes = 0; logAxes <= 1; logAxes++) {
    TCanvas c("c", "c", 760, 700);
    c.SetLeftMargin(0.13); c.SetRightMargin(0.21); c.SetBottomMargin(0.12); c.SetTopMargin(0.12);
    const int nB = 170;
    std::vector<double> e(nB + 1);
    for (int i = 0; i <= nB; i++)
      e[i] = logAxes ? 15. * std::pow(100. / 15., double(i) / nB) : 15. + 85. * double(i) / nB;
    TH2D hM(Form("hM_%s_%d", tag.c_str(), logAxes), "", nB, e.data(), nB, e.data());
    for (int i = 1; i <= nB; i++) for (int j = 1; j <= nB; j++)
      hM.SetBinContent(i, j, pairEff(effFit(fit, hM.GetXaxis()->GetBinCenter(i)), effFit(fit, hM.GetYaxis()->GetBinCenter(j))));
    hM.SetStats(0); hM.SetMinimum(zmin); hM.SetMaximum(1.0);
    hM.GetXaxis()->SetTitle("#it{p}_{T}^{#mu_{1}} [GeV]"); hM.GetYaxis()->SetTitle("#it{p}_{T}^{#mu_{2}} [GeV]");
    hM.GetZaxis()->SetTitle("#varepsilon_{HLT}(#it{p}_{T}^{#mu_{1}}, #it{p}_{T}^{#mu_{2}})");
    hM.GetZaxis()->SetTitleOffset(1.9);
    if (logAxes) {
      c.SetLogx(); c.SetLogy();
      hM.GetXaxis()->SetMoreLogLabels(); hM.GetYaxis()->SetMoreLogLabels();
      hM.GetXaxis()->SetNoExponent();    hM.GetYaxis()->SetNoExponent();
      c.SetLeftMargin(0.15); c.SetBottomMargin(0.13);
      hM.GetYaxis()->SetTitleOffset(1.6); hM.GetXaxis()->SetTitleOffset(1.25);
    }
    gStyle->SetPalette(kViridis);
    hM.Draw("colz");
    // iso-efficiency contours
    TH2D *hC = (TH2D*) hM.Clone(Form("hC_%s_%d", tag.c_str(), logAxes));
    std::vector<double> lev;
    for (double l : {0.95, 0.97, 0.98, 0.99, 0.995, 0.998}) if (l > zmin) lev.push_back(l);
    if (!lev.empty()) {
      hC->SetContour(lev.size(), lev.data());
      hC->SetLineColor(kWhite); hC->SetLineWidth(2); hC->SetLineStyle(2);
      hC->Draw("cont3 same");
      TLatex t; t.SetTextFont(42); t.SetTextSize(0.026); t.SetTextColor(kWhite);
      for (double l : lev) {             // label each contour on the diagonal
        double lo = 15, hi = 100;
        for (int it = 0; it < 40; it++) { double m = 0.5 * (lo + hi); (pairEff(effFit(fit, m), effFit(fit, m)) < l ? lo : hi) = m; }
        double off = logAxes ? lo * 0.04 : 1.;
        if (lo > 16 && lo < 95) t.DrawLatex(lo + off, lo + off, Form("%.3g", l));
      }
    }
    drawHeader(title, Form("from single-#mu fit: %s", fitSrc), 0.13);
    c.SaveAs(Form("%sdimuonTrigEff_map%s_%s.pdf", outDir, logAxes ? "_logxy" : "", tag.c_str()));
    delete hC;
  }

  // ---- _slices: eps_HLT vs pT1 for pT2 ranges ----
  {
    TCanvas c("c", "c", 700, 600);
    c.SetLeftMargin(0.15); c.SetBottomMargin(0.13); c.SetRightMargin(0.04); c.SetTopMargin(0.12);
    double ymin = std::max(0.0, zmin - 0.02);
    TH1D frame("frame", "", 100, 15, 100);
    frame.SetStats(0); frame.SetMinimum(ymin); frame.SetMaximum(1.0 + 0.25 * (1.0 - ymin));
    frame.GetXaxis()->SetTitle("#it{p}_{T}^{#mu_{1}} [GeV]");
    frame.GetYaxis()->SetTitle("#varepsilon_{HLT}(#it{p}_{T}^{#mu_{1}}, #it{p}_{T}^{#mu_{2}})");
    frame.GetXaxis()->SetTitleSize(0.05); frame.GetYaxis()->SetTitleSize(0.05);
    frame.GetXaxis()->SetLabelSize(0.045); frame.GetYaxis()->SetLabelSize(0.045);
    frame.GetYaxis()->SetTitleOffset(1.45);
    frame.Draw("axis");
    TLine l; l.SetLineStyle(3); l.DrawLine(15, 1, 100, 1);

    const char *hex[4] = {okabeHex[6], okabeHex[5], okabeHex[3], okabeHex[0]};
    const int mark[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
    TLegend *leg = makeLegend(0.52, 0.17, 0.93, 0.37, 0.034);
    std::vector<TGraphErrors*> keep;
    for (int s = 0; s < nR; s++) {
      int col = TColor::GetColor(hex[s]);
      double e2 = eR[s], d2 = dR[s];
      TGraphErrors *g = new TGraphErrors();
      for (size_t b = 0; b + 1 < ptEdges.size(); b++) {
        double e1, d1; measEff(pass, all, ptEdges[b], ptEdges[b + 1], e1, d1);
        double P = pairEff(e1, e2), dP = std::sqrt(std::pow((1 - e2) * d1, 2) + std::pow((1 - e1) * d2, 2) + std::pow(d1 * d2, 2));
        double off = (s - 1.5) * 0.12 * (ptEdges[b + 1] - ptEdges[b]) / 2;   // spread overlapping points
        int p = g->GetN();
        g->SetPoint(p, 0.5 * (ptEdges[b] + ptEdges[b + 1]) + off, P);
        g->SetPointError(p, 0, dP);
      }
      g->SetMarkerStyle(mark[s]); g->SetMarkerSize(1.1); g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(2);
      g->Draw("P same");
      keep.push_back(g);
      if (haveFit) {   // fit, averaged over pT2 across the slice
        TGraphErrors *gf = new TGraphErrors();
        for (double x = 15; x <= 100; x += 0.5) {
          double P = 0; int n = 0;
          for (double y = rangeEdges[s] + 0.25; y < rangeEdges[s + 1]; y += 0.5) { P += pairEff(effFit(fit, x), effFit(fit, y)); n++; }
          gf->SetPoint(gf->GetN(), x, P / n);
        }
        gf->SetLineColor(col); gf->SetLineWidth(2); gf->SetLineStyle(1);
        gf->Draw("L same");
        keep.push_back(gf);
      }
      leg->AddEntry(g, Form("%.0f < #it{p}_{T}^{#mu_{2}} < %.0f GeV", rangeEdges[s], rangeEdges[s + 1]), "p");
    }
    leg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.030);
    t.DrawLatex(0.53, 0.44, "points: measured");
    if (haveFit) t.DrawLatex(0.53, 0.40, "lines: from single-#mu fit");
    drawHeader(title, Form("measured: %s;  fit: %s", measSrc, haveFit ? fitSrc : "none"));
    c.SaveAs(Form("%sdimuonTrigEff_slices_%s.pdf", outDir, tag.c_str()));
    for (auto *g : keep) delete g;
  }
}

} // namespace dm

void plotDimuonTriggerEfficiency()
{
  using namespace dm;
  initPlotStyle();
  gSystem->mkdir(outDir, true);

  // pp
  TFile *fpp = TFile::Open(filePP);
  doSample((TH2D*) fpp->Get("h_muTrigEff_pass"), (TH2D*) fpp->Get("h_muTrigEff_all"), true, fitPP, "pp",
           "pp, HLT_HIL3Mu12 (either muon)", "HighEGJet+Jet60", "HIZeroBias1");

  // PbPb, per class and 0-80%
  TFile *fAA = TFile::Open(filePbPb);
  const char *cl[5] = {"0-80%", "0-10%", "10-30%", "30-50%", "50-80%"};
  for (int c = 0; c < 5; c++) {
    Fit f = {0, 0, 0};
    bool haveFit = c > 0 && readPbPbFit(c, f);
    if (c > 0 && !haveFit) printf("could not read fit for C%d\n", c);
    doSample((TH2D*) fAA->Get(Form("h_muTrigEff_pass_C%d", c)), (TH2D*) fAA->Get(Form("h_muTrigEff_all_C%d", c)),
             haveFit, f, Form("PbPb_C%d", c), Form("PbPb %s, HLT_HIL3Mu12 (either muon)", cl[c]),
             "HIMinimumBias0 Parts 1-4", "HIMinimumBias0 Parts 1-4");
  }
}
