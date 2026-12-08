// <Ncoll> extracted from the Z yield, against the Glauber <Ncoll>.
//
// Per-event Z yield scales with <Ncoll> relative to pp, so
//
//   <Ncoll> = [ N_Z^PbPb / N_MB(class) ] / [ N_Z^pp / N_inel,pp ]
//   N_MB(class) = L_PbPb * sigma_PbPb * (class fraction of 0-100%)
//   N_inel,pp   = L_pp   * sigma_inel,pp
//
// N_Z is the 75-105 GeV dimuon count divided by the per-class muon
// reconstruction efficiency squared (values from calculateJetsPerZ.cc).
//
// Drawn: 5% slices (ultraFine centrality, C1-C16 = hiBin 0-10 ... 150-160) and
// the four coarse classes formed by summing the same slices. The error bars are
// the PbPb Z statistical error, 1/sqrt(N_Z), the only statistic in the
// extraction; it falls as slices are merged. The pp Z statistical error (0.3%) is
// common to every point and not drawn. Grey boxes are the Glauber uncertainty.
//
// sigma_PbPb = 7.644 +- 0.008 b and sigma_inel,pp = 68.6 +- 0.5 (sys) +- 1.6 (lumi)
// mb (CMS) are user-supplied. Both set the overall scale of every point; their
// uncertainties (0.1%, and 0.7% sys / 2.3% lumi) are not propagated.
//
// Usage: root -l -b -q plotNcollFromNZ.C

#include "TFile.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TBox.h"
#include "TLegend.h"
#include "TSystem.h"
#include <vector>
#include <cmath>
#include <cstdio>

#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"

// ----------------------------------------------------------------- inputs ---
const char *fPbPb = "../../../rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
const char *fpp   = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-5-4.root";

const double lumiPbPb = 1689e6;      // b^-1  (1689 ub^-1)
const double lumiPP   = 299.49e12;   // b^-1  (299.49 pb^-1, ppCrossSectionCalculation.C)
const double sigmaPbPb = 7.644;      // b, +- 0.008 (0.1%, not propagated)
const double sigmaInelPP = 0.0686;   // b, +- 0.5 (sys) +- 1.6 (lumi) mb (CMS), not propagated

const double muEffPP = 0.9708;
// per 5% slice C1..C16: 0-10, 10-30, 30-50, 50-80 coarse classes
const double muEffSlice[16] = {0.8627, 0.8627, 0.9069, 0.9069, 0.9069, 0.9069,
                               0.9856, 0.9856, 0.9856, 0.9856,
                               0.9778, 0.9778, 0.9778, 0.9778, 0.9778, 0.9778};

// Glauber <Ncoll> and uncertainty, 5% slices 0-5 ... 75-80
const double gNc[16]  = {1737., 1379., 1090., 856.1, 670.3, 519.1, 396.4, 296.4,
                         218.2, 157.2, 110.5, 75.57, 50.49, 32.70, 20.50, 12.52};
const double gErr[16] = {32., 27., 22., 18.8, 15.9, 13.8, 11.7, 9.8,
                         8.0, 6.5, 5.1, 4.07, 2.69, 1.83, 1.12, 0.57};

// coarse classes: first slice, last slice (inclusive), Glauber
const int    cLo[4] = {0, 2, 6, 10}, cHi[4] = {1, 5, 9, 15};
const double cNc[4]  = {1558., 783.9, 267.0, 50.37};
const double cErr[4] = {28., 17.4, 8.9, 2.52};

double zCount(TH1D *h){ return h->Integral(h->FindBin(75), h->FindBin(105 - 1e-6)); }

void plotNcollFromNZ()
{
  initPlotStyle();
  gSystem->mkdir("../../../figures/glauber", true);

  TFile *fa = TFile::Open(fPbPb), *fp = TFile::Open(fpp);
  if(!fa || fa->IsZombie() || !fp || fp->IsZombie()){ printf("cannot open input\n"); return; }
  TH1D *hpp = (TH1D*) fp->Get("h_dimuonMass");
  const double nzPP = zCount(hpp);
  const double nInelPP = lumiPP * sigmaInelPP;
  const double nzPPcorr = nzPP / (muEffPP*muEffPP);

  double nz[16], nzCorr[16];
  for(int s = 0; s < 16; s++){
    TH1D *h = (TH1D*) fa->Get(Form("h_dimuonMass_C%d", s+1));
    nz[s] = zCount(h);
    nzCorr[s] = nz[s] / (muEffSlice[s]*muEffSlice[s]);
  }
  auto ncoll = [&](double nzc, double fracOf100){
    return (nzc / (lumiPbPb*sigmaPbPb*fracOf100)) / (nzPPcorr / nInelPP);
  };

  // ---- fine slices
  const int nF = 16;
  std::vector<double> xF, exF, yF, eyF, rF, erF;
  for(int s = 0; s < nF; s++){
    double v = ncoll(nzCorr[s], 0.05);
    xF.push_back(5.*s + 2.5); exF.push_back(0.);
    yF.push_back(v); eyF.push_back(v/sqrt(nz[s]));
    rF.push_back(v/gNc[s]); erF.push_back(v/sqrt(nz[s])/gNc[s]);
  }
  // ---- coarse classes: sum the same slices
  std::vector<double> xC, exC, yC, eyC, rC, erC;
  for(int c = 0; c < 4; c++){
    double nzr = 0, nzc = 0, frac = 0;
    for(int s = cLo[c]; s <= cHi[c]; s++){ nzr += nz[s]; nzc += nzCorr[s]; frac += 0.05; }
    double v = ncoll(nzc, frac);
    xC.push_back(5.*(cLo[c] + cHi[c] + 1)/2.); exC.push_back(2.5*(cHi[c] - cLo[c] + 1));
    yC.push_back(v); eyC.push_back(v/sqrt(nzr));
    rC.push_back(v/cNc[c]); erC.push_back(v/sqrt(nzr)/cNc[c]);
    printf("%2d-%2d%%  N_Z=%7.1f  Ncoll=%7.1f +- %5.1f (%.1f%%)  Glauber %7.1f +- %5.1f (%.1f%%)  ratio %.3f\n",
           5*cLo[c], 5*(cHi[c]+1), nzr, v, eyC.back(), 100./sqrt(nzr), cNc[c], cErr[c], 100*cErr[c]/cNc[c], rC.back());
  }
  for(int s = 0; s < nF; s++)
    printf("%2d-%2d%%  N_Z=%7.1f  Ncoll=%7.1f +- %5.1f (%.1f%%)  Glauber %7.1f +- %5.1f (%.1f%%)  ratio %.3f\n",
           5*s, 5*s+5, nz[s], yF[s], eyF[s], 100./sqrt(nz[s]), gNc[s], gErr[s], 100*gErr[s]/gNc[s], rF[s]);

  auto mk = [](std::vector<double> &x, std::vector<double> &ex, std::vector<double> &y,
               std::vector<double> &ey, const char *hex, int mark, double size){
    TGraphErrors *g = new TGraphErrors(x.size(), x.data(), y.data(), ex.data(), ey.data());
    int c = TColor::GetColor(hex);
    g->SetMarkerStyle(mark); g->SetMarkerSize(size); g->SetMarkerColor(c);
    g->SetLineColor(c); g->SetLineWidth(2);
    return g;
  };

  TCanvas *cv = new TCanvas("cvNcoll", "", 800, 900);
  TPad *top, *bot; splitPads(top, bot, 0.45, 0.15);

  // ---- top: absolute <Ncoll>. Log y only because the values span two orders.
  top->cd(); top->SetLogy();
  TH1D *fr = new TH1D("frTop", "", 1, 0, 80);
  fr->SetMinimum(5); fr->SetMaximum(4000);
  fr->GetYaxis()->SetTitle("#LT N_{coll} #GT");
  fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.1);
  fr->GetYaxis()->SetLabelSize(0.05); fr->GetXaxis()->SetLabelSize(0);
  fr->Draw("AXIS");
  for(int s = 0; s < nF; s++){
    TBox *b = new TBox(5.*s+0.4, gNc[s]-gErr[s], 5.*s+4.6, gNc[s]+gErr[s]);
    b->SetFillColorAlpha(TColor::GetColor(hexMC), 0.35); b->SetLineColor(TColor::GetColor(hexMC));
    b->Draw();
  }
  TGraphErrors *gF = mk(xF, exF, yF, eyF, hexData, markFilledCircle, 1.1);
  TGraphErrors *gC = mk(xC, exC, yC, eyC, hexCorrected, markFilledSquare, 1.3);
  gF->Draw("PZ same"); gC->Draw("PZ same");
  TH1D *lb = new TH1D("lb","",1,0,1); lb->SetFillColorAlpha(TColor::GetColor(hexMC),0.35);
  lb->SetLineColor(TColor::GetColor(hexMC));
  TLegend *lg = makeLegend(0.52, 0.60, 0.92, 0.84, 0.045);
  lg->AddEntry(gF, "From N_{Z}, 5% slices", "pe");
  lg->AddEntry(gC, "From N_{Z}, coarse classes", "pe");
  lg->AddEntry(lb, "Glauber, total uncertainty", "f");
  lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextSize(0.05);
  la.DrawLatex(0.17, 0.935, "#font[62]{CMS}#scale[0.8]{#font[52]{ Preliminary}}");
  la.SetTextSize(0.038); la.SetTextAlign(31);
  la.DrawLatex(0.92, 0.935, "PbPb 1.689 nb^{-1}, pp 299.5 pb^{-1} (5.02 TeV)");

  // how the points are obtained. The lower left of the top pad is empty.
  TLatex eq; eq.SetNDC(); eq.SetTextSize(0.04);
  eq.DrawLatex(0.19, 0.30, "#LT N_{coll} #GT = #frac{ N_{Z}^{PbPb} / (#varepsilon_{#mu#mu}^{PbPb} #upoint L_{PbPb} #sigma_{PbPb}) }{ N_{Z}^{pp} / (#varepsilon_{#mu#mu}^{pp} #upoint L_{pp} #sigma_{inel}^{pp}) }");
  eq.SetTextSize(0.03);
  eq.DrawLatex(0.19, 0.19, "#sigma_{PbPb} = 7.644 b, #sigma_{inel}^{pp} = 68.6 mb");

  // ---- bottom: ratio to Glauber
  bot->cd();
  TH1D *fb = new TH1D("frBot", "", 1, 0, 80);
  fb->SetMinimum(0.6); fb->SetMaximum(1.2);
  styleRatioAxes(fb, "Centrality (%)", "Extracted / Glauber");
  fb->Draw("AXIS");
  for(int s = 0; s < nF; s++){
    double rel = gErr[s]/gNc[s];
    TBox *b = new TBox(5.*s+0.4, 1-rel, 5.*s+4.6, 1+rel);
    b->SetFillColorAlpha(TColor::GetColor(hexMC), 0.35); b->SetLineColor(TColor::GetColor(hexMC));
    b->Draw();
  }
  unityLine(0, 80)->Draw();
  TGraphErrors *rgF = mk(xF, exF, rF, erF, hexData, markFilledCircle, 1.1);
  TGraphErrors *rgC = mk(xC, exC, rC, erC, hexCorrected, markFilledSquare, 1.3);
  rgF->Draw("PZ same"); rgC->Draw("PZ same");

  cv->SaveAs("../../../figures/glauber/NcollFromNZ_vs_glauber.pdf");
}
