// <Ncoll> extracted from OUR Z yields, against the Glauber <Ncoll>: the
// talk version of plotNcollFromNZ.C (2026-10-09), CMS publication style, two
// panels sharing their border, and the N_Z systematics drawn.
//
//   <Ncoll> = [ N_Z^PbPb / (eps^2 L_PbPb sigma_PbPb f_c) ] / [ N_Z^pp / (eps^2 L_pp sigma_inel,pp) ]
//
// No Glauber input anywhere in the extraction; the Glauber values are the
// comparison. Points: the four coarse classes (stat. bars, syst. boxes); the
// 5% slices are computed and printed but not drawn. The coarse-class systematic is the N_Z part of
// the inclusive jets-per-Z systematics (inclusiveJetsPerZSys_PF.C output,
// PbPbOverPP_C<n>: muonEff (+) zBkg (+) massWindow, which is exactly the
// N_Z^PbPb / N_Z^pp dependence of <Ncoll>). The global normalization
// (sigma_inel,pp 0.7% (+) pp luminosity 2.3% = globalNorm) is printed, not drawn.
//
// Usage: root -l -b -q plotNcollFromNZ_withSys.C      (from src/plots/glauber/)
// Output: figures/glauber/NcollFromNZ_vs_glauber_withSys.pdf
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

const char *fSys = "../../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root";
const double globalNorm = sqrt(0.007*0.007 + 0.023*0.023);   // sigma_inel,pp (+) pp luminosity

void plotNcollFromNZ_withSys()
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

  // ---- N_Z systematics per coarse class, from the inclusive jets-per-Z systematics
  double sysC[4] = {0, 0, 0, 0};
  TFile *fs = TFile::Open(fSys);
  if(!fs || fs->IsZombie()){ printf("cannot open %s\n", fSys); return; }
  for(int c = 0; c < 4; c++){
    double q = 0.;
    for(const char *src : {"muonEff", "zBkg", "massWindow"}){
      TH1D *h = (TH1D*) fs->Get(Form("h_sysRel_%s_PbPbOverPP_C%d_incl", src, c+1));
      if(!h){ printf("missing %s for C%d\n", src, c+1); return; }
      double v = h->GetBinContent(h->FindBin(150.)); q += v*v;
    }
    sysC[c] = sqrt(q);
    printf("N_Z syst C%d: %.1f%%\n", c+1, 100.*sysC[c]);
  }

  auto mk = [](std::vector<double> &x, std::vector<double> &ex, std::vector<double> &y,
               std::vector<double> &ey, const char *hex, int mark, double size){
    TGraphErrors *g = new TGraphErrors(x.size(), x.data(), y.data(), ex.data(), ey.data());
    int c = TColor::GetColor(hex);
    g->SetMarkerStyle(mark); g->SetMarkerSize(size); g->SetMarkerColor(c);
    g->SetLineColor(c); g->SetLineWidth(2);
    return g;
  };
  const int cGl = TColor::GetColor(hexMC), cSys = TColor::GetColor(hexCorrected);
  auto box = [](double x1, double y1, double x2, double y2, int col, double alpha, int style = 1001){
    TBox *b = new TBox(x1, y1, x2, y2); b->SetFillColorAlpha(col, alpha); b->SetFillStyle(style); b->SetLineColor(col); b->Draw(); return b; };

  TCanvas *cv = new TCanvas("cvNcollSys", "", 800, 900);
  TPad *top, *bot; splitPads(top, bot, 0.42, 0.15);
  top->SetRightMargin(0.04); bot->SetRightMargin(0.04);
  top->SetBottomMargin(0.); bot->SetTopMargin(0.);          // the two frames share their border

  // ---- top: <Ncoll>, log y because the values span two orders
  top->cd(); top->SetLogy(); top->SetTicks(1, 1); top->SetTopMargin(0.10);
  TH1D *fr = new TH1D("frTopS", "", 1, 0, 80);
  fr->SetMinimum(5); fr->SetMaximum(6000);
  fr->GetYaxis()->SetTitle("#LT#it{N}_{coll}#GT");
  fr->GetYaxis()->SetTitleFont(42); fr->GetYaxis()->SetLabelFont(42);
  fr->GetYaxis()->SetTitleSize(0.060); fr->GetYaxis()->SetTitleOffset(1.0);
  fr->GetYaxis()->SetLabelSize(0.050); fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetNdivisions(505);
  fr->GetXaxis()->SetTickLength(0.03); fr->GetYaxis()->SetTickLength(0.025);
  fr->Draw("AXIS");
  for(int c = 0; c < 4; c++) box(5.*cLo[c] + 0.3, cNc[c] - cErr[c], 5.*(cHi[c]+1) - 0.3, cNc[c] + cErr[c], cGl, 0.35);
  for(int c = 0; c < 4; c++) box(5.*cLo[c] + 0.3, yC[c]*(1. - sysC[c]), 5.*(cHi[c]+1) - 0.3, yC[c]*(1. + sysC[c]), cSys, 0.30);
  TGraphErrors *gC = mk(xC, exC, yC, eyC, hexData, markFilledCircle, 1.3);
  gC->Draw("PZ same");

  TLegend *lg = makeLegend(0.56, 0.66, 0.94, 0.86, 0.046);
  TH1D *lC = new TH1D("lCs", "", 1, 0, 1); lC->SetMarkerStyle(markFilledCircle); lC->SetMarkerSize(1.3); lC->SetMarkerColor(TColor::GetColor(hexData)); lC->SetLineColor(cSys); lC->SetFillColorAlpha(cSys, 0.30);
  TH1D *lG = new TH1D("lGs", "", 1, 0, 1); lG->SetFillColorAlpha(cGl, 0.35); lG->SetLineColor(cGl);
  lg->AddEntry(lC, "from #it{N}_{Z}", "pf");
  lg->AddEntry(lG, "Glauber", "f");
  lg->Draw();

  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.046); la.DrawLatex(0.15, 0.915, "CMS Internal");
  la.SetTextFont(42); la.SetTextSize(0.040); la.SetTextAlign(31); la.DrawLatex(0.95, 0.915, "PbPb 1.7 nb^{-1}, pp 300 pb^{-1} (5.02 TeV)");
  la.SetTextAlign(11); la.SetTextSize(0.040);
  la.DrawLatex(0.20, 0.31, "#LT#it{N}_{coll}#GT = #frac{#it{N}_{Z}^{PbPb} / (#varepsilon^{2} #it{L}_{PbPb} #sigma_{PbPb} #it{f}_{c})}{#it{N}_{Z}^{pp} / (#varepsilon^{2} #it{L}_{pp} #sigma_{inel}^{pp})}");
  la.SetTextSize(0.034);
  la.DrawLatex(0.20, 0.185, "#it{Z} #rightarrow #mu^{+}#mu^{#font[122]{-}}, 75 < #it{m}_{#mu#mu} < 105 GeV;  #sigma_{PbPb} = 7.64 b, #sigma_{inel}^{pp} = 68.6 mb");

  // ---- bottom: ratio to Glauber
  bot->cd(); bot->SetTicks(1, 1);
  TH1D *fb = new TH1D("frBotS", "", 1, 0, 80);
  fb->SetMinimum(0.6); fb->SetMaximum(1.3);
  styleRatioAxes(fb, "Centrality (%)", "#it{Z} / Glauber");
  fb->GetXaxis()->SetTitleFont(42); fb->GetYaxis()->SetTitleFont(42); fb->GetXaxis()->SetLabelFont(42); fb->GetYaxis()->SetLabelFont(42);
  fb->GetYaxis()->SetNdivisions(404); fb->GetXaxis()->SetTickLength(0.06); fb->GetYaxis()->SetTickLength(0.025);
  fb->GetYaxis()->SetTitleOffset(0.75); fb->GetYaxis()->ChangeLabel(-1, -1, 0.);
  fb->Draw("AXIS");
  for(int c = 0; c < 4; c++){ double rel = cErr[c]/cNc[c]; box(5.*cLo[c] + 0.3, 1 - rel, 5.*(cHi[c]+1) - 0.3, 1 + rel, cGl, 0.35); }
  for(int c = 0; c < 4; c++) box(5.*cLo[c] + 0.3, rC[c]*(1. - sysC[c]), 5.*(cHi[c]+1) - 0.3, rC[c]*(1. + sysC[c]), cSys, 0.30);
  unityLine(0, 80)->Draw();
  TGraphErrors *rgC = mk(xC, exC, rC, erC, hexData, markFilledCircle, 1.3);
  rgC->Draw("PZ same");

  printf("global normalization uncertainty (not drawn): %.1f%%\n", 100.*globalNorm);
  savePdfTight(cv, "../../../figures/glauber/NcollFromNZ_vs_glauber_withSys.pdf");
}
