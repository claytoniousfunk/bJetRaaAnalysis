// <Ncoll> implied by the PUBLISHED CMS Z yields, against the Glauber <Ncoll>
// (2026-10-09, talk figure; the official-yield version of plotNcollFromNZ.C).
//
// CMS, PRL 127 (2021) 102002 (HEPData ins1915909 v3, Table 4) gives, per
// centrality bin, the T_AA-normalized yield  Y_c = N_Z / (N_evt T_AA)  [nb],
// fully corrected, with stat (e1) and syst (e2) uncertainties, and the same
// for 0-90%. The paper has no pp reference, so the yields cannot be turned
// into an absolute <Ncoll> without a pp Z cross section; instead they are
// normalized to the paper's own 0-90% yield, exactly as the paper's Fig. 4
// dashed line does:
//
//   <Ncoll>_Z(c) = <Ncoll>_Glauber(c) x Y_c / Y_0-90
//
// so the ratio panel is Y_c / Y_0-90: the centrality dependence of binary
// scaling, with the overall level anchored to Glauber in 0-90%. Points carry
// the published stat (bars) and syst (boxes) of Y_c; the 0-90% uncertainty
// (3.9%, common to every point) is not drawn; blue boxes are the
// Glauber uncertainty (the paper's Table A.1 bins, bNc / bNcE as in
// plotZYieldOverTAA_vsHEPData.C). The relation itself is not written on the
// canvas (2026-10-09, user); it is stated on the talk's backup slide.
//
// For reference the terminal prints the absolute extraction with OUR pp Z
// cross section (fiducial, muons pT > 15, |eta| < 2.4, no acceptance
// correction: 0.3765 nb for 60-120 GeV), which is NOT drawn.
//
// Usage: root -l -b -q plotNcollFromOfficialNZ.C      (from src/plots/glauber/)
// Output: figures/glauber/NcollFromOfficialNZ_vs_glauber.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TBox.h"
#include "TLine.h"
#include "TLegend.h"
#include "TSystem.h"
#include "TColor.h"
#include <vector>
#include <cmath>
#include <cstdio>

#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"

const char *fHEP = "../../../rootFiles/HEPData/HEPData-ins1915909-v3-Table_4.root";
// published bins (Table A.1): edges, Glauber <Ncoll> and uncertainty
const int    NB = 8;
const double bEdge[NB+1] = {0, 5, 10, 20, 30, 40, 50, 70, 90};
const double bNc[NB]  = {1737., 1379., 973.1, 594.7, 346.4, 187.7, 67.31, 16.51};
const double bNcE[NB] = {32.,   27.,   20.6,  14.8,  10.8,  7.2,   3.38,  0.82};
// published uncertainties of Y_c (the TH1 error columns are unusable: the 0-90%
// entry is summed into 40-50%; see plotZYieldOverTAA_vsHEPData.C)
const double pubStat[NB] = {0.007, 0.008, 0.006, 0.008, 0.010, 0.012, 0.014, 0.033};
const double pubSyst[NB] = {0.016, 0.017, 0.017, 0.018, 0.020, 0.022, 0.028, 0.036};
const double y090 = 0.471, e090 = 0.0182;     // 0-90%, total (Graph1D_y1, second x = 45 point)
const double sigmaZppFid = 0.3765;            // nb, ours, reference print only

void plotNcollFromOfficialNZ()
{
  initPlotStyle();
  gSystem->mkdir("../../../figures/glauber", true);
  TFile *fh = TFile::Open(fHEP);
  if(!fh || fh->IsZombie()){ printf("cannot open %s\n", fHEP); return; }
  TGraphAsymmErrors *g = (TGraphAsymmErrors*) ((TDirectory*) fh->Get("Table 4"))->Get("Graph1D_y1");
  // the graph lists the 8 bins in order, then the 0-90% point
  std::vector<double> yc(NB);
  for(int b = 0; b < NB; b++) yc[b] = g->GetY()[b];

  std::vector<double> x(NB), ex(NB), nc(NB), ncStat(NB), ncSyst(NB), r(NB), rStat(NB), rSyst(NB);
  printf("bin      Y_c [nb]  ratio Y_c/Y_0-90   <Ncoll>_Z   Glauber      | abs. with our sigma_Z^pp(fid)\n");
  for(int b = 0; b < NB; b++){
    x[b] = 0.5*(bEdge[b] + bEdge[b+1]); ex[b] = 0.5*(bEdge[b+1] - bEdge[b]);
    r[b] = yc[b]/y090; rStat[b] = pubStat[b]/y090; rSyst[b] = pubSyst[b]/y090;
    nc[b] = bNc[b]*r[b]; ncStat[b] = bNc[b]*rStat[b]; ncSyst[b] = bNc[b]*rSyst[b];
    printf("%2.0f-%-2.0f%%  %.3f     %.3f +- %.3f +- %.3f   %7.1f    %7.1f +- %5.1f  | %7.1f\n",
           bEdge[b], bEdge[b+1], yc[b], r[b], rStat[b], rSyst[b], nc[b], bNc[b], bNcE[b], bNc[b]*yc[b]/sigmaZppFid);
  }

  const int cData = TColor::GetColor(hexData), cSys = TColor::GetColor(hexCorrected), cGl = TColor::GetColor(hexMC);
  auto box = [](double x1, double y1, double x2, double y2, int col, double alpha, int style = 1001){
    TBox *b = new TBox(x1, y1, x2, y2); b->SetFillColorAlpha(col, alpha); b->SetFillStyle(style); b->SetLineColor(col); b->Draw(); return b; };

  TCanvas *cv = new TCanvas("cvNcollOff", "", 800, 820);
  TPad *top, *bot; splitPads(top, bot, 0.42, 0.15);

  // ---- top: <Ncoll>, log y because the values span two orders
  top->SetRightMargin(0.04); bot->SetRightMargin(0.04);
  top->SetBottomMargin(0.); bot->SetTopMargin(0.);          // the two frames share their border
  top->cd(); top->SetLogy(); top->SetTicks(1, 1); top->SetTopMargin(0.10);
  TH1D *fr = new TH1D("frTopOff", "", 1, 0, 90);
  fr->SetMinimum(5); fr->SetMaximum(6000);
  fr->GetYaxis()->SetTitle("#LT#it{N}_{coll}#GT");
  fr->GetYaxis()->SetTitleFont(42); fr->GetYaxis()->SetLabelFont(42);
  fr->GetYaxis()->SetTitleSize(0.070); fr->GetYaxis()->SetTitleOffset(0.95);
  fr->GetYaxis()->SetLabelSize(0.060); fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetNdivisions(505);
  fr->GetXaxis()->SetTickLength(0.03); fr->GetYaxis()->SetTickLength(0.025);
  fr->Draw("AXIS");
  for(int b = 0; b < NB; b++) box(bEdge[b] + 0.3, bNc[b] - bNcE[b], bEdge[b+1] - 0.3, bNc[b] + bNcE[b], cGl, 0.35);
  for(int b = 0; b < NB; b++) box(bEdge[b] + 0.3, nc[b] - ncSyst[b], bEdge[b+1] - 0.3, nc[b] + ncSyst[b], cSys, 0.30);
  TGraphErrors *gN = new TGraphErrors(NB, x.data(), nc.data(), std::vector<double>(NB, 0.).data(), ncStat.data());
  gN->SetMarkerStyle(markFilledCircle); gN->SetMarkerSize(1.2); gN->SetMarkerColor(cData); gN->SetLineColor(cData); gN->SetLineWidth(2);
  gN->Draw("PZ same");

  TLegend *lg = makeLegend(0.52, 0.62, 0.94, 0.86, 0.060);
  TH1D *lN = new TH1D("lNoff", "", 1, 0, 1); lN->SetMarkerStyle(markFilledCircle); lN->SetMarkerSize(1.2); lN->SetMarkerColor(cData); lN->SetLineColor(cSys); lN->SetFillColorAlpha(cSys, 0.30);
  TH1D *lG = new TH1D("lGoff", "", 1, 0, 1); lG->SetFillColorAlpha(cGl, 0.35); lG->SetLineColor(cGl);
  lg->AddEntry(lN, "from #it{Z} yields", "pf");
  lg->AddEntry(lG, "Glauber", "f");
  lg->Draw();

  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.052); la.DrawLatex(0.15, 0.915, "CMS Internal");
  la.SetTextFont(42); la.SetTextSize(0.046); la.SetTextAlign(31); la.DrawLatex(0.95, 0.915, "PbPb 5.02 TeV");
  la.SetTextAlign(11); la.SetTextSize(0.050);
  la.DrawLatex(0.20, 0.18, "#it{Z} yields: CMS, PRL 127 (2021) 102002");

  // ---- bottom: ratio to Glauber = Y_c / Y_0-90
  bot->cd(); bot->SetTicks(1, 1);
  TH1D *fb = new TH1D("frBotOff", "", 1, 0, 90);
  fb->SetMinimum(0.6); fb->SetMaximum(1.3);
  fb->GetYaxis()->ChangeLabel(-1, -1, 0.);               // no label at the seam
  styleRatioAxes(fb, "Centrality (%)", "#it{Z} / Glauber");
  fb->GetXaxis()->SetTitleFont(42); fb->GetYaxis()->SetTitleFont(42); fb->GetXaxis()->SetLabelFont(42); fb->GetYaxis()->SetLabelFont(42);
  fb->GetYaxis()->SetNdivisions(404); fb->GetXaxis()->SetTickLength(0.06); fb->GetYaxis()->SetTickLength(0.025);
  fb->GetYaxis()->SetTitle("#it{Z} / Glauber"); fb->GetYaxis()->SetTitleOffset(0.75);
  fb->Draw("AXIS");
  for(int b = 0; b < NB; b++){ double rel = bNcE[b]/bNc[b]; box(bEdge[b] + 0.3, 1 - rel, bEdge[b+1] - 0.3, 1 + rel, cGl, 0.35); }
  for(int b = 0; b < NB; b++) box(bEdge[b] + 0.3, r[b] - rSyst[b], bEdge[b+1] - 0.3, r[b] + rSyst[b], cSys, 0.30);
  unityLine(0, 90)->Draw();
  TGraphErrors *gR = new TGraphErrors(NB, x.data(), r.data(), std::vector<double>(NB, 0.).data(), rStat.data());
  gR->SetMarkerStyle(markFilledCircle); gR->SetMarkerSize(1.2); gR->SetMarkerColor(cData); gR->SetLineColor(cData); gR->SetLineWidth(2);
  gR->Draw("PZ same");

  savePdfTight(cv, "../../../figures/glauber/NcollFromOfficialNZ_vs_glauber.pdf");
}
