// Jet energy scale of the b jets with a FOURTH-order against the nominal third-order fit of the measured b spectrum
// (2026-12-07, user: run the variant; layout after plotJEUppCorrVsUncorr_PF.C). Rows R_Z(b) and R_Z(b) / R_Z(incl),
// columns 50-80% ... 0-10%, the assigned JES in %, bin by bin (points) and smoothed in ln pT (lines).
// Order 4 is NOMINAL since 2026-12-07 (user). Inputs: the nominal 7-bin b-jet results (order 4) and their order-3 copies
//         in rootFiles/systematics/backup_2026-12-07_preJESord4/.
// Figure: figures/systematics/JEU/bJetJES_fitOrder_PF.pdf
// Usage, from src/systematics/:  root -l -b -q plotJEUFitOrder_PF.C
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotJEUFitOrder_PF(double ptLo = 80., double ptHi = 300.){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis", sd = repo + "/rootFiles/systematics/";
  const TString P = sd + "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins", S = "_nIterOpt_noRecoFloor_normSep_noStitch";
  TFile *f[2][2];   // [order 3, 4][raw, smoothed]
  for(int k = 0; k < 2; k++) for(int m = 0; m < 2; m++){
    f[k][m] = TFile::Open((k ? P : TString(P).ReplaceAll(sd, sd + "backup_2026-12-07_preJESord4/")) + S + (m ? "_smoothSys" : "") + ".root");
    if(!f[k][m]){ printf("ERROR: input %d %d\n", k, m); return; }
  }
  const int NCOL = 4, NROW = 2;
  const char *colName[NCOL] = {"50-80%", "30-50%", "10-30%", "0-10%"}; const int colC[NCOL] = {4, 3, 2, 1};
  const char *q[NROW] = {"b", "bOverIncl"};
  const char *rowName[NROW] = {"#it{R}_{Z}(#it{b})", "#it{R}_{Z}(#it{b}) / #it{R}_{Z}(incl.)"};
  TH1D *h[2][2][NROW][NCOL]; double yMax = 0.;
  for(int k = 0; k < 2; k++) for(int m = 0; m < 2; m++) for(int r = 0; r < NROW; r++) for(int i = 0; i < NCOL; i++){
    TH1D *x = nullptr; f[k][m]->GetObject(Form("h_sysRel_JEU_%s_PbPbOverPP_C%d", q[r], colC[i]), x);
    if(!x){ printf("ERROR: histogram %s C%d\n", q[r], colC[i]); return; }
    TH1D *o = (TH1D*) x->Clone(Form("h_%d_%d_%d_%d", k, m, r, i)); o->SetDirectory(nullptr); o->Scale(100.);
    for(int b = 1; b <= o->GetNbinsX(); b++){
      const bool in = o->GetBinLowEdge(b) > ptLo - 1e-6 && o->GetXaxis()->GetBinUpEdge(b) < ptHi + 1e-6;
      if(!in) o->SetBinContent(b, -99.); else yMax = TMath::Max(yMax, o->GetBinContent(b));
      o->SetBinError(b, 0.);
    }
    h[k][m][r][i] = o;
  }
  const double yHi = 5.*ceil(1.12*yMax/5.);   // one range for the figure
  TCanvas *cv = new TCanvas("cvOrd", "", 2000, 1100);
  GridPads g = makeGridPads(cv, NCOL, NROW, 0.07, 0.01, 0.11, 0.08);
  const char *hex[2] = {"#000000", "#D55E00"};
  for(int r = 0; r < NROW; r++) for(int i = 0; i < NCOL; i++){
    g.at(i, r)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, yHi); g.styleFrame(fr, i, r, 0.06);
    fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(r == NROW - 1 ? 30 : 0); fr->GetXaxis()->SetNdivisions(505);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(i == 0 ? 30 : 0); fr->GetYaxis()->SetNdivisions(505);
    if(i > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
    if(r < NROW - 1) fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    for(int k = 0; k < 2; k++){ styleLine(h[k][1][r][i], hex[k], 4); h[k][1][r][i]->SetLineStyle(k ? 1 : 2); h[k][1][r][i]->Draw("HIST SAME"); }
    for(int k = 0; k < 2; k++){ styleH(h[k][0][r][i], hex[k], k ? markFilledSquare : markOpenCircle, 2.4); h[k][0][r][i]->SetLineWidth(3); h[k][0][r][i]->Draw("P X0 SAME"); }
    gPad->RedrawAxis();
    TLatex t; t.SetNDC(); t.SetTextFont(63); t.SetTextSize(34); t.SetTextAlign(13);
    if(r == 0) t.DrawLatex(gPad->GetLeftMargin() + 0.05, 1. - gPad->GetTopMargin() - 0.05, colName[i]);
    t.SetTextFont(43); t.SetTextAlign(33);
    if(i == NCOL - 1) t.DrawLatex(1. - gPad->GetRightMargin() - 0.04, 1. - gPad->GetTopMargin() - 0.05, rowName[r]);
    if(i == 0 && r == 1){   // the double ratio is small in 50-80%, the top of this panel is empty
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin();
      TLegend *lg = new TLegend(fL + 0.04*fW, 0.55, fL + fW, 0.96);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
      lg->AddEntry(h[0][0][r][i], "3rd order", "p");
      lg->AddEntry(h[1][0][r][i], "4th order (nominal)", "p");
      lg->AddEntry(h[0][1][r][i], "3rd order, smoothed", "l");
      lg->AddEntry(h[1][1][r][i], "4th order, smoothed", "l");
      lg->Draw();
    }
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(38); t.SetTextAlign(31);
    t.DrawLatex(1. - g.rm, 0.015, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90); t.DrawLatex(0.022, 1. - g.tm, "jet energy scale uncertainty (%)"); }
  g.cmsLabel(cv, "Internal", "PbPb / pp (5.02 TeV)", 1.0);
  gSystem->mkdir(repo + "/figures/systematics/JEU", kTRUE);
  savePdfTight(cv, repo + "/figures/systematics/JEU/bJetJES_fitOrder_PF.pdf");
}
