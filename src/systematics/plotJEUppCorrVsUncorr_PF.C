// Jet energy scale (JES) systematic on the ratios, pp-PbPb CORRELATED (the treatment until 2026-12-03) against
// UNCORRELATED (nominal since 2026-12-03, user, after discussion with Olga: the JES cannot be correlated between pp and
// PbPb; in the double ratio b and inclusive stay correlated WITHIN each system, PbPb(b) / PbPb(incl) and
// pp(b) / pp(incl), and the two systems' ratios add in quadrature).
// Rows: R_Z(incl), R_Z(b), R_Z(b) / R_Z(incl); columns 50-80% ... 0-10%; relative uncertainty in %, the JES source
// (points) and the total systematic (lines), before and after. 7-bin nominal, 80-200 GeV.
// Inputs: the 7-bin nominal b-jet and _pt7bins inclusive results files, the "before" copies in
//   rootFiles/systematics/backup_2026-12-03_preJEUppUncorr/.
// Figure: figures/systematics/JEU/JEU_ppCorrVsUncorr_ratios_PF.pdf; table printed.
// Usage, from src/systematics/:  root -l -b -q plotJEUppCorrVsUncorr_PF.C
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotJEUppCorrVsUncorr_PF(TString bTag = "_csvV2_2D7bins_nIterOpt", TString inclTag = "_pt7bins",
                              TString oldDir = "backup_2026-12-03_preJEUppUncorr", double ptLo = 80., double ptHi = 200.){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis", sd = repo + "/rootFiles/systematics/";
  const TString bName = "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly" + bTag + "_noRecoFloor_normSep_noStitch.root";
  const TString iName = "inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly" + inclTag + "_noRecoFloor_normSep_noStitch.root";
  TFile *fB[2] = {TFile::Open(sd + oldDir + "/" + bName), TFile::Open(sd + bName)};
  TFile *fI[2] = {TFile::Open(sd + oldDir + "/" + iName), TFile::Open(sd + iName)};
  for(int k = 0; k < 2; k++) if(!fB[k] || !fI[k]){ printf("ERROR: inputs missing (%s)\n", k ? "new" : "old"); return; }

  const int NCOL = 4, NROW = 3;
  const char *colName[NCOL] = {"50-80%", "30-50%", "10-30%", "0-10%"}; const int colC[NCOL] = {4, 3, 2, 1};
  const char *rowName[NROW] = {"#it{R}_{Z}(incl.)", "#it{R}_{Z}(#it{b})", "#it{R}_{Z}(#it{b}) / #it{R}_{Z}(incl.)"};
  auto get = [&](int k, int r, int c, const char *src) -> TH1D* {
    TH1D *h = nullptr;
    if(r == 0) fI[k]->GetObject(Form("h_sysRel_%s_PbPbOverPP_C%d_bjet", src, c), h);
    else       fB[k]->GetObject(Form("h_sysRel_%s_%s_PbPbOverPP_C%d", src, r == 1 ? "b" : "bOverIncl", c), h);
    if(!h){ printf("ERROR: %s row %d C%d (%s) missing\n", src, r, c, k ? "new" : "old"); return nullptr; }
    TH1D *o = (TH1D*) h->Clone(Form("h_%s_%d_%d_%d", src, k, r, c)); o->SetDirectory(nullptr); o->Scale(100.);
    for(int b = 1; b <= o->GetNbinsX(); b++){
      const bool in = o->GetBinLowEdge(b) > ptLo - 1e-6 && o->GetXaxis()->GetBinUpEdge(b) < ptHi + 1e-6;
      if(!in) o->SetBinContent(b, -99.); o->SetBinError(b, 0.);
    }
    return o; };
  TH1D *jes[2][NROW][NCOL], *tot[2][NROW][NCOL];
  for(int k = 0; k < 2; k++) for(int r = 0; r < NROW; r++) for(int i = 0; i < NCOL; i++){
    jes[k][r][i] = get(k, r, colC[i], "JEU"); tot[k][r][i] = get(k, r, colC[i], "total");
    if(!jes[k][r][i] || !tot[k][r][i]) return;
  }

  // table: JES and total, before -> after
  for(int r = 0; r < NROW; r++){
    printf("\n%s  (JES: corr -> uncorr | total: corr -> uncorr), %%\n", r == 0 ? "R_Z(incl)" : r == 1 ? "R_Z(b)" : "R_Z(b)/R_Z(incl)");
    for(int i = 0; i < NCOL; i++){
      printf("  %-7s", colName[i]);
      for(int b = 1; b <= jes[0][r][i]->GetNbinsX(); b++){ if(jes[0][r][i]->GetBinContent(b) < -1) continue;
        printf(" | %3.0f-%3.0f: %4.1f -> %4.1f, %4.1f -> %4.1f", jes[0][r][i]->GetBinLowEdge(b), jes[0][r][i]->GetXaxis()->GetBinUpEdge(b),
               jes[0][r][i]->GetBinContent(b), jes[1][r][i]->GetBinContent(b), tot[0][r][i]->GetBinContent(b), tot[1][r][i]->GetBinContent(b)); }
      printf("\n");
    }
  }

  const double yHi[NROW] = {58., 38., 38.};
  TCanvas *cv = new TCanvas("cvJEUcorr", "", 2000, 1500);
  GridPads g = makeGridPads(cv, NCOL, NROW, 0.075, 0.01, 0.085, 0.05);
  const double fs = 0.06;
  for(int r = 0; r < NROW; r++) for(int i = 0; i < NCOL; i++){
    g.at(i, r)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, yHi[r]); g.styleFrame(fr, i, r, fs);
    fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(r == NROW - 1 ? 30 : 0); fr->GetXaxis()->SetNdivisions(505);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(i == 0 ? 30 : 0); fr->GetYaxis()->SetNdivisions(505);
    if(r < NROW - 1) fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    styleLine(tot[0][r][i], hexData, 3);  tot[0][r][i]->SetLineStyle(2); tot[0][r][i]->Draw("HIST SAME");
    styleLine(tot[1][r][i], okabeHex[6], 4); tot[1][r][i]->Draw("HIST SAME");
    styleH(jes[0][r][i], hexData, markOpenCircle, 2.6); jes[0][r][i]->SetLineWidth(3); jes[0][r][i]->Draw("P X0 SAME");
    styleH(jes[1][r][i], okabeHex[5], markFilledSquare, 2.4); jes[1][r][i]->Draw("P X0 SAME");
    for(int k = 0; k < 2; k++) for(int b = 1; b <= tot[k][r][i]->GetNbinsX(); b++)
      if(tot[k][r][i]->GetBinContent(b) > yHi[r]) printf("NOTE: %s %s total %.1f%% above the frame\n", rowName[r], colName[i], tot[k][r][i]->GetBinContent(b));
    gPad->RedrawAxis();
    if(r == 0) g.text(i, r, 0.12, colName[i], 0.075, 62);
    if(i == NCOL - 1){ TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.075); t.SetTextAlign(33);
      t.DrawLatex(1. - gPad->GetRightMargin() - 0.04, 1. - gPad->GetTopMargin() - (r == 0 ? 0.13 : 0.05), rowName[r]); }
    if(i == 0 && r == NROW - 1){   // the empty top of the 50-80% double-ratio panel (values < 10%)
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin();
      TLegend *lg = new TLegend(fL + 0.05*fW, 0.50, fL + fW, 0.93);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
      lg->AddEntry(jes[0][r][i], "JES, pp-PbPb corr.", "p");
      lg->AddEntry(jes[1][r][i], "JES, pp-PbPb uncorr.", "p");
      lg->AddEntry(tot[0][r][i], "total syst., before", "l");
      lg->AddEntry(tot[1][r][i], "total syst., now", "l");
      lg->Draw();
    }
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.032); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.012, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90); t.DrawLatex(0.022, g.bm + 0.5*(1. - g.tm - g.bm), "relative systematic uncertainty (%)"); }
  g.cmsLabel(cv, "Internal", "PbPb / pp (5.02 TeV)", 1.0);
  const TString out = repo + "/figures/systematics/JEU/JEU_ppCorrVsUncorr_ratios_PF.pdf";
  gSystem->mkdir(repo + "/figures/systematics/JEU", kTRUE);
  savePdfTight(cv, out);
}
