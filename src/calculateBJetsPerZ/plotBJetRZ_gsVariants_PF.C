// b-jet R_Z (row 1), the double ratio R_Z(b) / R_Z(incl) (row 2) and variant / nominal (row 3) for THREE g->bb shares of
// the b template in the nominal 2D purity fit, 7 jet-pT bins, four PbPb classes peripheral to central, 80-200 GeV
// (2026-11-17, user: natural and absolute g->bb share; "that doubleRatio figure does not show the absolute curve").
// Copy of plotBJetRZ_7binsVsNominal_PF.C, which overlays two files on one marker position so the second hides the first;
// here the nominal carries the systematic box (gray), the variants stat. bars only, and row 3 shows variant / nominal
// (the inclusive side is common, so it is the same for R_Z(b) and the double ratio) against the nominal total syst. band.
// Inputs: rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly<tag>_noRecoFloor_normSep_noStitch.root
//   _csvV2_2D7bins_nIterOpt        nominal, natural x 1.175
//   _csvV2_2D7binsGsNat_nIterOpt   natural share
//   _csvV2_2D7binsGsAbs_nIterOpt   natural + 0.175 (absolute)
//   (purity files from studyJetPtBinning_sys_2D_PF.C with gsNom = 1.0 / gsAbs = 0.175, chain with BJET_NITER=opt)
// Figure: figures/fullChain_PF_MBcaloMatched/14_fileTag/bJetRZ_doubleRatio_7bins_gsVariants.pdf
// Usage, from src/calculateBJetsPerZ/:  root -l -b -q plotBJetRZ_gsVariants_PF.C
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBJetRZ_gsVariants_PF(){
  initPlotStyle();
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const int NV = 3;
  const char *tag[NV] = {"_csvV2_2D7bins_nIterOpt", "_csvV2_2D7binsGsNat_nIterOpt", "_csvV2_2D7binsGsAbs_nIterOpt"};
  const char *lab[NV] = {"g#rightarrowb#bar{b} natural #times 1.175 (nominal)", "g#rightarrowb#bar{b} natural", "g#rightarrowb#bar{b} natural + 0.175"};
  const char *hex[NV] = {hexData, okabeHex[5], okabeHex[6]};
  const int mark[NV] = {markFilledCircle, markOpenSquare, markFilledDiamond}; const double msz[NV] = {2.4, 2.6, 3.0};
  TFile *f[NV];
  for(int v = 0; v < NV; v++){
    f[v] = TFile::Open(Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly%s_noRecoFloor_normSep_noStitch.root", repo, tag[v]));
    if(!f[v] || f[v]->IsZombie()){ printf("ERROR: %s did not open\n", tag[v]); return; }
  }
  const int NC = 4; const char *cTag[NC] = {"C4", "C3", "C2", "C1"}, *cName[NC] = {"50-80%", "30-50%", "10-30%", "0-10%"};
  const int NQ = 2; const char *q[NQ] = {"b_PbPbOverPP", "bOverIncl_PbPbOverPP"};
  const double ptLo = 80., ptHi = 200.;
  TH1D *hv[NV][NQ][NC], *hs[NV][NQ][NC], *ht[NV][NQ][NC];
  for(int v = 0; v < NV; v++) for(int r = 0; r < NQ; r++) for(int c = 0; c < NC; c++){
    f[v]->GetObject(Form("h_nom_%s_%s", q[r], cTag[c]), hv[v][r][c]); f[v]->GetObject(Form("h_statRel_%s_%s", q[r], cTag[c]), hs[v][r][c]); f[v]->GetObject(Form("h_sysRel_total_%s_%s", q[r], cTag[c]), ht[v][r][c]);
    if(!hv[v][r][c] || !hs[v][r][c] || !ht[v][r][c]){ printf("ERROR: %s %s missing in %s\n", q[r], cTag[c], tag[v]); return; }
  }
  auto in = [&](TH1D *h, int i){ return h->GetBinLowEdge(i) >= ptLo - 1e-6 && h->GetBinLowEdge(i + 1) <= ptHi + 1e-6; };

  // printout: double ratio per variant and variant / nominal
  printf("\n==== R_Z(b) / R_Z(incl): nominal / natural / absolute   (variant / nominal)\n");
  for(int c = 0; c < NC; c++){
    printf("  %s\n", cName[c]); TH1D *a = hv[0][1][c];
    for(int i = 1; i <= a->GetNbinsX(); i++){ if(!in(a, i)) continue;
      printf("    %3.0f-%3.0f  %.3f / %.3f / %.3f   (%.3f, %.3f)\n", a->GetBinLowEdge(i), a->GetBinLowEdge(i + 1), a->GetBinContent(i), hv[1][1][c]->GetBinContent(i), hv[2][1][c]->GetBinContent(i),
             hv[1][1][c]->GetBinContent(i)/a->GetBinContent(i), hv[2][1][c]->GetBinContent(i)/a->GetBinContent(i)); }
  }

  TCanvas *cv = new TCanvas("cvGS", "", 2200, 1700);
  const int NR = 3;
  GridPads g = makeGridPads(cv, NC, NR, 0.075, 0.01, 0.08, 0.05);
  const double yLo[NR] = {0., 0., 0.85}, yHi[NR] = {1.5, 2.9, 1.15};
  TH1D *leg[NV] = {}; TBox *legBox = nullptr;
  for(int r = 0; r < NR; r++) for(int c = 0; c < NC; c++){
    g.at(c, r)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, yLo[r], ptHi, yHi[r]);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(c == 0 ? 32 : 0); fr->GetYaxis()->SetNdivisions(r == 2 ? 503 : 504);
    fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(r == NR - 1 ? 32 : 0); fr->GetXaxis()->SetNdivisions(505);
    TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray + 2); one->Draw();
    const int rq = r < 2 ? r : 1;   // row 3 from the double ratio (identical ratio for R_Z(b))
    TH1D *a = hv[0][rq][c];
    // nominal total systematic: box around the value (rows 1-2) or around 1 (row 3)
    for(int i = 1; i <= a->GetNbinsX(); i++){
      if(!in(a, i) || a->GetBinContent(i) <= 0.) continue;
      const double y = r < 2 ? a->GetBinContent(i) : 1., s = y*ht[0][rq][c]->GetBinContent(i);
      TBox *bx = new TBox(a->GetBinLowEdge(i), y - s, a->GetBinLowEdge(i + 1), y + s);
      bx->SetFillColorAlpha(TColor::GetColor("#8C8C8C"), 0.30); bx->SetLineWidth(0); bx->Draw();
      if(!legBox) legBox = bx;
    }
    for(int v = (r < 2 ? 0 : 1); v < NV; v++){
      TH1D *h = (TH1D*) hv[v][rq][c]->Clone(Form("d%d_%d_%d", v, r, c)); h->SetDirectory(nullptr);
      for(int i = 1; i <= h->GetNbinsX(); i++){
        if(!in(h, i) || h->GetBinContent(i) <= 0. || a->GetBinContent(i) <= 0.){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); continue; }
        const double y = h->GetBinContent(i), e = y*hs[v][rq][c]->GetBinContent(i);
        if(r < 2) h->SetBinError(i, e);
        else { h->SetBinContent(i, y/a->GetBinContent(i)); h->SetBinError(i, 0.); }   // same data in every variant: no stat. bar on the ratio
      }
      styleH(h, hex[v], mark[v], msz[v]); h->SetLineWidth(3); if(mark[v] == markOpenSquare) h->SetMarkerSize(msz[v]);
      h->Draw(r < 2 ? "E1 X0 SAME" : "P SAME");
      if(r == 0 && !leg[v]) leg[v] = h;
    }
    gPad->RedrawAxis();
    if(r == 0) g.text(c, r, 0.10, cName[c], 0.070, 62);
    if(r == 1 && c == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin(), fT = 1. - gPad->GetTopMargin();
      TLegend *lg = new TLegend(fL + 0.04*fW, fT - 0.30, fL + fW, fT - 0.02);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
      for(int v = 0; v < NV; v++) lg->AddEntry(leg[v], lab[v], "p");
      lg->Draw();
    }
    if(r == 2 && c == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin(), fT = 1. - gPad->GetTopMargin();
      TLegend *lg = new TLegend(fL + 0.04*fW, fT - 0.16, fL + fW, fT - 0.02);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
      lg->AddEntry(legBox, "nominal total syst.", "f"); lg->Draw();
    }
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.012, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90);
    const double ih = (1. - g.bm - g.tm)/3.;
    t.DrawLatex(0.022, g.bm + 2.5*ih, "#it{R}_{Z}^{#it{b}}");
    t.DrawLatex(0.022, g.bm + 1.5*ih, "#it{R}_{Z}^{#it{b}} / #it{R}_{Z}^{incl}");
    t.DrawLatex(0.022, g.bm + 0.5*ih, "variant / nominal"); }
  g.cmsLabel(cv, "Internal", "pp, PbPb (5.02 TeV)   PF jets, |#eta| < 1.6", 1.0);
  const TString dir = Form("%s/figures/fullChain_PF_MBcaloMatched/14_fileTag/", repo); gSystem->mkdir(dir, true);
  savePdfTight(cv, dir + "bJetRZ_doubleRatio_7bins_gsVariants.pdf");
}
