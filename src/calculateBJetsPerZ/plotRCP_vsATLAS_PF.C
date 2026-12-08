// This analysis's R_CP^Z over 50-80% (jets per N_Z in a class / jets per N_Z in 50-80%,
// PF MBcaloMatched, Bayes b) against an ATLAS R_CP over 50-80% DERIVED from
// arXiv:2204.13530 (R = 0.2, |y| < 2.1), which publishes R_AA but no R_CP. Created
// 2026-10-29 (user: "fresh comparisons to ATLAS ... jet RCP, bJet RCP, RCPb/RCPincl"),
// from plotBJetRZ_vsATLAS_PF.C (ATLAS drawing) and plotResults_RCPandDoubleRatio_PF.C
// (our R_CP^Z histograms, grid layout).
//
// Rows: b-jet R_CP, inclusive-jet R_CP, double ratio R_CP(b) / R_CP(incl). Columns
// 30-50%, 10-30%, 0-10% over 50-80% (peripheral left to central right). Each panel
// shows the ATLAS class(es) covering it over ATLAS 50-80%: 0-10% <- 0-20%; 10-30% <-
// 0-20% and 20-50%; 30-50% <- 20-50%.
//
// ATLAS R_CP = R_AA(class) / R_AA(50-80%), point by point (same bins):
//   b      headers/publishedData/ATLAS_bJetRAA_2204_13530.h (Fig. 10, filled points)
//   incl   same header, inclRaa (open points; stat. hidden in the markers, not drawn)
//   double ATLAS_bOverInclRAA_2204_13530.h (Fig. 11): ratio(class) / ratio(50-80%)
//   stat. and syst. of the two classes in quadrature (upper syst. = class up (+) 50-80%
//   down). ATLAS publishes no correlations, so the shared pp reference and every
//   class-correlated source are counted twice: the ATLAS boxes and bars are UPPER BOUNDS.
//   Normalization: <T_AA> of the class (+) 50-80% (Table 1: 0.96 / 2.8 / 7.2%), the
//   luminosity cancels; drawn as the ATLAS-coloured box at unity. None for the double ratio.
// Ours: rootFiles/systematics/{b,incl}JetsPerZSys_PF_MBcaloMatched_JEUppCorr<fileTag>.root,
//   h_nom_b_RCP_C<n>, h_nom_RCP_C<n>_incl, h_nom_bOverIncl_RCP_C<n> with h_sysRel_total_*
//   (boxes, the chain's correlations) and h_normRel_total_* (N_Z, the orange box at unity).
// Not like for like: R = 0.4 vs 0.2, |eta| < 1.6 vs |y| < 2.1, N_Z vs <T_AA>, different
// purity methods, and different classes. Drawn over 80-200 GeV.
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q plotRCP_vsATLAS_PF.C
// Output: figures/fullChain_PF_MBcaloMatched/14_fileTag/RCP_vsATLAS_PF_MBcaloMatched_JEUppCorr<fileTag>.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TGraphAsymmErrors.h"
#include "TColor.h"
#include "TMath.h"
#include <vector>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/publishedData/ATLAS_bJetRAA_2204_13530.h"
#include "../../headers/publishedData/ATLAS_bOverInclRAA_2204_13530.h"

void plotRCP_vsATLAS_PF(TString fileTag = "_noFlatJEU_fakeGeoOnly_csvV2loose_noRecoFloor_normSep_noStitch"){
  initPlotStyle();
  const TString bPath = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root";
  const TString iPath = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root";
  const char *oDir = "../../figures/fullChain_PF_MBcaloMatched/14_fileTag/";
  gSystem->mkdir(oDir, true);
  TFile *fb = TFile::Open(bPath), *fi = TFile::Open(iPath);
  if(!fb || fb->IsZombie() || !fi || fi->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  const double ptMin = 80., ptMax = 200.;
  const double yMax[3] = {1.6, 1.6, 2.4};
  const char *cls[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
  const int panAtlas[3][2] = {{0, -1}, {0, 1}, {1, -1}};   // ATLAS classes per our class C1..C3
  const char *atlasHex[2] = {"#0072B2", "#009E73"};          // 0-20%, 20-50% (as plotBJetRZ_vsATLAS_PF.C)
  const int   atlasMark[2] = {markOpenSquare, markOpenDiamond};
  const double taaRel[3] = {0.18/18.84, 0.15/5.41, 0.05/0.69};   // ATLAS Table 1
  const char *hexMine = "#D55E00";
  const int colM = TColor::GetColor(hexMine);
  const char *rowName[3] = {"b", "incl", "double"};

  // ATLAS R_CP of class a over 50-80% (index 2) in row r: value, stat., syst. down / up (absolute)
  auto atlasPt = [&](int r, int a, int i, double &y, double &st, double &sl, double &sh){
    namespace A = atlasBRAA;
    double yc, yp, stc, stp, slc, slp, shc, shp;
    if(r == 0){ yc = A::raa[a][i]; yp = A::raa[2][i]; stc = A::stat[a][i]; stp = A::stat[2][i]; slc = A::sysLo[a][i]; slp = A::sysLo[2][i]; shc = A::sysHi[a][i]; shp = A::sysHi[2][i]; }
    else if(r == 1){ yc = A::inclRaa[a][i]; yp = A::inclRaa[2][i]; stc = stp = 0.; slc = A::inclSysLo[a][i]; slp = A::inclSysLo[2][i]; shc = A::inclSysHi[a][i]; shp = A::inclSysHi[2][i]; }
    else {
      yc = atlasBOverIncl::ratio[a][i]; yp = atlasBOverIncl::ratio[2][i]; stc = atlasBOverIncl::stat[a][i]; stp = atlasBOverIncl::stat[2][i];
      slc = atlasBOverIncl::sysLo[a][i]; slp = atlasBOverIncl::sysLo[2][i]; shc = atlasBOverIncl::sysHi[a][i]; shp = atlasBOverIncl::sysHi[2][i]; }
    y  = yc/yp;
    st = y*sqrt(pow(stc/yc, 2) + pow(stp/yp, 2));
    sh = y*sqrt(pow(shc/yc, 2) + pow(slp/yp, 2));
    sl = y*sqrt(pow(slc/yc, 2) + pow(shp/yp, 2));
  };

  TCanvas *cv = new TCanvas("cvRCPvA", "", 1580, 1500);
  const double lm = 0.105, rm = 0.018, bm = 0.075, tm = 0.045;
  GridPads g = makeGridPads(cv, 3, 3, lm, rm, bm, tm);
  const double ts = 0.070, lab = 0.062;
  TH1D *legMine = nullptr; TGraphAsymmErrors *legA[2] = {nullptr, nullptr};

  printf("%-7s %-6s %-12s %-22s %-28s\n", "row", "class", "pT", "ours (stat, syst)", "ATLAS class: R_CP (stat, syst lo/hi)");
  for(int c = 1; c <= 3; c++){
    const int ix = 3 - c;
    for(int r = 0; r < 3; r++){
      TH1D *h = nullptr, *s = nullptr, *n = nullptr;
      if(r == 0){ fb->GetObject(Form("h_nom_b_RCP_C%d", c), h); fb->GetObject(Form("h_sysRel_total_b_RCP_C%d", c), s); fb->GetObject(Form("h_normRel_total_b_RCP_C%d", c), n); }
      if(r == 1){ fi->GetObject(Form("h_nom_RCP_C%d_incl", c), h); fi->GetObject(Form("h_sysRel_total_RCP_C%d_incl", c), s); fi->GetObject(Form("h_normRel_total_RCP_C%d_incl", c), n); }
      if(r == 2){ fb->GetObject(Form("h_nom_bOverIncl_RCP_C%d", c), h); fb->GetObject(Form("h_sysRel_total_bOverIncl_RCP_C%d", c), s); fb->GetObject(Form("h_normRel_total_bOverIncl_RCP_C%d", c), n); }
      if(!h || !s){ printf("ERROR: C%d row %s missing\n", c, rowName[r]); return; }
      h = (TH1D*) h->Clone(Form("mine_%d_%d", c, r)); h->SetDirectory(nullptr);

      g.at(ix, r)->cd();
      TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, yMax[r]); g.styleFrame(fr, ix, r, lab);
      { TLine *one = new TLine(ptMin, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw(); }

      // normalization boxes at unity, right edge: ours outermost, ATLAS class(es) to its left
      const double nr = n ? n->GetBinContent(n->FindBin(100.)) : 0.;
      if(nr > 1e-4){ TBox *nb = new TBox(ptMax - 5., 1. - nr, ptMax - 1., 1. + nr); nb->SetFillColorAlpha(colM, 0.5); nb->SetLineColor(colM); nb->Draw(); }

      // ATLAS: open boxes, open markers, stat. bars
      std::vector<TGraphAsymmErrors*> ga;
      for(int k = 0; k < 2; k++){
        const int a = panAtlas[c-1][k]; if(a < 0) continue;
        const int col = TColor::GetColor(atlasHex[a]);
        TGraphAsymmErrors *gr = new TGraphAsymmErrors();
        for(int i = 0; i < atlasBRAA::nPt; i++){
          const double lo = atlasBRAA::ptEdges[i], hi = atlasBRAA::ptEdges[i+1];
          if(lo >= ptMax) continue;
          double y, st, sl, sh; atlasPt(r, a, i, y, st, sl, sh);
          TBox *bx = new TBox(lo, y - sl, TMath::Min(hi, ptMax), TMath::Min(y + sh, yMax[r]));
          bx->SetFillStyle(0); bx->SetLineColor(col); bx->SetLineWidth(2); bx->Draw();
          gr->SetPoint(gr->GetN(), 0.5*(lo + hi), y); gr->SetPointError(gr->GetN() - 1, 0., 0., st, st);
        }
        if(r < 2){ const double an = sqrt(pow(taaRel[a], 2) + pow(taaRel[2], 2));
          TBox *nb = new TBox(ptMax - 11. - 6.*k, 1. - an, ptMax - 7. - 6.*k, 1. + an); nb->SetFillColorAlpha(col, 0.5); nb->SetLineColor(col); nb->Draw(); }
        gr->SetMarkerStyle(atlasMark[a]); gr->SetMarkerColor(col); gr->SetLineColor(col); gr->SetLineWidth(2);
        gr->SetMarkerSize(atlasMark[a] == markOpenDiamond ? 2.0 : 1.4);   // ROOT's diamond draws small
        ga.push_back(gr);
        if(!legA[a]) legA[a] = gr;
      }

      // this analysis: filled boxes, filled circles
      for(int i = 1; i <= h->GetNbinsX(); i++){
        const double lo = h->GetBinLowEdge(i), hi = lo + h->GetBinWidth(i), y = h->GetBinContent(i), rs = s->GetBinContent(i);
        if(y <= 0. || rs <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); continue; }
        TBox *bx = new TBox(lo, y*(1. - rs), hi, y*(1. + rs)); bx->SetFillColorAlpha(colM, 0.30); bx->SetLineColor(colM); bx->Draw();
        printf("%-7s %-6s %3.0f-%3.0f GeV  %.3f (%.3f, %.3f)\n", rowName[r], cls[c-1], lo, hi, y, h->GetBinError(i), y*rs);
      }
      for(int k = 0; k < 2; k++){ const int a = panAtlas[c-1][k]; if(a < 0) continue;
        for(int i = 0; i < atlasBRAA::nPt - 1; i++){ double y, st, sl, sh; atlasPt(r, a, i, y, st, sl, sh);
          printf("%-7s %-6s   ATLAS %s %5.1f-%5.1f GeV: %.3f (%.3f, -%.3f/+%.3f)\n", rowName[r], cls[c-1], atlasBRAA::clsLabel[a], atlasBRAA::ptEdges[i], atlasBRAA::ptEdges[i+1], y, st, sl, sh); } }
      for(auto gr : ga) gr->Draw("P same");
      styleH(h, hexMine, markFilledCircle, 1.3); h->Draw("E1 X0 same");
      if(!legMine) legMine = h;
      if(r == 0) g.text(ix, r, 0.10, Form("%s / 50-80%%", cls[c-1]), ts);
    }
  }

  // legend in the 30-50% column of the double-ratio row (data sit near 1)
  g.at(0, 2)->cd();
  { TLegend *lg = makeLegend(0.20, 0.72, 0.98, 0.97, 0.042);
    TH1D *lM = (TH1D*) legMine->Clone("legRCPvA"); lM->SetFillColorAlpha(colM, 0.30); lM->SetLineColor(colM);
    lg->AddEntry(lM, "this analysis, #it{R} = 0.4", "pf");
    for(int a = 0; a < 2; a++) if(legA[a]) lg->AddEntry(legA[a], Form("ATLAS %s / 50-80%%, #it{R} = 0.2", atlasBRAA::clsLabel[a]), "p");
    lg->Draw(); }
  g.at(2, 2)->cd();
  { TLatex nt; nt.SetNDC(); nt.SetTextFont(42); nt.SetTextSize(0.040); nt.SetTextAlign(13);
    nt.DrawLatex(0.06, 0.95, "ATLAS: #it{R}_{AA}(class) / #it{R}_{AA}(50-80%)");
    nt.DrawLatex(0.06, 0.87, "arXiv:2204.13530, uncert. in quadrature"); }

  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034);
  t.SetTextAlign(21); t.DrawLatex(lm + (1. - lm - rm)/2., 0.018, "#it{p}_{T}^{jet} (GeV)");
  const double ih = (1. - bm - tm)/3.;
  t.SetTextAngle(90); t.SetTextSize(0.036);
  t.DrawLatex(0.045, 1. - tm - ih/2.,   "#it{b}-jet #it{R}_{CP}");
  t.DrawLatex(0.045, 1. - tm - 1.5*ih,  "inclusive-jet #it{R}_{CP}");
  t.DrawLatex(0.045, bm + ih/2.,        "#it{R}_{CP}^{#it{b}} / #it{R}_{CP}^{incl}");
  g.cmsLabel(cv, "Internal", "PbPb 1.72 nb^{-1} (5.02 TeV)", 1.0);
  savePdfTight(cv, Form("%sRCP_vsATLAS_PF_MBcaloMatched_JEUppCorr%s.pdf", oDir, fileTag.Data()));
}
