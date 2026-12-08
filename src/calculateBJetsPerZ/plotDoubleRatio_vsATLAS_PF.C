// This analysis's double ratio R_Z(b) / R_Z(inclusive) (PF "MBcaloMatched"
// chain, bJetsPerZSys_PF_PbPb.C's h_nom_bOverIncl_PbPbOverPP_C<n>) against the
// ATLAS b-jet / inclusive-jet R_AA ratio (arXiv:2204.13530 Figure 11, R = 0.2,
// |y| < 2.1; headers/publishedData/ATLAS_bOverInclRAA_2204_13530.h), on one
// figure: four panels sharing their borders, peripheral (left) to central
// (right), as the talk's results figures (gridPads.h row layout). Created
// 2026-10-09 (user) from plotBJetRZ_vsATLAS_PF.C and plotDoubleRatio_bOverIncl_PF.C.
//
// Centrality classes differ: ATLAS has 0-20 / 20-50 / 50-80%. Each panel shows
// the ATLAS class(es) covering it: 0-10% <- 0-20%; 10-30% <- 0-20% and 20-50%;
// 30-50% <- 20-50%; 50-80% <- 50-80%. Not like for like beyond the classes:
// N_Z vs <T_AA> normalization (which cancels in both ratios up to the Z and
// T_AA uncertainties), jet R 0.4 vs 0.2, |eta| < 1.6 vs |y| < 2.1.
// This analysis is drawn over 80-200 GeV, its reported range; the ATLAS
// 200-290 GeV bin lies outside the frame.
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q plotDoubleRatio_vsATLAS_PF.C                 // reverse unfolding (nominal)
//   root -l -b -q 'plotDoubleRatio_vsATLAS_PF.C("bayes")'
// Output: figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/doubleRatio_vsATLAS_PF_MBcaloMatched_JEUppCorr_reverseUnfold_row.pdf
//         (08_PbPbBChain/..._row.pdf for the Bayes file)
//
// LIDO (2026-10-15, user): the LIDO band that ATLAS draws in the same figure, the
// model's b-jet / LIGHT-jet R_AA ratio (headers/publishedData/LIDO_RAA_ATLAS_2204_13530.h,
// bOverLight_*, digitized from Fig. 11, no HEPData), one band per ATLAS class
// shown, in that class's colour. Width = mu_min 1.3-1.8 piT (upper edge 1.3 piT),
// not an uncertainty. R = 0.2 and the ATLAS classes, like the ATLAS points; the
// denominator is light jets, not inclusive (no LIDO inclusive curve is published
// here). Second argument false leaves it out (_noLIDO in the name).
//   root -l -b -q 'plotDoubleRatio_vsATLAS_PF.C("reverseUnfold",false)'
// atlas = false (2026-10-15, user): this analysis vs LIDO only, no ATLAS points
// (_noATLAS in the name); the ATLAS-class mapping still picks the LIDO band(s).
//   root -l -b -q 'plotDoubleRatio_vsATLAS_PF.C("reverseUnfold",true,false)'
// variant "reverseUnfold_ATLASCent" (2026-10-15, user): this analysis IN THE ATLAS classes
// (reverseUnfoldSys_ATLASCent_PF.C: approximate, systematics borrowed), three panels
// 50-80 / 20-50 / 0-20%, each against the same ATLAS / LIDO class.
//   root -l -b -q 'plotDoubleRatio_vsATLAS_PF.C("reverseUnfold_ATLASCent",true,false)'

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TGraphAsymmErrors.h"
#include "TMath.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/publishedData/ATLAS_bOverInclRAA_2204_13530.h"
#include "../../headers/publishedData/LIDO_RAA_ATLAS_2204_13530.h"

const double dvaPtMin = 80., dvaPtMax = 300., dvaYMax = 2.8;
const char *dvaCls[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
const char *dvaClsATLAS[3] = {"0-20%", "20-50%", "50-80%"};   // variant reverseUnfold_ATLASCent
const int dvaAtlas[4][2] = {{0, -1}, {0, 1}, {1, -1}, {2, -1}};   // ATLAS classes per panel, -1 = none
const char *dvaAtlasHex[3]  = {"#0072B2", "#009E73", "#CC79A7"};
const int   dvaAtlasMark[3] = {markOpenSquare, markOpenDiamond, markOpenCircle};

// fileTag (last argument, 2026-10-21): Bayes b file AND inclusive file
// ..._JEUppCorr<fileTag>.root, e.g. the deck chain "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch"
// or its event-count-stitch version "_noFlatJEU_fakeGeoOnly_evtCountStitch_noRecoFloor_normSep_noStitch";
// figures in figures/fullChain_PF_MBcaloMatched/14_fileTag/ with the tag in the name.
void plotDoubleRatio_vsATLAS_PF(const char *variant = "reverseUnfold", bool lido = true, bool atlas = true, TString fileTag = ""){
  if(fileTag != "") variant = "bayes";
  if(TString(variant) == "bayes") variant = "";
  initPlotStyle();
  const bool atlasCent = TString(variant) == "reverseUnfold_ATLASCent";   // 2026-10-15: our result in the ATLAS classes
  const bool rev = TString(variant) == "reverseUnfold" || TString(variant) == "genFit" || atlasCent;
  if(TString(variant) != "" && !rev){ printf("ERROR: variant is \"\", bayes, reverseUnfold, reverseUnfold_ATLASCent or genFit\n"); return; }
  const int nPan = atlasCent ? 3 : 4;
  int panAtlas[4][2]; const char *panCls[4];
  for(int p = 0; p < 4; p++){ panAtlas[p][0] = atlasCent ? (p < 3 ? p : -1) : dvaAtlas[p][0]; panAtlas[p][1] = atlasCent ? -1 : dvaAtlas[p][1]; panCls[p] = atlasCent ? (p < 3 ? dvaClsATLAS[p] : "") : dvaCls[p]; }
  const TString inPath = fileTag != "" ? "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root" : rev ? TString(Form("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%s.root", variant)) : TString("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root");
  const char *oDir; oDir = rev ? (TString(variant) == "genFit" ? "../../figures/fullChain_PF_MBcaloMatched/13_genFit/" : "../../figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/") : "../../figures/fullChain_PF_MBcaloMatched/08_PbPbBChain/";
  if(fileTag != "") oDir = "../../figures/fullChain_PF_MBcaloMatched/14_fileTag/";
  gSystem->mkdir(oDir, true);
  TFile *f = TFile::Open(inPath);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", inPath.Data()); return; }

  TCanvas *cv = new TCanvas("cvDRvA", "", atlasCent ? 1550 : 2000, 600);
  GridPads g = makeGridPads(cv, nPan, 1, 0.06, 0.015, 0.17, 0.11);
  const double ts = 0.072, ts2 = 0.057;
  const int colM = TColor::GetColor(hexCorrected);
  TH1D *legM = nullptr; TGraphAsymmErrors *legA[3] = {nullptr, nullptr, nullptr}; TGraph *legL[3] = {nullptr, nullptr, nullptr};
  for(int c = 1; c <= nPan; c++){
    const int ix = nPan - c, iy = 0;   // 50-80% left ... 0-10% (0-20%) right
    TH1D *h = nullptr, *s = nullptr;
    f->GetObject(Form("h_nom_bOverIncl_PbPbOverPP_C%d", c), h); f->GetObject(Form("h_sysRel_total_bOverIncl_PbPbOverPP_C%d", c), s);
    if(!h || !s){ printf("ERROR: C%d double ratio missing\n", c); return; }
    h = (TH1D*) h->Clone(Form("drva_%d", c)); h->SetDirectory(nullptr);

    g.at(ix, iy)->cd();
    TH1F *fr = gPad->DrawFrame(dvaPtMin, 0., dvaPtMax, dvaYMax); g.styleFrame(fr, ix, iy, 0.065);
    TLine *one = new TLine(dvaPtMin, 1., dvaPtMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();

    // LIDO b / light band per ATLAS class shown, under everything; nodes 75-260 GeV,
    // edges interpolated linearly onto the frame so the fill stays inside it
    std::vector<TGraph*> glp;   // this panel's bands
    for(int k = 0; k < 2 && lido; k++){
      const int a = panAtlas[c-1][k]; if(a < 0) continue;
      auto at = [](const double *e, double x){
        int i = 0; while(i < lidoRAA::nPt - 2 && x > lidoRAA::pt[i+1]) i++;
        return e[i] + (e[i+1] - e[i])*(x - lidoRAA::pt[i])/(lidoRAA::pt[i+1] - lidoRAA::pt[i]); };
      std::vector<double> xs = {dvaPtMin};
      for(int i = 0; i < lidoRAA::nPt; i++) if(lidoRAA::pt[i] > dvaPtMin && lidoRAA::pt[i] < dvaPtMax) xs.push_back(lidoRAA::pt[i]);
      xs.push_back(dvaPtMax);
      const int n = xs.size();
      TGraph *bl = new TGraph(2*n);
      for(int i = 0; i < n; i++){ bl->SetPoint(i, xs[i], at(lidoRAA::bOverLight_mu18[a], xs[i])); bl->SetPoint(2*n - 1 - i, xs[i], at(lidoRAA::bOverLight_mu13[a], xs[i])); }
      const int col = TColor::GetColor(dvaAtlasHex[a]);
      bl->SetFillColorAlpha(col, 0.35); bl->SetLineColor(col); bl->Draw("F");
      if(!legL[a]) legL[a] = bl;
      glp.push_back(bl);
    }
    // this analysis: filled boxes under everything else
    for(int i = 1; i <= h->GetNbinsX(); i++){
      double lo = h->GetBinLowEdge(i), hi = lo + h->GetBinWidth(i), y = h->GetBinContent(i), r = s->GetBinContent(i);
      if(y <= 0. || r <= 0. || lo < dvaPtMin - 1e-6 || hi > dvaPtMax + 1e-6){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); continue; }
      TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(colM, 0.30); bx->SetLineColor(colM); bx->Draw();
    }
    // ATLAS: open boxes (outline), open markers, stat. bars; bins inside the frame only
    for(int k = 0; k < 2 && atlas; k++){
      const int a = panAtlas[c-1][k]; if(a < 0) continue;
      const int col = TColor::GetColor(dvaAtlasHex[a]);
      TGraphAsymmErrors *ga = new TGraphAsymmErrors();
      for(int i = 0; i < atlasBOverIncl::nPt; i++){
        const double lo = atlasBOverIncl::ptEdges[i], hi = atlasBOverIncl::ptEdges[i+1];
        if(hi > dvaPtMax + 1e-6) continue;
        const double x = 0.5*(lo + hi), y = atlasBOverIncl::ratio[a][i];
        TBox *bx = new TBox(lo, y - atlasBOverIncl::sysLo[a][i], hi, y + atlasBOverIncl::sysHi[a][i]);
        bx->SetFillStyle(0); bx->SetLineColor(col); bx->SetLineWidth(2); bx->Draw();
        const int n = ga->GetN(); ga->SetPoint(n, x, y); ga->SetPointError(n, 0., 0., atlasBOverIncl::stat[a][i], atlasBOverIncl::stat[a][i]);
      }
      ga->SetMarkerStyle(dvaAtlasMark[a]); ga->SetMarkerColor(col); ga->SetLineColor(col); ga->SetLineWidth(2);
      ga->SetMarkerSize(dvaAtlasMark[a] == markOpenDiamond ? 2.0 : 1.4);
      ga->Draw("P same");
      if(!legA[a]) legA[a] = ga;
    }
    // without ATLAS, the LIDO bands on top of this analysis's boxes, outlined
    if(!atlas) for(auto bl : glp){ bl->SetFillColorAlpha(bl->GetLineColor(), 0.55); bl->SetLineWidth(2); bl->Draw("F"); bl->Draw("L"); }
    styleH(h, hexData, markFilledCircle, 1.4); h->Draw("E1 X0 same");
    if(c == 1) legM = h;

    g.text(ix, iy, 0.10, Form("PbPb %s / pp", panCls[c-1]), ts);
    if(ix == 1){ g.text(ix, iy, 0.58, "anti-#it{k}_{T} #it{R} = 0.4 PF jets", ts2); g.text(ix, iy, 0.66, "|#it{#eta}^{jet}| < 1.6", ts2); }
    if(ix == 2 && atlas){ g.text(ix, iy, 0.58, "ATLAS: #it{R} = 0.2, |#it{y}| < 2.1", ts2); g.text(ix, iy, 0.66, "EPJC 83 (2023) 438", ts2); }
    if(ix == 2 && !atlas && lido){ g.text(ix, iy, 0.58, "LIDO: #it{R} = 0.2, |#it{y}| < 2.1", ts2); g.text(ix, iy, 0.66, "#it{#mu}_{min} = 1.3-1.8#piT", ts2); }
  }
  // legend in the 50-80% panel's upper part (its data sit near unity)
  g.at(0, 0)->cd();
  TLegend *lg = makeLegend(0.28, atlas ? 0.56 : 0.70, 0.78, 0.76, 0.046);   // one entry without ATLAS
  TH1D *lM = (TH1D*) legM->Clone("legDRvA"); lM->SetFillColorAlpha(colM, 0.30); lM->SetLineColor(colM);
  lg->AddEntry(lM, "this analysis, #it{R}_{Z}", "pf");
  for(int a = 0; a < 3; a++) if(legA[a]) lg->AddEntry(legA[a], Form("ATLAS %s, #it{R}_{AA}", atlasBOverIncl::clsLabel[a]), "pe");
  lg->Draw();
  if(lido){   // LIDO entries in the 30-50% panel's upper part, above its points
    g.at(1, 0)->cd();
    TLegend *ll = makeLegend(0.06, 0.57, 0.80, 0.77, 0.046);
    for(int a = 0; a < 3; a++) if(legL[a]) ll->AddEntry(legL[a], Form("LIDO #it{b} / light, %s", lidoRAA::clsLabel[a]), "f");
    ll->Draw();
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "#it{R}^{#it{b}} / #it{R}^{incl}", 0.062, 0.016, 0.035);
  g.cmsLabel(cv, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.6);
  if(atlasCent){ cv->cd(); TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.036); la.SetTextAlign(21);
    la.DrawLatex(0.605, 0.915, "ATLAS classes, approximate: MC mixed, syst. borrowed"); }
  savePdfTight(cv, Form("%sdoubleRatio_vsATLAS_PF_MBcaloMatched_JEUppCorr%s%s%s_row.pdf", oDir, rev ? Form("_%s", variant) : fileTag.Data(), lido ? "" : "_noLIDO", atlas ? "" : "_noATLAS"));
}
