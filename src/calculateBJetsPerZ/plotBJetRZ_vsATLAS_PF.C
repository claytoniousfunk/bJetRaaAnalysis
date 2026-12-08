// This analysis's b-jet R_Z (b jets per N_Z, PbPb / pp; PF "MBcaloMatched" chain)
// against the ATLAS b-jet R_AA (arXiv:2204.13530, R = 0.2, |y| < 2.1), one panel
// per coarse class of this analysis. Created 2026-10-08 from plotRZ_bVsInclusive_PF.C.
//
// Centrality classes differ: ATLAS has 0-20 / 20-50 / 50-80%. Each panel shows
// the ATLAS class(es) covering it: 0-10% <- 0-20%; 10-30% <- 0-20% and 20-50%
// (it straddles their boundary); 30-50% <- 20-50%; 50-80% <- 50-80%.
//
// NOT like for like, beyond the classes: R_Z normalises by N_Z, R_AA by <T_AA>
// and luminosity; jet R 0.4 here vs 0.2; |eta| < 1.6 vs |y| < 2.1; muon-tagged
// b jets in both, with different purity methods. The ATLAS normalisation
// uncertainty (box at unity in their figure) is drawn as a box at the right edge.
//
// inputs  rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root
//           h_nom_b_PbPbOverPP_C<n> (stat. = bin errors), h_sysRel_total_b_PbPbOverPP_C<n>
//         headers/publishedData/ATLAS_bJetRAA_2204_13530.h (extracted from their Fig. 10)
// This analysis is drawn over 80-200 GeV, its reported range in the other figures.
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q plotBJetRZ_vsATLAS_PF.C
//   root -l -b -q 'plotBJetRZ_vsATLAS_PF.C(true)'   // inclusive jets instead
// variant "reverseUnfold" (2026-10-08): the b side from
// bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold.root (reverseUnfoldSys_PF.C:
// PbPb event-weighted response, pp offline reweight, no closure-bias uncertainty);
// figures in 12_reverseUnfold/ with _reverseUnfold in the name. Default unchanged.
//   root -l -b -q 'plotBJetRZ_vsATLAS_PF.C(false,"reverseUnfold")'
//
// LIDO (2026-10-15, user): the LIDO b-jet band that ATLAS compares with in the same
// figure (headers/publishedData/LIDO_RAA_ATLAS_2204_13530.h, digitized, no HEPData),
// one band per ATLAS class shown, filled in that class's colour. R = 0.2 and the
// ATLAS classes, like the ATLAS points. Width = mu_min 1.3-1.8 piT, not an error.
// b jets only; third argument false leaves it out (_noLIDO in the name). With it the
// frame goes to 1.8 (was 1.6) so the legend clears the points; mu_min is noted once
// per panel. ATLAS boxes are cut at the frame edge (their 200-290 GeV bin drew outside).
//   root -l -b -q 'plotBJetRZ_vsATLAS_PF.C(false,"reverseUnfold",false)'
// atlas = false (2026-10-15, user): this analysis vs LIDO only, the ATLAS points,
// boxes and normalisation boxes left out (_noATLAS in the name); the panels keep
// the ATLAS-class mapping, which picks the LIDO band(s) shown.
//   root -l -b -q 'plotBJetRZ_vsATLAS_PF.C(false,"reverseUnfold",true,false)'
//
// variant "reverseUnfold_ATLASCent" (2026-10-15, user): this analysis IN THE ATLAS CLASSES
// (reverseUnfoldSys_ATLASCent_PF.C: approximate, MC mixed for 0-20 / 20-50%, systematics
// borrowed), three panels, each against the same ATLAS / LIDO class.
//   root -l -b -q 'plotBJetRZ_vsATLAS_PF.C(false,"reverseUnfold_ATLASCent",true,false)'
//
// inclusive = true (2026-10-08): this analysis's inclusive R_Z
// (inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root, h_nom_PbPbOverPP_C<n>_incl,
// drawn 80-280 GeV) against the ATLAS inclusive-jet R_AA of the same figure,
// whose stat. bars sit inside the markers (< 0.023) and are not drawn.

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
#include "../../headers/publishedData/ATLAS_bJetRAA_2204_13530.h"
#include "../../headers/publishedData/LIDO_RAA_ATLAS_2204_13530.h"

const char *vaPath     = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root";
const char *vaPathIncl = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root";
const char *vaOutDir = "../../figures/fullChain_PF_MBcaloMatched/08_PbPbBChain/";
const double vaMineMin = 80., vaMineMax = 300.;   // this analysis's reported range (b jets)
const double vaMineMaxIncl = 280.;                 // inclusive: last edge inside the frame
const double vaXmin = 80., vaXmax = 300.;   // 300 since 2026-12-04 (user: b-jet results reported at 80-300 GeV); 200 before   // 2026-10-09 (user): reported at 80-200 GeV; was 300
const char *vaCls[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
const char *vaClsATLAS[3] = {"0-20%", "20-50%", "50-80%"};   // variant reverseUnfold_ATLASCent
// ATLAS classes per panel (index into atlasBRAA), -1 = none
const int vaAtlas[4][2] = {{0, -1}, {0, 1}, {1, -1}, {2, -1}};
// one colour and marker per ATLAS class, the same in every panel
const char *vaAtlasHex[3]  = {"#0072B2", "#009E73", "#CC79A7"};
const int   vaAtlasMark[3] = {markOpenSquare, markOpenDiamond, markOpenCircle};
const char *hexMine = "#D55E00";

// fileTag (last argument, 2026-10-21): Bayes b file AND inclusive file
// ..._JEUppCorr<fileTag>.root, e.g. the deck chain "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch"
// or its event-count-stitch version "_noFlatJEU_fakeGeoOnly_evtCountStitch_noRecoFloor_normSep_noStitch";
// figures in figures/fullChain_PF_MBcaloMatched/14_fileTag/ with the tag in the name.
void plotBJetRZ_vsATLAS_PF(bool inclusive = false, const char *variant = "reverseUnfold", bool lido = true, bool atlas = true, TString fileTag = ""){
  if(fileTag != "") variant = "bayes";
  // default since 2026-10-09 (user): the reverse unfolding is the nominal b unfolding; "bayes" = the Bayes file
  if(TString(variant) == "bayes") variant = "";
  initPlotStyle();
  const bool atlasCent = TString(variant) == "reverseUnfold_ATLASCent";   // 2026-10-15: our result in the ATLAS classes
  const bool rev = TString(variant) == "reverseUnfold" || TString(variant) == "genFit" || atlasCent;   // genFit added 2026-10-09
  if(TString(variant) != "" && (!rev || inclusive)){ printf("ERROR: variant is \"\", reverseUnfold, reverseUnfold_ATLASCent or genFit (b jets only)\n"); return; }
  const TString pathS = fileTag != "" ? TString("../../rootFiles/systematics/") + (inclusive ? "inclJetsPerZSys" : "bJetsPerZSys") + "_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root" : inclusive ? TString(vaPathIncl) : rev ? TString(Form("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%s.root", variant)) : TString(vaPath); const char *path = pathS.Data();
  const char *oDir; oDir = rev ? (TString(variant) == "genFit" ? "../../figures/fullChain_PF_MBcaloMatched/13_genFit/" : "../../figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/") : vaOutDir;
  if(fileTag != "") oDir = "../../figures/fullChain_PF_MBcaloMatched/14_fileTag/";
  gSystem->mkdir(oDir, true);
  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }
  const double mineMax = inclusive ? vaMineMaxIncl : vaMineMax;
  const bool drawLido = lido && !inclusive;
  const char *jetTxt = inclusive ? "inclusive-jet" : "#it{b}-jet";
  // ATLAS classes: three panels, each against the same class (file C1..C3; C4 = 0-80% not drawn)
  const int nPan = atlasCent ? 3 : 4;
  int panAtlas[4][2]; const char *panCls[4];
  for(int p = 0; p < 4; p++){ panAtlas[p][0] = atlasCent ? (p < 3 ? p : -1) : vaAtlas[p][0]; panAtlas[p][1] = atlasCent ? -1 : vaAtlas[p][1]; panCls[p] = atlasCent ? (p < 3 ? vaClsATLAS[p] : "") : vaCls[p]; }
  TCanvas *cv = new TCanvas("cvVA", "", atlasCent ? 520*3 : 520*2, atlasCent ? 460 : 460*2);
  cv->Divide(atlasCent ? 3 : 2, atlasCent ? 1 : 2, 0.001, 0.001);
  for(int c = 1; c <= nPan; c++){
    TH1D *h = nullptr, *s = nullptr;
    if(inclusive){ f->GetObject(Form("h_nom_PbPbOverPP_C%d_incl", c), h); f->GetObject(Form("h_sysRel_total_PbPbOverPP_C%d_incl", c), s); }
    else         { f->GetObject(Form("h_nom_b_PbPbOverPP_C%d", c), h);    f->GetObject(Form("h_sysRel_total_b_PbPbOverPP_C%d", c), s); }
    if(!h || !s){ printf("ERROR: R_Z for C%d missing\n", c); return; }
    h = (TH1D*) h->Clone(Form("mine_%d", c)); h->SetDirectory(nullptr);

    cv->cd(c);
    gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
    TH1F *fr = gPad->DrawFrame(vaXmin, 0., vaXmax, drawLido ? 1.8 : 1.6);   // 1.8: room for the LIDO legend rows above the points
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle(Form("%s #it{R}_{Z} / #it{R}_{AA}", jetTxt));
    fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
    fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.3);
    TLine *one = new TLine(vaXmin, 1., vaXmax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();

    // LIDO b-jet band per ATLAS class shown, under everything else; nodes 75-260 GeV,
    // edges interpolated linearly onto the frame so the fill stays inside it
    std::vector<TGraph*> gl;
    for(int k = 0; k < 2 && drawLido; k++){
      const int a = panAtlas[c-1][k]; if(a < 0) continue;
      auto at = [](const double *e, double x){
        int i = 0; while(i < lidoRAA::nPt - 2 && x > lidoRAA::pt[i+1]) i++;
        return e[i] + (e[i+1] - e[i])*(x - lidoRAA::pt[i])/(lidoRAA::pt[i+1] - lidoRAA::pt[i]); };
      std::vector<double> xs = {vaXmin};
      for(int i = 0; i < lidoRAA::nPt; i++) if(lidoRAA::pt[i] > vaXmin && lidoRAA::pt[i] < vaXmax) xs.push_back(lidoRAA::pt[i]);
      xs.push_back(vaXmax);
      const int n = xs.size();
      TGraph *b = new TGraph(2*n);
      for(int i = 0; i < n; i++){ b->SetPoint(i, xs[i], at(lidoRAA::b_mu13[a], xs[i])); b->SetPoint(2*n - 1 - i, xs[i], at(lidoRAA::b_mu18[a], xs[i])); }
      const int col = TColor::GetColor(vaAtlasHex[a]);
      b->SetFillColorAlpha(col, 0.25); b->SetLineColor(col); b->Draw("F");
      gl.push_back(b);
    }

    // ATLAS: open boxes (outline only) and open markers, stat. bars
    std::vector<TGraphAsymmErrors*> ga;
    for(int k = 0; k < 2 && atlas; k++){
      const int a = panAtlas[c-1][k]; if(a < 0) continue;
      const int col = TColor::GetColor(vaAtlasHex[a]);
      TGraphAsymmErrors *g = new TGraphAsymmErrors();
      for(int i = 0; i < atlasBRAA::nPt; i++){
        const double lo = atlasBRAA::ptEdges[i], hi = atlasBRAA::ptEdges[i+1], x = 0.5*(lo + hi);
        const double y  = inclusive ? atlasBRAA::inclRaa[a][i]   : atlasBRAA::raa[a][i];
        const double sl = inclusive ? atlasBRAA::inclSysLo[a][i] : atlasBRAA::sysLo[a][i];
        const double sh = inclusive ? atlasBRAA::inclSysHi[a][i] : atlasBRAA::sysHi[a][i];
        const double st = inclusive ? 0. : atlasBRAA::stat[a][i];   // inclusive: inside the marker
        if(lo >= vaXmax) continue;   // TBox is not clipped by the frame: the 200-290 GeV bin drew outside it
        TBox *bx = new TBox(lo, y - sl, TMath::Min(hi, vaXmax), y + sh);
        bx->SetFillStyle(0); bx->SetLineColor(col); bx->SetLineWidth(2); bx->Draw();
        g->SetPoint(i, x, y); g->SetPointError(i, 0., 0., st, st);
      }
      // normalisation uncertainty at unity, right edge (one slot per ATLAS class shown)
      TBox *nb = new TBox(vaXmax - 6. - 7.*k, atlasBRAA::normLo[a], vaXmax - 1. - 7.*k, atlasBRAA::normHi[a]);
      nb->SetFillColorAlpha(col, 0.5); nb->SetLineColor(col); nb->Draw();
      g->SetMarkerStyle(vaAtlasMark[a]); g->SetMarkerColor(col); g->SetLineColor(col); g->SetMarkerSize(vaAtlasMark[a] == markOpenDiamond ? 1.9 : 1.3); g->SetLineWidth(2);   // ROOT's diamond draws small
      ga.push_back(g);
    }

    // this analysis: filled boxes, filled circles
    const int colM = TColor::GetColor(hexMine);
    for(int i = 1; i <= h->GetNbinsX(); i++){
      double lo = h->GetBinLowEdge(i), hi = lo + h->GetBinWidth(i), y = h->GetBinContent(i), r = s->GetBinContent(i);
      if(y <= 0. || r <= 0. || lo < vaMineMin - 1e-6 || lo >= mineMax - 1e-6){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); continue; }
      TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(colM, 0.30); bx->SetLineColor(colM); bx->Draw();
    }
    for(auto g : ga) g->Draw("P same");
    // without ATLAS the bands would sit hidden under this analysis's boxes: redraw
    // them on top, more opaque and outlined (markers still drawn last)
    if(!atlas) for(auto b : gl){ b->SetFillColorAlpha(b->GetLineColor(), 0.55); b->SetLineWidth(2); b->Draw("F"); b->Draw("L"); }
    styleH(h, hexMine, markFilledCircle, 1.2); h->Draw("E1 X0 same");

    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
    la.DrawLatex(0.17, 0.935, Form("%s (this analysis)", panCls[c-1]));
    TLegend *lg = makeLegend(0.17, 0.89 - 0.055*(1 + ga.size() + gl.size()), 0.95, 0.89, 0.040);
    lg->AddEntry(h, Form("%s #it{R}_{Z}, PF #it{R} = 0.4%s", jetTxt, rev ? (TString(variant) == "genFit" ? ", forward folding" : ", reverse unfolding") : ""), "pe");
    for(int k = 0; k < (int) ga.size(); k++){
      const int a = panAtlas[c-1][k];
      lg->AddEntry(ga[k], Form("ATLAS %s #it{R}_{AA}, #it{R} = 0.2, %s", jetTxt, atlasBRAA::clsLabel[a]), "pe");
    }
    for(int k = 0; k < (int) gl.size(); k++)
      lg->AddEntry(gl[k], Form("LIDO #it{b}-jet, #it{R} = 0.2, %s", lidoRAA::clsLabel[panAtlas[c-1][k]]), "f");
    lg->Draw();
    if(!gl.empty()){ TLatex ln; ln.SetNDC(); ln.SetTextFont(42); ln.SetTextSize(0.038); ln.SetTextAlign(31);
      ln.DrawLatex(0.95, 0.17, "LIDO band: #mu_{min} = 1.3#piT (lower) to 1.8#piT (upper)"); }
    if(atlasCent){ TLatex ln; ln.SetNDC(); ln.SetTextFont(42); ln.SetTextSize(0.038); ln.SetTextAlign(31);
      ln.DrawLatex(0.95, 0.225, c < 3 ? "approx.: MC mixed, syst. borrowed" : "syst. from our 50-80%"); }
  }
  savePdfTight(cv, Form("%s%s_PF_MBcaloMatched_JEUppCorr%s%s%s.pdf", oDir, inclusive ? "inclRZ_vsATLAS_inclRAA" : "bJetRZ_vsATLAS_bJetRAA", rev ? Form("_%s", variant) : fileTag.Data(), (lido || inclusive) ? "" : "_noLIDO", atlas ? "" : "_noATLAS"));
}
