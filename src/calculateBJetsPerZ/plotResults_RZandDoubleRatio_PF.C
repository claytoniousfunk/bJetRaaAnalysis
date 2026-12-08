// The talk's results figure (2026-10-12, user): one connected figure, four
// columns of coarse classes peripheral (left) to central (right), two rows
// sharing their borders -- top R_Z of b jets and inclusive jets (as
// plotRZ_bVsInclusive_PF.C), bottom the double ratio R_Z(b) / R_Z(inclusive)
// (as plotDoubleRatio_bOverIncl_PF.C). Same points and boxes as those two
// macros' row figures; recomputes nothing. PF "MBcaloMatched" chain, the b
// side from the reverse-unfolding file (variant "reverseUnfold", nominal) or
// the Bayes file ("bayes").
//
// inputs  rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr[_<variant>].root
//           h_nom_b_PbPbOverPP_C<n>, h_sysRel_total_b_PbPbOverPP_C<n>,
//           h_nom_bOverIncl_PbPbOverPP_C<n>, h_sysRel_total_bOverIncl_PbPbOverPP_C<n>
//         rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root
//           h_nom_PbPbOverPP_C<n>_bjet, h_sysRel_total_PbPbOverPP_C<n>_bjet (the b-jet binning, 2026-12-07 user; _incl before)
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q plotResults_RZandDoubleRatio_PF.C
// Output: figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/results_RZ_doubleRatio_PF_MBcaloMatched_JEUppCorr_reverseUnfold.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TMath.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

// fileTag (last argument, 2026-10-21): Bayes b file AND inclusive file
// ..._JEUppCorr<fileTag>.root, e.g. the deck chain "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch"
// or its event-count-stitch version "_noFlatJEU_fakeGeoOnly_evtCountStitch_noRecoFloor_normSep_noStitch";
// figures in figures/fullChain_PF_MBcaloMatched/14_fileTag/ with the tag in the name.
// 3rd arg ptMaxArg (2026-12-03, user): upper edge of the drawn range, 300 = the nominal since 2026-12-04; != 300 adds _to<ptMax> to the figure name
void plotResults_RZandDoubleRatio_PF(const char *variant = "reverseUnfold", TString fileTag = "", double ptMaxArg = 300.){
  if(fileTag != "") variant = "bayes";
  if(TString(variant) == "bayes") variant = "";
  initPlotStyle();
  const bool rev = TString(variant) == "reverseUnfold" || TString(variant) == "genFit";
  if(TString(variant) != "" && !rev){ printf("ERROR: variant is \"\", bayes, reverseUnfold or genFit\n"); return; }
  const TString bPath = rev ? TString(Form("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%s.root", variant)) : TString("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root");
  const TString inclPathS = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root";
  const char *inclPath = inclPathS.Data();
  const char *oDir; oDir = rev ? (TString(variant) == "genFit" ? "../../figures/fullChain_PF_MBcaloMatched/13_genFit/" : "../../figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/") : "../../figures/fullChain_PF_MBcaloMatched/08_PbPbBChain/";
  const TString bPathT = fileTag != "" ? "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root" : bPath;
  if(fileTag != "") oDir = "../../figures/fullChain_PF_MBcaloMatched/14_fileTag/";
  gSystem->mkdir(oDir, true);
  TFile *fb = TFile::Open(bPathT), *fi = TFile::Open(inclPath);
  if(!fb || fb->IsZombie() || !fi || fi->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  const double ptMin = 80., ptMax = ptMaxArg, yMaxRZ = 1.5, yMaxDR = 2.4;
  const double xFr = 80.;   // frame start; normalization boxes left of 80 GeV drawn 2026-12-07 and removed the same day (user)
  const char *cls[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
  // b (and the double ratio) red, inclusive blue: the CMS colour-blind-safe (Petroff) palette (user, 2026-11-11, chosen over
  // Okabe-Ito vermillion / blue and violet / grey; was dark orange #C87800 with Okabe-Ito blue #0072B2 from 2026-10-21)
  // b jets (and the double ratio) black points with gray boxes, inclusive blue (Petroff #5790FC), the same in the R_Z
  // and R_CP figures (user, 2026-11-17; R_Z was Petroff red #E42536, R_CP dark orange #C87800 with Okabe-Ito blue #0072B2)
  // inclusive Okabe-Ito blue since 2026-12-07 (user; Petroff #5790FC before)
  const char *hexB = hexData, *hexIncl = "#0072B2", *hexBBox = "#808080";
  const double aOr = 0.45;   // gray-box opacity
  const int colB = TColor::GetColor(hexBBox), colI = TColor::GetColor(hexIncl), colR = TColor::GetColor(hexBBox);   // boxes of b and the double ratio gray

  TCanvas *cv = new TCanvas("cvRes", "", 2000, 1100);
  const double lm = 0.085, rm = 0.015, bm = 0.095, tm = 0.060;   // lm widened 2026-10-12 so the larger y titles clear the tick labels
  GridPads g = makeGridPads(cv, 4, 2, lm, rm, bm, tm);
  const double ts = 0.070, ts2 = 0.056, lab = 0.062;
  TH1D *legB = nullptr, *legI = nullptr, *legR = nullptr;

  auto drawBoxes = [&](TH1D *v, TH1D *s, int col, double alpha = 0.30){   // boxes for the drawn bins; bins outside [ptMin, ptMax] hidden
    for(int i = 1; i <= v->GetNbinsX(); i++){
      double lo = v->GetBinLowEdge(i), hi = lo + v->GetBinWidth(i), y = v->GetBinContent(i), r = s->GetBinContent(i);
      if(y <= 0. || r <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); continue; }
      TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(col, alpha); bx->SetLineColor(col); bx->Draw();
    }
  };

  for(int c = 1; c <= 4; c++){
    const int ix = 4 - c;   // 50-80% left ... 0-10% right
    TH1D *hB = nullptr, *sB = nullptr, *hI = nullptr, *sI = nullptr, *hR = nullptr, *sR = nullptr;
    fb->GetObject(Form("h_nom_b_PbPbOverPP_C%d", c), hB);          fb->GetObject(Form("h_sysRel_total_b_PbPbOverPP_C%d", c), sB);
    fi->GetObject(Form("h_nom_PbPbOverPP_C%d_bjet", c), hI);       fi->GetObject(Form("h_sysRel_total_PbPbOverPP_C%d_bjet", c), sI);
    fb->GetObject(Form("h_nom_bOverIncl_PbPbOverPP_C%d", c), hR);  fb->GetObject(Form("h_sysRel_total_bOverIncl_PbPbOverPP_C%d", c), sR);
    if(!hB || !sB || !hI || !sI || !hR || !sR){ printf("ERROR: C%d histograms missing\n", c); return; }
    // inclusive on the b-jet binning (the one of the double ratio): the axes must agree
    if(hI->GetNbinsX() != hB->GetNbinsX()){ printf("ERROR: C%d inclusive and b binnings differ\n", c); return; }
    for(int i = 1; i <= hB->GetNbinsX() + 1; i++) if(TMath::Abs(hI->GetXaxis()->GetBinLowEdge(i) - hB->GetXaxis()->GetBinLowEdge(i)) > 1e-6){ printf("ERROR: C%d inclusive and b bin edges differ\n", c); return; }
    TH1D *nB = nullptr, *nI = nullptr, *nR = nullptr;
    fb->GetObject(Form("h_normRel_total_b_PbPbOverPP_C%d", c), nB); fi->GetObject(Form("h_normRel_total_PbPbOverPP_C%d_bjet", c), nI);
    fb->GetObject(Form("h_normRel_total_bOverIncl_PbPbOverPP_C%d", c), nR);
    auto normAt = [&](TH1D *n){ return n ? n->GetBinContent(n->FindBin(ptMin + 1e-3)) : 0.; };   // flat in pT
    const double rnB = normAt(nB), rnI = normAt(nI), rnR = normAt(nR);
    printf("C%d normalization: R_Z(b) %.1f%%, R_Z(incl) %.1f%%, double ratio %.1f%%\n", c, 100.*rnB, 100.*rnI, 100.*rnR);
    auto normBox = [&](double x1, double x2, double r, int col, double a){ if(r <= 0.) return;
      TBox *bx = new TBox(x1, 1. - r, x2, 1. + r); bx->SetFillColorAlpha(col, a); bx->SetLineColor(col); bx->Draw(); };
    hB = (TH1D*) hB->Clone(Form("resB_%d", c)); hB->SetDirectory(nullptr);
    hI = (TH1D*) hI->Clone(Form("resI_%d", c)); hI->SetDirectory(nullptr);
    hR = (TH1D*) hR->Clone(Form("resR_%d", c)); hR->SetDirectory(nullptr);

    // ---- top: R_Z, inclusive under b
    g.at(ix, 0)->cd();
    TH1F *frT = gPad->DrawFrame(xFr, 0., ptMax, yMaxRZ); g.styleFrame(frT, ix, 0, lab);
    { TLine *one = new TLine(xFr, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw(); }
    drawBoxes(hI, sI, colI); drawBoxes(hB, sB, colB, aOr);
    styleH(hI, hexIncl, markFilledSquare, 1.2); hI->Draw("E1 X0 same");
    styleH(hB, hexB,    markFilledCircle, 1.3); hB->Draw("E1 X0 same");
    if(c == 1){ legI = hI; legB = hB; }
    g.text(ix, 0, 0.10, Form("PbPb %s / pp", cls[c-1]), ts);

    // ---- bottom: double ratio
    g.at(ix, 1)->cd();
    TH1F *frB = gPad->DrawFrame(xFr, 0., ptMax, yMaxDR); g.styleFrame(frB, ix, 1, lab);
    { TLine *one = new TLine(xFr, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw(); }
    drawBoxes(hR, sR, colR, aOr);
    styleH(hR, hexData, markFilledCircle, 1.3); hR->Draw("E1 X0 same");
    if(c == 1) legR = hR;
    // jet definition at the data-free bottom of the ratio row's leftmost panel (ratio < 0.6);
    // luminosities in the top-right label (user, 2026-10-12)
    if(ix == 0){ g.text(ix, 1, 0.64, "anti-#it{k}_{T} #it{R} = 0.4 PF jets", ts2); g.text(ix, 1, 0.72, "|#it{#eta}^{jet}| < 1.6", ts2); }
  }

  // legends in the 50-80% column, below the data (R_Z < 0.5, ratio < 0.6)
  g.at(0, 0)->cd();
  { TLegend *lg = makeLegend(0.42, 0.05, 0.95, 0.27, 0.056);
    TH1D *lI = (TH1D*) legI->Clone("legResI"); lI->SetFillColorAlpha(colI, 0.30); lI->SetLineColor(colI);
    TH1D *lB = (TH1D*) legB->Clone("legResB"); lB->SetFillColorAlpha(colB, aOr); lB->SetLineColor(colB);
    lg->AddEntry(lI, "inclusive jets", "pf"); lg->AddEntry(lB, "#it{b} jets", "pf"); lg->Draw(); }
  // no "stat. (+) syst." legend on the ratio row (user, 2026-10-12): bars and boxes are implied

  // titles: one x title, one y title per row
  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040);
  t.SetTextAlign(21); t.DrawLatex(lm + (1. - lm - rm)/2., 0.022, "#it{p}_{T}^{jet} (GeV)");
  const double ih = (1. - bm - tm)/2.;
  t.SetTextAngle(90); t.SetTextSize(0.052);   // y titles larger than the x title (user, 2026-10-12)
  t.DrawLatex(0.040, 1. - tm - ih/2., "#it{R}_{Z}");
  t.DrawLatex(0.040, bm + ih/2., "#it{R}_{Z}^{#it{b}} / #it{R}_{Z}^{incl}");
  g.cmsLabel(cv, "Internal", "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)", 1.0);   // "CMS Internal" (user, 2026-10-21)
  savePdfTight(cv, Form("%sresults_RZ_doubleRatio_PF_MBcaloMatched_JEUppCorr%s%s%s.pdf", oDir, rev ? Form("_%s", variant) : "", fileTag.Data(), ptMax != 300. ? Form("_to%.0f", ptMax) : ""));
}
