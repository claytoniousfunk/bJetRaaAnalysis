// R_Z = jets per N_Z, PbPb / pp, one panel per coarse class in a 2x2 grid whose
// panels share borders (no gaps, axis labels only on the outer edges), CMS
// publication style, for talks (2026-10-09). Reads the systematics output and
// recomputes nothing; same points and boxes as the panel figures of
// inclusiveJetsPerZSys_PF.C / bJetsPerZSys_PF_PbPb.C.
//   lane "incl": inclJetsPerZSys_<tag>.root, h_nom_PbPbOverPP_C<n>_incl, to 500 GeV
//   lane "b":    bJetsPerZSys_<tag>.root,    h_nom_b_PbPbOverPP_C<n>,     to 300 GeV
//
// layout (2026-10-09, Olga): "overlay" (2026-11-05) = all classes on one canvas, _overlay; "grid" = 2x2 (since 2026-11-05 peripheral top left to central bottom right), "row" = 1x4 side by side, peripheral
// (left) to central (right), output name _row instead of _grid.
//
// Usage: root -l -b -q 'plotRZ_grid_PF.C()'            // inclusive
//        root -l -b -q 'plotRZ_grid_PF.C("incl","PF_MBcaloMatched_JEUppCorr",200)'   // to 200 GeV (_to200)
//        root -l -b -q 'plotRZ_grid_PF.C("incl","PF_MBcaloMatched_JEUppCorr",200,"row")'
//        root -l -b -q 'plotRZ_grid_PF.C("b")'         // b jets
// Output: figures/systematics/{incl,b}JetsPerZ_<tag>_PbPbOverPP_{grid,row}<sfx>.pdf
// Run from: src/calculateJetsPerZ/
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TBox.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TMath.h"
#include "TColor.h"

void plotRZ_grid_PF(const char *lane = "incl", const char *tag = "PF_MBcaloMatched_JEUppCorr", double drawMax = -1., const char *layout = "grid"){
  const bool row = TString(layout) == "row";
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const bool bLane = TString(lane) == "b";
  const double ptMin = 80., ptMax = drawMax > 0. ? drawMax : (bLane ? 300. : 500.), yMax = 1.4;   // drawMax: override (_to<max> in the name)
  const char *cls[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
  TFile *fo = TFile::Open(Form("%s/rootFiles/systematics/%sJetsPerZSys_%s.root", repo, bLane ? "b" : "incl", tag));
  if(!fo){ printf("ERROR: systematics file missing\n"); return; }

  initPlotStyle();
  // colors of the results figures (user, 2026-12-07): inclusive Okabe-Ito blue squares and boxes, b black circles with
  // gray boxes (as plotResults_RZandDoubleRatio_PF.C; black points with vermillion boxes before)
  const char *hexPt = bLane ? hexData : "#0072B2";
  const int col = TColor::GetColor(bLane ? "#808080" : "#0072B2");
  // "overlay" (2026-11-05, user): the four classes on one canvas, one Okabe-Ito colour and marker per class
  // (colours as the JES / JER and systematics overlays: 50-80% sky blue ... 0-10% vermillion), boxes = total
  // systematic, translucent; legend peripheral to central. Output _overlay.
  if(TString(layout) == "overlay"){
    const char *hexC[4] = {"#D55E00", "#E69F00", "#009E73", "#56B4E9"};   // C1 (0-10%) ... C4 (50-80%)
    const int mk[4] = {34, markFilledDiamond, markFilledSquare, markFilledCircle};
    const double ms[4] = {1.9, 2.3, 1.6, 1.7};
    TCanvas *cv = new TCanvas("cvOv", "", 1000, 850);
    GridPads g = makeGridPads(cv, 1, 1, 0.13, 0.03, 0.12, 0.07);
    g.at(0, 0)->cd();
    TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, 1.2); g.styleFrame(fr, 0, 0, 0.045); fr->GetYaxis()->SetNdivisions(506);
    TLine *one = new TLine(ptMin, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
    TH1D *v[5] = {nullptr};
    for(int c = 4; c >= 1; c--){   // peripheral first, so the central boxes are drawn on top
      TH1D *h = nullptr, *to = nullptr;
      fo->GetObject(bLane ? Form("h_nom_b_PbPbOverPP_C%d", c) : Form("h_nom_PbPbOverPP_C%d_incl", c), h);
      fo->GetObject(bLane ? Form("h_sysRel_total_b_PbPbOverPP_C%d", c) : Form("h_sysRel_total_PbPbOverPP_C%d_incl", c), to);
      if(!h || !to){ printf("ERROR: C%d histograms missing\n", c); return; }
      v[c] = (TH1D*) h->Clone(Form("rzo_%d", c)); v[c]->SetDirectory(nullptr);
      const int cc = TColor::GetColor(hexC[c-1]);
      for(int i = 1; i <= v[c]->GetNbinsX(); i++){
        double lo = v[c]->GetBinLowEdge(i), hi = lo + v[c]->GetBinWidth(i), y = v[c]->GetBinContent(i), r = to->GetBinContent(i);
        if(y <= 0. || r <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ v[c]->SetBinContent(i, -999.); v[c]->SetBinError(i, 0.); continue; }
        TBox *bf = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bf->SetFillColorAlpha(cc, 0.22); bf->Draw();
        TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillStyle(0); bx->SetLineColor(cc); bx->SetLineWidth(1); bx->Draw("l");
      }
      styleH(v[c], hexC[c-1], mk[c-1], ms[c-1]); v[c]->SetLineWidth(3);
    }
    for(int c = 4; c >= 1; c--) v[c]->Draw("E1 X0 same");
    auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*cv->GetWw(), gPad->GetAbsHNDC()*cv->GetWh()); };
    TLegend *lg = makeLegend(0.60, 0.17, 0.93, 0.42, padSize(30.));
    for(int c = 4; c >= 1; c--) lg->AddEntry(v[c], Form("PbPb %s / pp", cls[c-1]), "pf");
    for(int c = 1; c <= 4; c++){ v[c]->SetFillColorAlpha(TColor::GetColor(hexC[c-1]), 0.22); v[c]->SetFillStyle(1001); }
    lg->Draw();
    g.text(0, 0, 0.06, bLane ? "anti-#it{k}_{T} #it{R} = 0.4 PF #it{b} jets, |#it{#eta}^{jet}| < 1.6" : "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6", 0.036);
    gPad->RedrawAxis();
    g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "#it{R}_{Z}", 0.045, 0.030, 0.035, 0.040);
    g.cmsLabel(cv, "Internal", "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)", 1.);   // luminosities beside the energy (user, 2026-11-05)
    TString tagS = tag, base = tagS; base.ReplaceAll("_JEUppCorr", ""); base.ReplaceAll("_JEUppUncorr", "");
    TString sfx = tagS.Contains("JEUppCorr") ? "_JEUppCorr" : tagS.Contains("JEUppUncorr") ? "_JEUppUncorr" : "";
    savePdfTight(cv, Form("%s/figures/systematics/%sJetsPerZ_%s_PbPbOverPP_overlay%s%s.pdf", repo, bLane ? "b" : "incl", base.Data(), sfx.Data(), drawMax > 0. ? Form("_to%.0f", drawMax) : ""));
    delete cv; fo->Close(); return;
  }
  TCanvas *cv = row ? new TCanvas("cvGrid", "", 2000, 600) : new TCanvas("cvGrid", "", 1000, 900);
  GridPads g = row ? makeGridPads(cv, 4, 1, 0.075, 0.015, 0.17, 0.11) : makeGridPads(cv, 2, 2);   // row lm widened 2026-10-12 so the larger y title clears the tick labels
  const double ts = row ? 0.072 : 0.062, ts2 = row ? 0.058 : 0.048, lab = row ? 0.065 : 0.055;
  TH1D *leg = nullptr;
  for(int c = 1; c <= 4; c++){
    const int ix = row ? 4 - c : (4-c) % 2, iy = row ? 0 : (4-c) / 2;   // row: 50-80% left ... 0-10% right; grid (2026-11-05): 50-80% top left ... 0-10% bottom right
    g.at(ix, iy)->cd();
    TH1D *v = nullptr, *to = nullptr;
    fo->GetObject(bLane ? Form("h_nom_b_PbPbOverPP_C%d", c) : Form("h_nom_PbPbOverPP_C%d_incl", c), v);
    fo->GetObject(bLane ? Form("h_sysRel_total_b_PbPbOverPP_C%d", c) : Form("h_sysRel_total_PbPbOverPP_C%d_incl", c), to);
    if(!v || !to){ printf("ERROR: C%d histograms missing\n", c); return; }
    v = (TH1D*) v->Clone(Form("rz_%d", c)); v->SetDirectory(nullptr);
    TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, yMax); g.styleFrame(fr, ix, iy, lab);
    if(!row) fr->GetYaxis()->SetNdivisions(507);   // grid: 0.2 steps, so the top label the shared border drops is 1.4, not 1 (2026-11-05)
    if(!row && iy == 0) fr->GetYaxis()->ChangeLabel(1, -1, 0.);   // the "0" on the seam between the rows is clipped
    TLine *one = new TLine(ptMin, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
    for(int i = 1; i <= v->GetNbinsX(); i++){
      double lo = v->GetBinLowEdge(i), hi = lo + v->GetBinWidth(i), y = v->GetBinContent(i), r = to->GetBinContent(i);
      if(y <= 0. || r <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); continue; }
      TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(col, bLane ? 0.45 : 0.30); bx->SetLineColor(col); bx->Draw();
    }
    styleH(v, hexPt, bLane ? markFilledCircle : markFilledSquare, bLane ? 1.3 : 1.2); v->Draw("E1 X0 same");
    if(c == 1) leg = v;
    g.text(ix, iy, 0.10, Form("PbPb %s / pp", cls[c-1]), ts);
    if(row){   // narrow panels: the jet definition in two lines at the data-free bottom of the leftmost panel; luminosities in the top-right label (user, 2026-10-12)
      if(ix == 0){ g.text(ix, iy, 0.58, bLane ? "anti-#it{k}_{T} #it{R} = 0.4 PF #it{b} jets" : "anti-#it{k}_{T} #it{R} = 0.4 PF jets", ts2); g.text(ix, iy, 0.66, "|#it{#eta}^{jet}| < 1.6", ts2); }
    } else {
      if(ix == 0 && iy == 0) g.text(ix, iy, 0.19, bLane ? "anti-#it{k}_{T} #it{R} = 0.4 PF #it{b} jets, |#it{#eta}^{jet}| < 1.6" : "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6", ts2);
    }
    // no "stat. (+) syst." legend (user, 2026-10-12): bars and boxes are implied
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "#it{R}_{Z}", row ? 0.062 : 0.040, row ? 0.030 : 0.028, row ? 0.035 : 0.022, row ? 0.090 : 0.052);   // y title larger (user, 2026-10-12); x in from the edge so it is not clipped
  g.cmsLabel(cv, "Internal", "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)", row ? 1.6 : 1.);   // luminosities beside the energy in every layout (user, 2026-11-05)

  TString tagS = tag, base = tagS; base.ReplaceAll("_JEUppCorr", ""); base.ReplaceAll("_JEUppUncorr", "");
  TString sfx = tagS.Contains("JEUppCorr") ? "_JEUppCorr" : tagS.Contains("JEUppUncorr") ? "_JEUppUncorr" : "";
  savePdfTight(cv, Form("%s/figures/systematics/%sJetsPerZ_%s_PbPbOverPP_%s%s%s.pdf", repo, bLane ? "b" : "incl", base.Data(), row ? "row" : "grid", sfx.Data(), drawMax > 0. ? Form("_to%.0f", drawMax) : ""));
  delete cv; fo->Close();
}
