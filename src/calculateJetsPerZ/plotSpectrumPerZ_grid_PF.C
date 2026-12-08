// Jets per Z of the four PbPb classes, 2x2 shared borders, 50-80% top left to
// 0-10% bottom right, pp drawn in every panel, CMS style (AN figure,
// 2026-11-06; replaces the 3x2 panel figure written by inclusiveJetsPerZSys_PF.C /
// bJetsPerZSys_PF_PbPb.C, same points and bands bin by bin). Copy of the drawing
// of plotSpectrumPerZ_oneClass_PF.C: each system's unfolded spectrum with its
// total systematic as a filled box; in the PbPb panels pp is repeated for
// reference (open diamonds, open boxes). The normalization (Z count) uncertainty
// is not in the boxes (h_normRel, quoted separately).
//
//   lane "incl": inclJetsPerZSys_<tag>.root, h_nom_<q>_incl (counts per bin,
//                divided by width here), 80-500 GeV
//   lane "b":    bJetsPerZSys_<tag>.root,    h_nom_b_<q>    (already per GeV), 80-200 GeV
//
// Usage: root -l -b -q plotSpectrumPerZ_grid_PF.C
//        root -l -b -q 'plotSpectrumPerZ_grid_PF.C("b")'
// Output: figures/systematics/{incl,b}JetsPerZ_<tag>_spectra_grid.pdf
// Run from: src/calculateJetsPerZ/
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TBox.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TMath.h"
#include "TColor.h"

void plotSpectrumPerZ_grid_PF(const char *lane = "incl", const char *tag = ""){
  const bool bLane = TString(lane) == "b";
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TString tg = strlen(tag) ? tag : bLane ? "PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2loose_noRecoFloor_normSep_noStitch"
                                         : "PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch";
  const double ptMin = 80., ptMax = bLane ? 300. : 500.;   // 300 since 2026-12-04 (user: b-jet results reported at 80-300 GeV); 200 before
  TFile *fo = TFile::Open(Form("%s/rootFiles/systematics/%sJetsPerZSys_%s.root", repo, bLane ? "b" : "incl", tg.Data()));
  if(!fo){ printf("ERROR: systematics file missing\n"); return; }
  auto hname = [&](const char *kind, const char *q){ return bLane ? Form("%s_b_%s", kind, q) : Form("%s_%s_incl", kind, q); };

  const char *qs[5]  = {"pp", "C4", "C3", "C2", "C1"};   // peripheral to central
  const char *lab[5] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  TH1D *v[5], *s[5];
  double ymax = 0., ymin = 1e30;
  for(int p = 0; p < 5; p++){
    TH1D *h = (TH1D*) fo->Get(hname("h_nom", qs[p])); s[p] = (TH1D*) fo->Get(hname("h_sysRel_total", qs[p]));
    if(!h || !s[p]){ printf("ERROR: histogram missing for %s\n", qs[p]); return; }
    v[p] = (TH1D*) h->Clone(Form("spec_%s", qs[p])); v[p]->SetDirectory(nullptr);
    if(!bLane) v[p]->Scale(1., "width");   // the b chain stores per GeV already
    for(int i = 1; i <= v[p]->GetNbinsX(); i++){
      const double lo = v[p]->GetBinLowEdge(i), y = v[p]->GetBinContent(i);
      if(lo < ptMin - 1e-6 || lo >= ptMax - 1e-6 || y <= 0.){ v[p]->SetBinContent(i, -999.); v[p]->SetBinError(i, 0.); continue; }
      ymax = TMath::Max(ymax, y*(1. + s[p]->GetBinContent(i))); ymin = TMath::Min(ymin, y*(1. - s[p]->GetBinContent(i)));
    }
  }
  const double yLo = TMath::Power(10., TMath::Floor(TMath::Log10(ymin))), yHi = TMath::Power(10., TMath::Ceil(TMath::Log10(ymax)) + 0.3);

  initPlotStyle();
  const int col = TColor::GetColor(hexCorrected), colPP = TColor::GetColor(hexMC);
  auto boxes = [&](TH1D *h, TH1D *rel, bool filled){
    for(int i = 1; i <= h->GetNbinsX(); i++){
      const double y = h->GetBinContent(i); if(y <= 0.) continue;
      TBox *bx = new TBox(h->GetBinLowEdge(i), y*(1. - rel->GetBinContent(i)), h->GetBinLowEdge(i+1), y*(1. + rel->GetBinContent(i)));
      if(filled){ bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); }
      else      { bx->SetFillStyle(0); bx->SetLineColor(colPP); bx->SetLineWidth(2); }
      bx->Draw();
    }
  };

  // 2x2, 50-80% top left to 0-10% bottom right (as plotRZ_grid_PF.C "grid"); pp in every panel
  TCanvas *cv = new TCanvas("cvSpecGrid", "", 1000, 900);
  GridPads g = makeGridPads(cv, 2, 2, 0.13, 0.03, 0.10, 0.065);
  TH1D *ppLeg = nullptr;
  for(int p = 1; p < 5; p++){
    const int ix = (p - 1)%2, iy = (p - 1)/2;
    g.at(ix, iy)->cd(); gPad->SetLogy();
    TH1F *fr = gPad->DrawFrame(ptMin, yLo, ptMax, yHi);
    g.styleFrame(fr, ix, iy, 0.060);
    fr->GetXaxis()->SetNdivisions(505);
    if(iy == 0) fr->GetYaxis()->ChangeLabel(1, -1, 0.);    // bottom decade against the lower pad's top
    boxes(v[p], s[p], true);
    boxes(v[0], s[0], false);
    TH1D *r = (TH1D*) v[0]->Clone(Form("ppRef_%d", p)); r->SetDirectory(nullptr);
    styleH(r, hexMC, markOpenDiamond, 2.0); r->SetLineWidth(2); r->Draw("E1 X0 same");
    if(!ppLeg) ppLeg = r;
    styleH(v[p], hexData, markFilledCircle, 1.6); v[p]->SetLineWidth(3); v[p]->Draw("E1 X0 same");
    g.text(ix, iy, 0.11, lab[p], 0.062);
    gPad->RedrawAxis();
  }
  // legend in the 30-50% panel's empty upper right, selection in the 50-80% panel's
  g.at(1, 0)->cd();
  TLegend *lg = makeLegend(0.50, 0.68, 0.95, 0.86, 0.052*g.sizeScale());
  TH1D *lv = (TH1D*) v[1]->Clone("legPbPb"); lv->SetFillColorAlpha(col, 0.30); lv->SetLineColorAlpha(col, 0.); lv->SetLineWidth(0);
  TH1D *lp = (TH1D*) ppLeg->Clone("legPP");   lp->SetFillStyle(0);              lp->SetLineColor(colPP);
  lg->AddEntry(lv, "PbPb", "pf"); lg->AddEntry(lp, "pp", "pf"); lg->Draw();
  g.at(0, 0)->cd();
  { TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.055*g.sizeScale()); la.SetTextAlign(31);
    la.DrawLatex(0.95, 0.64, bLane ? "anti-#it{k}_{T} #it{R} = 0.4 PF #it{b} jets" : "anti-#it{k}_{T} #it{R} = 0.4 PF jets");
    la.DrawLatex(0.95, 0.56, "|#it{#eta}^{jet}| < 1.6"); }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)",
           bLane ? "(1/#it{N}_{Z}) d#it{N}_{#it{b} jet}/d#it{p}_{T} (GeV^{-1})" : "(1/#it{N}_{Z}) d#it{N}_{jet}/d#it{p}_{T} (GeV^{-1})",
           0.040, 0.030, 0.018, 0.040);
  g.cmsLabel(cv, "Internal", "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)", 1.);   // luminosities beside the energy (user, 2026-11-05)

  TString base = tg; base.ReplaceAll("_JEUppCorr", "");
  savePdfTight(cv, Form("%s/figures/systematics/%sJetsPerZ_%s_spectra_grid.pdf", repo, bLane ? "b" : "incl", base.Data()));
  delete cv; fo->Close();
}
