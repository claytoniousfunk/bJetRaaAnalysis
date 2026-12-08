// Inclusive R_Z (PbPb/pp jets per Z) with the event-count trigger stitch against
// the nominal shape-matched stitch, PF MBcaloMatched (2026-10-21). Reads two
// inclusiveJetsPerZSys_PF.C outputs and recomputes nothing.
//   inclRZ_compareStitch<tagNew>.pdf     1 x 4 classes, peripheral (left) to central
//                                        (right): R_Z of both, total systematic boxes
//                                        (normalization box not drawn); below,
//                                        event-count / nominal
//   inclRZ_centralOverMidCentral<tagNew>.pdf  R_Z(0-10%) / R_Z(10-30%) for both
//                                        stitches (pp cancels; stat. errors of the
//                                        two independent classes)
// The event-count file: inclusiveJetsPerZSys_PF.C(...,true) (12th argument), then the
// same tools/dropSysSources.C passes as the nominal deck file.
//
// Usage: root -l -b -q 'plotInclRZ_compareStitch_PF.C()'
// Run from: src/calculateJetsPerZ/
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TBox.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"

namespace cmpst {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const int pxLabel = 32, pxTitle = 40, pxPanel = 36, pxLeg = 32, pxInfo = 30;
const char *clsLabel[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};

TH1D* get(TFile *f, const char *n){
  TH1D *h = nullptr; f->GetObject(n, h);
  if(!h){ printf("ERROR: %s missing in %s\n", n, f->GetName()); return nullptr; }
  h = (TH1D*) h->Clone(Form("%s_%s", n, gSystem->BaseName(f->GetName()))); h->SetDirectory(nullptr);
  return h;
}
void ctext(double x, double y, const char *s, int px, int align = 11, double angle = 0.){
  TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(px); la.SetTextAlign(align); la.SetTextAngle(angle);
  la.DrawLatex(x, y, s);
}
TH1F* frameAt(GridPads &g, int ix, int iy, double x1, double y1, double x2, double y2){
  g.at(ix, iy)->cd();
  TH1F *fr = gPad->DrawFrame(x1, y1, x2, y2);
  g.styleFrame(fr, ix, iy);
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetTickLength(0.025); }
  fr->GetXaxis()->SetLabelSize(g.bottom(iy) ? pxLabel : 0);
  fr->GetYaxis()->SetLabelSize(g.left(ix) ? pxLabel : 0);
  fr->GetXaxis()->SetNdivisions(505);
  fr->GetXaxis()->SetLabelOffset(0.0);
  return fr;
}
void boxes(TH1D *v, TH1D *rel, double xLo, double xHi, const char *hex, double alpha){
  const int c = TColor::GetColor(hex);
  for(int i = 1; i <= v->GetNbinsX(); i++){
    double lo = v->GetBinLowEdge(i), hi = lo + v->GetBinWidth(i), y = v->GetBinContent(i), r = rel->GetBinContent(i);
    if(y <= 0. || lo < xLo - 1e-6 || hi > xHi + 1e-6) continue;
    TBox *b = new TBox(lo, y*(1. - r), hi, y*(1. + r)); b->SetFillColorAlpha(c, alpha); b->SetLineColor(c); b->SetLineWidth(1); b->Draw("l");
    TBox *f = new TBox(lo, y*(1. - r), hi, y*(1. + r)); f->SetFillColorAlpha(c, alpha); f->SetLineWidth(0); f->Draw();
  }
}
TH1D* points(TH1D *v, double xLo, double xHi, const char *hex, int mark, double size, const char *name){
  TH1D *h = (TH1D*) v->Clone(name); h->SetDirectory(nullptr);
  for(int i = 1; i <= h->GetNbinsX(); i++){
    double lo = h->GetBinLowEdge(i), hi = lo + h->GetBinWidth(i);
    if(h->GetBinContent(i) <= 0. || lo < xLo - 1e-6 || hi > xHi + 1e-6){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); }
  }
  styleH(h, hex, mark, size); h->SetLineWidth(4);
  h->Draw("E1 X0 same");
  return h;
}
} // namespace cmpst

void plotInclRZ_compareStitch_PF(TString tagNom = "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch",
                                 TString tagNew = "_noFlatJEU_fakeGeoOnly_evtCountStitch_noRecoFloor_normSep_noStitch",
                                 TString labNom = "Nominal (spectrum matching)",          // legend labels (2026-11-17, for
                                 TString labNew = "Trigger samples joined by event counts", //  the prescale stitch)
                                 TString ratLab = "Event-count / nominal",
                                 TString outSfx = "",                                       // appended to the figure names
                                 TString axTag = "incl"){                                   // R_Z axis: "incl" or "fine" (_fineAxis files)
  using namespace cmpst;
  initPlotStyle();
  const TString stem = Form("%s/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr", repo);
  TFile *fN = TFile::Open(stem + tagNom + ".root"), *fE = TFile::Open(stem + tagNew + ".root");
  if(!fN || !fE){ printf("ERROR: input file missing\n"); return; }
  const TString outDir = Form("%s/figures/JetsPerZ/stitchByEventCount/", repo);
  const double xLo = 80., xHi = 280.;   // the stitches agree above 280 GeV (Jet100 only, same jets)

  // ---- R_Z, both stitches
  TCanvas *cv = new TCanvas("cvRZ", "", 2000, 1150);
  GridPads g = makeGridPads(cv, 4, 2, 0.075, 0.012, 0.11, 0.17);
  TH1D *lN = nullptr, *lE = nullptr; TBox *bN = nullptr, *bE = nullptr;
  for(int col = 0; col < 4; col++){
    const int c = 4 - col;   // 50-80% left ... 0-10% right
    TH1D *vN = get(fN, Form("h_nom_PbPbOverPP_C%d_%s", c, axTag.Data())), *sN = get(fN, Form("h_sysRel_total_PbPbOverPP_C%d_%s", c, axTag.Data()));
    TH1D *vE = get(fE, Form("h_nom_PbPbOverPP_C%d_%s", c, axTag.Data())), *sE = get(fE, Form("h_sysRel_total_PbPbOverPP_C%d_%s", c, axTag.Data()));
    if(!vN || !sN || !vE || !sE) return;
    frameAt(g, col, 0, xLo, 0.15, xHi, 1.08);
    TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(3); one->SetLineWidth(3); one->SetLineColor(kGray+1); one->Draw();
    boxes(vN, sN, xLo, xHi, "#8C8C8C", 0.30);
    boxes(vE, sE, xLo, xHi, okabeHex[6], 0.30);
    lN = points(vN, xLo, xHi, hexData,     markOpenSquare,   2.8, Form("pN_%d", c));
    lE = points(vE, xLo, xHi, okabeHex[6], markFilledCircle, 2.4, Form("pE_%d", c));
    if(!bN){ bN = new TBox(); bN->SetFillColorAlpha(TColor::GetColor("#8C8C8C"), 0.30); bN->SetLineWidth(0);
             bE = new TBox(); bE->SetFillColorAlpha(TColor::GetColor(okabeHex[6]), 0.30); bE->SetLineWidth(0); }
    gPad->RedrawAxis();
    TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(pxPanel); la.SetTextAlign(13);
    la.DrawLatex(g.frameLeft(col) + 0.06, g.frameTop(0) - 0.05, clsLabel[c]);

    // ratio: event-count / nominal (markers only: the same jets, highly correlated)
    frameAt(g, col, 1, xLo, 0.90, xHi, 1.20);
    TLine *one2 = new TLine(xLo, 1., xHi, 1.); one2->SetLineStyle(3); one2->SetLineWidth(3); one2->SetLineColor(kGray+1); one2->Draw();
    TH1D *r = (TH1D*) vE->Clone(Form("rr_%d", c)); r->SetDirectory(nullptr);
    for(int i = 1; i <= r->GetNbinsX(); i++){
      double n = vN->GetBinContent(i);
      r->SetBinContent(i, n > 0. ? vE->GetBinContent(i)/n : -999.); r->SetBinError(i, 0.);
    }
    r->GetXaxis()->SetRangeUser(xLo + 1e-3, xHi - 1e-3);
    styleLine(r, okabeHex[6], 5);   // binned, one value per unfolded bin: a step line
    r->Draw("hist same");
    gPad->RedrawAxis();
    printf("%-12s event-count / nominal R_Z:", clsLabel[c]);
    for(int i = 1; i <= r->GetNbinsX(); i++) if(r->GetBinLowEdge(i) >= xLo - 1e-6) printf(" %.0f:%.3f", r->GetBinLowEdge(i), r->GetBinContent(i));
    printf("\n");
  }
  cv->cd();
  TLegend *lg = new TLegend(0.075, 0.855, 0.60, 0.945);
  lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(pxLeg); lg->SetNColumns(2); lg->SetMargin(0.15);
  lg->AddEntry(lE, labNew, "pe");
  lg->AddEntry(bE, "Total syst. unc.", "f");
  lg->AddEntry(lN, labNom, "pe");
  lg->AddEntry(bN, "Total syst. unc.", "f");
  lg->Draw();
  ctext(0.988, 0.915, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6", pxInfo, 31);
  ctext(0.988, 0.875, "normalization unc. (#it{N}_{Z}) not shown", pxInfo, 31);
  ctext(0.075 + (1. - 0.075 - 0.012)/2., 0.015, "Jet #it{p}_{T} (GeV)", pxTitle, 21);
  const double ih = (1. - 0.11 - 0.17)/2.;
  ctext(0.022, 1. - 0.17 - 0.5*ih, "#it{R}_{Z}", pxTitle + 8, 21, 90.);
  ctext(0.022, 0.11 + 0.5*ih, ratLab, pxTitle, 21, 90.);
  { GridPads gh = g; gh.tm = 0.06; gh.cmsLabel(cv, "Internal", "PbPb, pp (5.02 TeV)", 1.05); }
  savePdfTight(cv, outDir + "inclRZ_compareStitch" + tagNew + outSfx + ".pdf");

  // ---- R_Z(0-10%) / R_Z(10-30%), both stitches
  TCanvas *c2 = new TCanvas("cvCM", "", 1100, 950);
  GridPads h = makeGridPads(c2, 1, 1, 0.15, 0.03, 0.12, 0.08);
  TH1F *fr = frameAt(h, 0, 0, xLo, 0.6, xHi, 1.3);
  fr->GetXaxis()->SetLabelSize(pxLabel);
  TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(3); one->SetLineWidth(3); one->SetLineColor(kGray+1); one->Draw();
  TH1D *q[2];
  TFile *ff[2] = {fN, fE};
  for(int k = 0; k < 2; k++){
    TH1D *a = get(ff[k], Form("h_nom_PbPbOverPP_C1_%s", axTag.Data())), *b = get(ff[k], Form("h_nom_PbPbOverPP_C2_%s", axTag.Data()));
    q[k] = (TH1D*) a->Clone(Form("q_%d", k)); q[k]->SetDirectory(nullptr);
    q[k]->Divide(a, b, 1., 1.);   // independent classes; the common pp cancels (its stat. error is double counted, small)
  }
  TH1D *pq0 = points(q[0], xLo, xHi, hexData,     markOpenSquare,   2.6, "pq0");
  TH1D *pq1 = points(q[1], xLo, xHi, okabeHex[6], markFilledCircle, 2.2, "pq1");
  gPad->RedrawAxis();
  TLegend *l2 = new TLegend(0.20, 0.74, 0.90, 0.86);
  l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextFont(43); l2->SetTextSize(pxLeg - 2);
  l2->AddEntry(pq1, labNew, "pe");
  l2->AddEntry(pq0, labNom, "pe");
  l2->Draw();
  ctext(0.20, 0.20, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6", pxInfo - 2);
  ctext(0.20, 0.155, "stat. unc. only", pxInfo - 2);
  ctext(0.15 + (1. - 0.15 - 0.03)/2., 0.015, "Jet #it{p}_{T} (GeV)", pxTitle, 21);
  ctext(0.04, 0.12 + (1. - 0.12 - 0.08)/2., "#it{R}_{Z}(0-10%) / #it{R}_{Z}(10-30%)", pxTitle, 21, 90.);
  h.cmsLabel(c2, "Internal", "PbPb (5.02 TeV)", 1.0);
  savePdfTight(c2, outDir + "inclRZ_centralOverMidCentral" + tagNew + outSfx + ".pdf");
  for(int k = 0; k < 2; k++){
    printf("%s R_Z(0-10)/R_Z(10-30):", k ? "event-count" : "nominal    ");
    for(int i = 1; i <= q[k]->GetNbinsX(); i++) if(q[k]->GetBinLowEdge(i) >= xLo - 1e-6) printf(" %.0f:%.3f", q[k]->GetBinLowEdge(i), q[k]->GetBinContent(i));
    printf("\n");
  }
}
