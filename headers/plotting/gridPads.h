// Panels that share their borders: nx x ny pads tiling a canvas with outer
// margins only, axis labels on the outer edges, seam labels hidden, one x and
// one y title for the whole figure, and the CMS label above the grid
// (2026-10-09; first used by plotRZ_grid_PF.C, plotRZ_bVsInclusive_PF.C,
// plotDoubleRatio_bOverIncl_PF.C).
//
//   GridPads g = makeGridPads(cv, 2, 2);          // pads g.at(ix, iy), ix left->right, iy top->bottom
//   g.at(0,0)->cd(); TH1F *fr = gPad->DrawFrame(...); g.styleFrame(fr, 0, 0);
//   ... draw ...
//   g.text(0, 0, 0.10, "label");                  // text 0.10 of the pad height below the frame top, at the frame's left
//   g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "#it{R}_{Z}");
//   g.cmsLabel(cv, "Work in Progress", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
#pragma once
#include <vector>
#include "TCanvas.h"
#include "TPad.h"
#include "TH1F.h"
#include "TAxis.h"
#include "TLatex.h"
#include "TMath.h"

struct GridPads {
  int nx = 1, ny = 1;
  double lm = 0.11, rm = 0.03, bm = 0.10, tm = 0.07;   // outer margins, canvas NDC
  std::vector<TPad*> pads;
  TPad* at(int ix, int iy){ return pads[iy*nx + ix]; }
  bool left(int ix){ return ix == 0; }      bool right(int ix){ return ix == nx-1; }
  bool top(int iy){ return iy == 0; }       bool bottom(int iy){ return iy == ny-1; }
  double padW(int ix){ return (1. - lm - rm)/nx + (left(ix) ? lm : 0.) + (right(ix) ? rm : 0.); }
  double padH(int iy){ return (1. - bm - tm)/ny + (top(iy) ? tm : 0.) + (bottom(iy) ? bm : 0.); }
  // frame edges in the pad's own NDC
  double frameLeft(int ix){ return left(ix) ? lm/padW(ix) : 0.; }
  double frameTop(int iy){ return 1. - (top(iy) ? tm/padH(iy) : 0.); }
  double frameBottom(int iy){ return bottom(iy) ? bm/padH(iy) : 0.; }
  // outer-edge labels only, seam labels hidden, no per-pad titles
  void styleFrame(TH1F *fr, int ix, int iy, double labelSize = 0.055){
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); ax->SetLabelSize(labelSize); ax->SetNdivisions(505); ax->SetLabelOffset(0.012); }
    if(!left(ix))   fr->GetYaxis()->SetLabelSize(0.);
    if(!bottom(iy)) fr->GetXaxis()->SetLabelSize(0.);
    if(!right(ix) && bottom(iy)) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);   // "500" against the next pad's "100"
    if(!top(iy) && left(ix))     fr->GetYaxis()->ChangeLabel(-1, -1, 0.);   // top label against the pad above's "0"
  }
  // text at the frame's left edge + 0.05, 'down' pad-NDC below the frame top.
  // ROOT scales a text size by the SMALLER pad dimension, so on a wide 1 x N
  // canvas the narrow inner pads drew smaller labels than the edge pads (which
  // carry the margins); the size is rescaled so every pad's text is the same
  // fraction of the pad HEIGHT (2026-10-12).
  double sizeScale(){
    const double w = gPad->GetWw()*gPad->GetAbsWNDC(), h = gPad->GetWh()*gPad->GetAbsHNDC();
    return h/TMath::Min(w, h);
  }
  void text(int ix, int iy, double down, const char *s, double size = 0.062, int font = 42){
    TLatex la; la.SetNDC(); la.SetTextFont(font); la.SetTextSize(size*sizeScale()); la.SetTextAlign(11);
    la.DrawLatex(frameLeft(ix) + 0.05, frameTop(iy) - down, s);
  }
  // ySize: the y title's own size (default = size); a short y title like R_Z reads better larger
  void titles(TCanvas *cv, const char *xT, const char *yT, double size = 0.040, double yTitleX = 0.028, double xTitleY = 0.022, double ySize = -1.){
    cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(size);
    t.SetTextAlign(21); t.DrawLatex(lm + (1. - lm - rm)/2., xTitleY, xT);
    t.SetTextSize(ySize > 0. ? ySize : size);
    t.SetTextAngle(90); t.DrawLatex(yTitleX, bm + (1. - bm - tm)/2., yT);
  }
  // scale: text sizes are canvas-height fractions, so a wide 1 x N canvas needs scale > 1
  void cmsLabel(TCanvas *cv, const char *status = "Internal", const char *rightText = "#sqrt{#it{s}_{NN}} = 5.02 TeV", double scale = 1.){
    cv->cd(); TLatex t; t.SetNDC(); t.SetTextAlign(11);
    const double y = 1. - tm + 0.015*scale;
    t.SetTextFont(61); t.SetTextSize(0.050*scale); t.DrawLatex(lm, y, "CMS");
    // "CMS" is 0.085 wide on a 1000x900 canvas at size 0.050; text height scales with the canvas height
    const double cmsW = 0.100*scale*(double(cv->GetWh())/cv->GetWw())/0.9;   // "CMS" width plus a gap before the status
    t.SetTextFont(52); t.SetTextSize(0.038*scale); t.DrawLatex(lm + cmsW, y, status);
    t.SetTextFont(42); t.SetTextSize(0.036*scale); t.SetTextAlign(31); t.DrawLatex(1. - rm, y, rightText);
  }
};

inline GridPads makeGridPads(TCanvas *cv, int nx, int ny, double lm = 0.11, double rm = 0.03, double bm = 0.10, double tm = 0.07){
  GridPads g; g.nx = nx; g.ny = ny; g.lm = lm; g.rm = rm; g.bm = bm; g.tm = tm;
  const double iw = (1. - lm - rm)/nx, ih = (1. - bm - tm)/ny;
  for(int iy = 0; iy < ny; iy++) for(int ix = 0; ix < nx; ix++){
    double x1 = g.left(ix) ? 0. : lm + ix*iw, x2 = g.right(ix) ? 1. : lm + (ix+1)*iw;
    double y2 = g.top(iy) ? 1. : 1. - tm - iy*ih, y1 = g.bottom(iy) ? 0. : 1. - tm - (iy+1)*ih;
    cv->cd(); TPad *p = new TPad(Form("gridPad_%d_%d", ix, iy), "", x1, y1, x2, y2); p->Draw(); p->cd();
    double w = x2 - x1, h = y2 - y1;
    p->SetLeftMargin(g.left(ix) ? lm/w : 0.); p->SetRightMargin(g.right(ix) ? rm/w : 0.);
    p->SetBottomMargin(g.bottom(iy) ? bm/h : 0.); p->SetTopMargin(g.top(iy) ? tm/h : 0.);
    p->SetTicks(1, 1);
    g.pads.push_back(p);
  }
  return g;
}
