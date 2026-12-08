// The muon ptRel x CSVv2 TEMPLATES of the nominal surface purity fit, as the fit uses them (2026-12-07, user: remake
// the 2D template maps with the fit's binning and jet-pT windows). Built per window by buildPP / buildPb through
// plotTemplateShapesByFlavor_PF.C (included): 25 CSVv2 bins of 0.04 (jets without a value in the first) x 25 ptRel bins
// of 0.2 GeV, the 8 windows 80-90 ... 200-300 GeV, b at the nominal g->bb share (natural x 1.175), c, light = u+d+s+g.
// Layout after plotPtRelVsCSVv2_PYTHIA_PH.C (copy of its drawMaps): rows b / c / light, columns = windows, each panel
// unit integral, shown as density per unit CSVv2 per GeV, common log color scale. Cells without simulated jets are white.
// Figures: figures/bPurity/PFJets_PbPb/csvV2/templateSurfaces/templateSurfaces_<pp|PbPb_C4..C1>.pdf
// Same day (user): the DATA the fit fits, one figure, rows pp and PbPb 50-80 ... 0-10% (PbPb after the per-event
// uncorrelated muon-jet pair subtraction): dataSurfaces_ppPbPb.pdf
// Usage (from src/plots/bPurity/):  root -l -b -q plotTemplateSurfaces_PF.C
#include "plotTemplateShapesByFlavor_PF.C"
#include "TH2D.h"
#include "TPaletteAxis.h"
#include "../../../headers/plotting/gridPads.h"

namespace tsurf {
using namespace tshape;

TH2D* surface(const double n[][NPR], const char *name){
  TH2D *m = new TH2D(name, "", K, 0., 1., nPR, 0., 5.); m->SetDirectory(nullptr);
  for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) m->SetBinContent(k + 1, j + 1, n[k][j]);
  if(m->Integral() > 0.) m->Scale(1./m->Integral(), "width");
  return m;
}

// maps: row-major, nRow rows x NG windows
void draw(const std::vector<TH2D*> &maps, const std::vector<TString> &rows, const char *status, const TString header, const TString out){
  gStyle->SetPalette(kViridis); gStyle->SetNumberContours(99);
  const int pxLabel = 42, pxTitle = 56, pxPanel = 46, nRow = rows.size();
  const double H = 424. + 399.*nRow;   // 399 px per row, 224 px above and 200 px below the panels
  TCanvas *cv = new TCanvas(Form("cvS_%s", out.Data()), "", 3300, (int) H);
  const double lm = 0.065, rm = 0.075, bm = 184./H, tm = 224./H;
  GridPads g = makeGridPads(cv, NG, nRow, lm, rm, bm, tm);
  const double zMin = 3e-3, zMax = 30.;
  for(int row = 0; row < nRow; row++) for(int w = 0; w < NG; w++){
    TH2D *m = maps[row*NG + w];
    g.at(w, row)->cd(); gPad->SetLogz();
    TH1F *fr = gPad->DrawFrame(0., 0., 1., 5.); g.styleFrame(fr, w, row);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetTickLength(0.025); }
    fr->GetXaxis()->SetLabelSize(g.bottom(row) ? pxLabel : 0); fr->GetYaxis()->SetLabelSize(g.left(w) ? pxLabel : 0);
    fr->GetXaxis()->SetNdivisions(205);
    if(w > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);   // the "0" on the seam is half clipped
    m->SetMinimum(zMin); m->SetMaximum(zMax);
    m->Draw(w == NG - 1 ? "COLZ SAME" : "COL SAME");
    if(w == NG - 1){
      gPad->Update();
      TPaletteAxis *pal = (TPaletteAxis*) m->GetListOfFunctions()->FindObject("palette");
      if(pal){ const double x1 = 1. - gPad->GetRightMargin(); pal->SetX1NDC(x1 + 0.03); pal->SetX2NDC(x1 + 0.11);
               pal->SetY1NDC(gPad->GetBottomMargin()); pal->SetY2NDC(1. - gPad->GetTopMargin()); pal->SetLabelFont(43); pal->SetLabelSize(pxLabel - 6); }
    }
    gPad->RedrawAxis();
  }
  cv->cd();
  const double iw = (1. - lm - rm)/NG, ih = (1. - bm - tm)/nRow, mid = bm + 0.5*(1. - bm - tm);
  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(pxPanel); t.SetTextAlign(21);
  for(int w = 0; w < NG; w++) t.DrawLatex(lm + (w + 0.5)*iw, 1. - tm + 22./H, Form("%.0f-%.0f GeV", gLo[w], gHi[w]));
  t.SetTextFont(63); t.SetTextSize(pxPanel); t.SetTextAngle(90);
  for(int row = 0; row < nRow; row++) t.DrawLatex(0.020, 1. - tm - (row + 0.5)*ih, rows[row]);
  t.SetTextFont(43); t.SetTextSize(pxTitle - 6); t.DrawLatex(0.042, mid, "muon #it{p}_{T}^{rel} (GeV)");
  t.DrawLatex(0.992, mid, "probability density");
  t.SetTextAngle(0); t.SetTextSize(pxTitle); t.SetTextAlign(31);
  t.DrawLatex(1. - rm, 29./H, "CSVv2 discriminant");
  const double y = 1. - 104./H;
  t.SetTextAlign(11); t.SetTextFont(63); t.SetTextSize(70); t.DrawLatex(lm, y, "CMS");
  t.SetTextFont(53); t.SetTextSize(56); t.DrawLatex(lm + 0.055, y, status);
  t.SetTextFont(43); t.SetTextAlign(31); t.DrawLatex(1. - rm, y, header);
  savePdfTight(cv, out);
  printf("figure %s\n", out.Data());
}
} // namespace tsurf

void plotTemplateSurfaces_PF(){
  using namespace tshape; using namespace plow; using namespace pcut;
  K = 25; for(int k = 0; k < K; k++) catUp[k] = (k + 1.)/K; catUp[K - 1] = 1.01;   // the fit's CSVv2 bins
  setJetCollection("PFJets"); initPlotStyle(); gStyle->SetOptStat(0);
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
  TFile *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fD || !fM || !fDpb || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  const TString dir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/templateSurfaces/", repo); gSystem->mkdir(dir, true);
  const int NSYS = 5, cls[NSYS] = {-1, 3, 2, 1, 0};
  const char *tag[NSYS] = {"pp", "PbPb_C4", "PbPb_C3", "PbPb_C2", "PbPb_C1"};
  const char *cent[NSYS] = {"", "50-80%", "30-50%", "10-30%", "0-10%"};
  static Win X[tshape::NG];
  std::vector<TH2D*> data;
  for(int s = 0; s < NSYS; s++){
    std::vector<TH2D*> tpl[NF];
    for(int w = 0; w < tshape::NG; w++){
      double nb = 0., nl = 0.;
      if(s == 0){ if(!buildPP(fD, fM, gLo[w], gHi[w], X[w])) return; }
      else if(!buildPb(fDpb, cls[s], gLo[w], gHi[w], X[w], nb, nl)) return;
      for(int F = 0; F < NF; F++) tpl[F].push_back(tsurf::surface(X[w].t[F].n, Form("t_%d_%d_%d", s, F, w)));
      data.push_back(tsurf::surface(X[w].d, Form("d_%d_%d", s, w)));
      int neg = 0; double all = 0., sneg = 0.;
      for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ all += X[w].d[k][j]; if(X[w].d[k][j] < 0.){ neg++; sneg += X[w].d[k][j]; } }
      printf("data %-8s %3.0f-%3.0f GeV: %8.0f jets, %2d negative cells (%.2f%%)\n", tag[s], gLo[w], gHi[w], all, neg, all > 0. ? -100.*sneg/all : 0.);
    }
    std::vector<TH2D*> m; for(int F = 0; F < NF; F++) m.insert(m.end(), tpl[F].begin(), tpl[F].end());
    tsurf::draw(m, {"b jets", "c jets", "light jets"}, "Simulation Internal",
                s == 0 ? TString("PYTHIA 8,  pp (5.02 TeV)") : TString::Format("PYTHIA 8 + HYDJET,  PbPb %s (5.02 TeV)", cent[s]),
                dir + Form("templateSurfaces_%s.pdf", tag[s]));
  }
  tsurf::draw(data, {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"}, "Internal", "Data,  5.02 TeV", dir + "dataSurfaces_ppPbPb.pdf");
}
