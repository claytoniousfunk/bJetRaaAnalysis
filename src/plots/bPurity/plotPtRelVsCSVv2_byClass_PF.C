// The b / c / light muon ptRel x CSVv2 TEMPLATES of the nominal 2D purity fit, pp and the four PbPb classes side by
// side for ONE jet-pT window (2026-11-22, user: "show the 2d templates", high-pT meeting deck). Copy of
// plotPtRelVsCSVv2_PYTHIA_PH.C (same scans, same sample combination, same normalization and colour scale), with
// columns = systems instead of jet-pT windows, the b template at the nominal g->bb share (natural x 1.175, as
// gsMult in fitPtRelCSVv2_2D_pp_PF.C), CSVv2 edges that include 0.54, and the three category edges of the 4cat fit
// (0.54 / 0.84 / 0.96) marked with drawEdges = true (off by default).
//   pp:   PYTHIA DiJet 2026-10-24          PbPb: PYTHIA+HYDJET DiJet / BJet / MuJet pThat-30 2026-10-26
// Figure: figures/bPurity/PFJets_PbPb/csvV2/ptRelVsCSVv2_2D_templates_byClass_<lo>to<hi>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPtRelVsCSVv2_byClass_PF.C(100., 120.)'
#include "plotPtRelVsCSVv2_PYTHIA_PH.C"

namespace pcc {
using namespace pcv;
const double gsMultNom = 1.175;
const double edges[] = {0., 0.02, 0.04, 0.06, 0.1, 0.16, 0.24, 0.32, 0.4, 0.48, 0.54, 0.6, 0.7, 0.8, 0.84, 0.88, 0.92, 0.96, 0.98, 1.0};
const int nE = sizeof(edges)/sizeof(double) - 1;
const double catEdge[3] = {0.54, 0.84, 0.96};
const int NSYS = 5;   // pp, 50-80, 30-50, 10-30, 0-10
const char *sysLabel[NSYS] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const int clsOf[NSYS] = {-1, 3, 2, 1, 0};

// rebin a pcv map (csvEdges x ptRel) onto the finer native-grid map: project the 3D maps again with our edges
TH2D* rebinned(TFile *f, const std::vector<TString> &names, double lo, double hi, const char *name){
  TH2D *out = nullptr;
  for(const TString &nm : names){
    TH3D *h = nullptr; f->GetObject(nm, h);
    if(!h){ printf("ERROR: %s missing in %s\n", nm.Data(), f->GetName()); return nullptr; }
    TH3D *c = (TH3D*) h->Clone(Form("%s_%s", name, nm.Data())); c->SetDirectory(nullptr);
    c->GetYaxis()->SetRange(c->GetYaxis()->FindBin(lo + 1e-6), c->GetYaxis()->FindBin(hi - 1e-6));
    c->GetZaxis()->SetRange(2, c->GetNbinsZ());
    TH2D *p = (TH2D*) c->Project3D("xz"); p->SetName(Form("%s_%s_p", name, nm.Data())); p->SetDirectory(nullptr);
    if(!out) out = p; else { out->Add(p); delete p; }
    delete c;
  }
  const int ny = (int)(5./ptRelWidth + 0.5);
  TH2D *r = new TH2D(name, "", nE, edges, ny, 0., 5.); r->SetDirectory(nullptr); r->Sumw2();
  for(int i = 1; i <= out->GetNbinsX(); i++) for(int j = 1; j <= out->GetNbinsY(); j++){
    const double x = out->GetXaxis()->GetBinCenter(i), y = out->GetYaxis()->GetBinCenter(j);
    if(x < 0. || x >= 1. || y < 0. || y >= 5.) continue;
    const int b = r->FindBin(x, y);
    r->SetBinContent(b, r->GetBinContent(b) + out->GetBinContent(i, j));
    r->SetBinError(b, std::hypot(r->GetBinError(b), out->GetBinError(i, j)));
  }
  delete out;
  return r;
}
TH2D* combined(TFile **fS, const std::vector<int> &smp, const std::vector<const char*> &fls, int c, double lo, double hi, const char *name){
  std::vector<TH2D*> m; std::vector<double> ne; double wsum = 0.;
  for(int s : smp){ TH2D *h = rebinned(fS[s], phNames(fls, c), lo, hi, Form("%s_%s", name, sName[s])); if(!h) return nullptr;
                    m.push_back(h); ne.push_back(h->Integral() > 0. ? neff(h) : 0.); wsum += ne.back(); }
  TH2D *out = (TH2D*) m[0]->Clone(name); out->Reset(); out->SetDirectory(nullptr);
  for(size_t k = 0; k < m.size(); k++){ if(ne[k] <= 0.) continue; out->Add(m[k], (ne[k]/wsum)/m[k]->Integral()); }
  for(TH2D *h : m) delete h;
  return out;
}
// unit-area FC and GS maps mixed at the nominal share min(1, natural x 1.175)
TH2D* mixB(TH2D *fc, TH2D *gs, double natShare, const char *name){
  const double sh = std::min(1., natShare*gsMultNom);
  TH2D *b = (TH2D*) fc->Clone(name); b->SetDirectory(nullptr);
  if(b->Integral() > 0.) b->Scale((1. - sh)/b->Integral());
  if(gs->Integral() > 0.) b->Add(gs, sh/gs->Integral());
  return b;
}
} // namespace pcc

void plotPtRelVsCSVv2_byClass_PF(double lo = 100., double hi = 120., bool drawEdges = false){
  using namespace pcc;
  initPlotStyle();
  TH2D *m[3][NSYS];
  // ---- pp PYTHIA
  {
    TFile *f = TFile::Open(Form("%s/%s", repo, ppMC));
    if(!f || f->IsZombie()){ printf("ERROR: cannot open %s\n", ppMC); return; }
    auto nm = [](std::vector<const char*> fls){ std::vector<TString> v; for(const char *fl : fls) v.push_back(Form("%s_%s", h3, fl)); return v; };
    TH2D *fc = rebinned(f, nm({"bJets"}), lo, hi, "ppFC"), *gs = rebinned(f, nm({"bGSJets"}), lo, hi, "ppGS");
    if(!fc || !gs) return;
    const double nat = gs->Integral()/(fc->Integral() + gs->Integral());
    m[0][0] = mixB(fc, gs, nat, "ppB");
    m[1][0] = rebinned(f, nm({"cJets"}), lo, hi, "ppC");
    m[2][0] = rebinned(f, nm({"dJets", "uJets", "sJets", "gJets"}), lo, hi, "ppL");
    printf("pp: natural g->bb share %.3f, effective entries b / c / light %.0f / %.0f / %.0f\n", nat, neff(fc) + neff(gs), neff(m[1][0]), neff(m[2][0]));
  }
  // ---- PYTHIA+HYDJET
  {
    TFile *fS[NS];
    for(int s = 0; s < NS; s++){ fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s]))); if(!fS[s] || fS[s]->IsZombie()){ printf("ERROR: P+H %s\n", sName[s]); return; } }
    for(int k = 1; k < NSYS; k++){
      const int c = clsOf[k];
      TH2D *fc = combined(fS, {0, 1, 2}, {"bJets"}, c, lo, hi, Form("phFC%d", c));
      TH2D *gs = combined(fS, {0, 1, 2}, {"bGSJets"}, c, lo, hi, Form("phGS%d", c));
      TH2D *dFC = rebinned(fS[0], phNames({"bJets"}, c), lo, hi, Form("djFC%d", c));
      TH2D *dGS = rebinned(fS[0], phNames({"bGSJets"}, c), lo, hi, Form("djGS%d", c));
      if(!fc || !gs || !dFC || !dGS) return;
      const double yB = dFC->Integral() + dGS->Integral(), nat = yB > 0. ? dGS->Integral()/yB : 0.;
      m[0][k] = mixB(fc, gs, nat, Form("phB%d", c));
      m[1][k] = combined(fS, {0, 2}, {"cJets"}, c, lo, hi, Form("phC%d", c));
      m[2][k] = combined(fS, {0, 1, 2}, {"dJets", "uJets", "sJets", "gJets"}, c, lo, hi, Form("phL%d", c));
      if(!m[1][k] || !m[2][k]) return;
      printf("%s: natural g->bb share %.3f\n", cName[c], nat);
      delete fc; delete gs; delete dFC; delete dGS;
    }
  }
  // ---- figure, 3 rows (b, c, light) x 5 systems; one text size throughout (2026-11-23)
  gStyle->SetPalette(kViridis); gStyle->SetNumberContours(99);
  TCanvas *cv = new TCanvas("cvByClass", "", 2200, 1650);
  const double lm = 0.115, rm = 0.085, bm = 0.105, tm = 0.115;
  const int pxTxt = 50, pxTick = 42;                 // every label / every tick label, in pixels
  GridPads g = makeGridPads(cv, NSYS, 3, lm, rm, bm, tm);
  const double zMin = 3e-3, zMax = 30.;
  for(int row = 0; row < 3; row++) for(int k = 0; k < NSYS; k++){
    TH2D *h = (TH2D*) m[row][k]->Clone(Form("draw%d_%d", row, k)); h->SetDirectory(nullptr);
    if(h->Integral() > 0.) h->Scale(1./h->Integral(), "width");
    g.at(k, row)->cd(); gPad->SetLogz();
    TH1F *fr = gPad->DrawFrame(0., 0., 1., 5.); g.styleFrame(fr, k, row);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetTickLength(0.02); }
    fr->GetXaxis()->SetLabelSize(g.bottom(row) ? pxTick : 0); fr->GetYaxis()->SetLabelSize(g.left(k) ? pxTick : 0);
    fr->GetXaxis()->SetNdivisions(505); fr->GetYaxis()->SetNdivisions(505);
    if(!g.left(k))    fr->GetXaxis()->ChangeLabel(1, -1, 0.);   // "0" against the previous pad's last label
    if(!g.bottom(row)) fr->GetYaxis()->ChangeLabel(1, -1, 0.);  // "0" clipped by the pad below
    h->SetMinimum(zMin); h->SetMaximum(zMax);
    h->Draw(k == NSYS - 1 ? "COLZ SAME" : "COL SAME");
    if(k == NSYS - 1){
      gPad->Update();
      TPaletteAxis *pal = (TPaletteAxis*) h->GetListOfFunctions()->FindObject("palette");
      if(pal){ const double x1 = 1. - gPad->GetRightMargin(); pal->SetX1NDC(x1 + 0.03); pal->SetX2NDC(x1 + 0.11); pal->SetY1NDC(gPad->GetBottomMargin()); pal->SetY2NDC(1. - gPad->GetTopMargin());
               pal->SetLabelFont(43); pal->SetLabelSize(pxTick); }
    }
    if(drawEdges) for(double e : catEdge){ TLine *l = new TLine(e, 0., e, 5.); l->SetLineWidth(4); l->SetLineStyle(7); l->SetLineColor(kRed + 1); l->Draw(); }
    gPad->RedrawAxis();
  }
  cv->cd();
  const double iw = (1. - lm - rm)/NSYS, ih = (1. - bm - tm)/3.;
  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(pxTxt);
  // column labels
  t.SetTextAlign(21);
  for(int k = 0; k < NSYS; k++) t.DrawLatex(lm + (k + 0.5)*iw, 1. - tm + 0.012, sysLabel[k]);
  // rows: flavor (outer) and the y title (inner), the same size
  const char *flav[3] = {"#it{b} jets", "#it{c} jets", "light jets"};
  t.SetTextAngle(90);
  for(int r = 0; r < 3; r++){
    const double yc = 1. - tm - (r + 0.5)*ih;
    t.SetTextFont(63); t.DrawLatex(0.022, yc, flav[r]);
    t.SetTextFont(43); t.DrawLatex(0.058, yc, "#it{p}_{T}^{rel} (GeV)");
  }
  t.DrawLatex(0.995, bm + (1. - bm - tm)/2., "Probability density");
  // x title
  t.SetTextAngle(0); t.SetTextAlign(21);
  t.DrawLatex(lm + (1. - lm - rm)/2., 0.03, "CSVv2 discriminant");
  // header: CMS label left; jet-pT window and energy right
  const double yH = 1. - tm + 0.065;
  t.SetTextAlign(11); t.SetTextFont(63); t.SetTextSize(pxTxt + 14); t.DrawLatex(lm, yH, "CMS");
  t.SetTextFont(53); t.SetTextSize(pxTxt); t.DrawLatex(lm + 0.075, yH, "Simulation Internal");
  t.SetTextFont(43); t.SetTextAlign(31);
  t.DrawLatex(1. - rm, yH, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV,  #sqrt{#it{s}_{NN}} = 5.02 TeV%s", lo, hi,
                                drawEdges ? Form(",  #color[%d]{- - -} category edges", kRed + 1) : ""));
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + Form("ptRelVsCSVv2_2D_templates_byClass_%.0fto%.0f.pdf", lo, hi));
}
