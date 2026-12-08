// Muon ptRel vs the DeepCSV b-tag discriminant of muon-tagged jets, b and light, in jet-pT windows,
// pp PYTHIA (2026-10-22, user). Reads the ptRel x jet pT x DeepCSV maps of PYTHIA_scan.C
// (h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn_<flavor>, headers/AnalysisSetup/ptRelDeepCSV3D.h;
// same selection and weights as the ptRel templates: triggered, muon-tagged reco jets, nominal jet pT).
//   b     = bJets (flavor creation) + bGSJets (g -> bb), the natural PYTHIA share
//   light = dJets + uJets + sJets + gJets
// Jets the tagger did not evaluate (DeepCSV bin [-2, 0)) are left out of every figure.
//
// Figures (figures/bPurity/PFJets_pp/deepCSV/):
//   ptRelVsDeepCSV_2D_<tag>.pdf      3 rows (b, c, light) x the jet-pT windows: ptRel vs DeepCSV, each panel
//                                    normalized to unit integral, as probability density per unit DeepCSV per GeV (variable DeepCSV bins), log color scale
//                                    shared by every panel; dashed red line = DeepCSV medium working point 0.4184
//   meanPtRelVsDeepCSV_<tag>.pdf     mean ptRel vs DeepCSV, b and light, one panel per jet-pT window
//   ptRelInDeepCSVSlices_<tag>.pdf   ptRel shapes in DeepCSV slices (< 0.1, 0.1-0.4, > 0.4), b and light rows
//   deepCSVEff_bJets_<tag>.pdf       DeepCSV b-tag efficiency of muon-tagged b jets vs jet pT, loose / medium / tight
//
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPtRelVsDeepCSV_PYTHIA.C()'
#include "TFile.h"
#include "TH3D.h"
#include "TH2D.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TProfile.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TColor.h"
#include "TSystem.h"
#include "TPaletteAxis.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

namespace pdc {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const int NW = 6;
const double wLo[NW] = {60., 80., 100., 120., 150., 200.}, wHi[NW] = {80., 100., 120., 150., 200., 300.};
// DeepCSV bins: fine near 0 (light) and near 1 (b), every edge on the scan's 0.02 grid
const double dcsvEdges[] = {0., 0.02, 0.04, 0.06, 0.1, 0.16, 0.24, 0.32, 0.4, 0.5, 0.6, 0.7, 0.8, 0.88, 0.94, 0.98, 1.0};
const int nDcsv = sizeof(dcsvEdges)/sizeof(double) - 1;
const double ptRelWidth = 0.25;
const int pxLabel = 30, pxTitle = 40, pxPanel = 32, pxLeg = 32, pxInfo = 28;

// sum of flavors, projected onto (DeepCSV, ptRel) over the jet-pT window, evaluated jets only
TH2D* mapFor(TFile *f, std::vector<const char*> fls, double lo, double hi, const char *name){
  TH2D *out = nullptr;
  for(const char *fl : fls){
    TH3D *h = nullptr; f->GetObject(Form("h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn_%s", fl), h);
    if(!h){ printf("ERROR: map for %s missing\n", fl); return nullptr; }
    TH3D *c = (TH3D*) h->Clone(Form("%s_%s", name, fl)); c->SetDirectory(nullptr);
    c->GetYaxis()->SetRange(c->GetYaxis()->FindBin(lo + 1e-6), c->GetYaxis()->FindBin(hi - 1e-6));
    c->GetZaxis()->SetRange(2, c->GetNbinsZ());          // DeepCSV >= 0 (bin 1 = not evaluated)
    TH2D *p = (TH2D*) c->Project3D("xz");                 // y = ptRel (x of the 3D), x = DeepCSV (z of the 3D)
    p->SetName(Form("%s_%s_p", name, fl)); p->SetDirectory(nullptr);
    if(!out) out = p; else { out->Add(p); delete p; }
    delete c;
  }
  // DeepCSV in dcsvEdges, ptRel 0-5 in ptRelWidth (bin centres of the native bins)
  const int ny = (int)(5./ptRelWidth + 0.5);
  TH2D *r = new TH2D(name, "", nDcsv, dcsvEdges, ny, 0., 5.); r->SetDirectory(nullptr); r->Sumw2();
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
// mean ptRel (and its error) per DeepCSV bin
TH1D* meanPtRel(TH2D *m, const char *name){
  TH1D *h = new TH1D(name, "", nDcsv, dcsvEdges); h->SetDirectory(nullptr);
  for(int i = 1; i <= m->GetNbinsX(); i++){
    double sw = 0., swy = 0., swy2 = 0., sw2 = 0.;
    for(int j = 1; j <= m->GetNbinsY(); j++){
      const double w = m->GetBinContent(i, j), y = m->GetYaxis()->GetBinCenter(j), e = m->GetBinError(i, j);
      sw += w; swy += w*y; swy2 += w*y*y; sw2 += e*e;
    }
    if(sw <= 0. || sw2 <= 0.){ h->SetBinContent(i, -999.); continue; }
    const double mu = swy/sw, var = TMath::Max(0., swy2/sw - mu*mu), neff = sw*sw/sw2;
    h->SetBinContent(i, mu); h->SetBinError(i, neff > 1. ? sqrt(var/neff) : 0.);
    if(neff < 5.) { h->SetBinContent(i, -999.); h->SetBinError(i, 0.); }   // too few effective jets for a mean
  }
  return h;
}
} // namespace pdc

void plotPtRelVsDeepCSV_PYTHIA(TString file = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-22.root",
                               TString tag = "PYTHIA_DiJet_2026-10-22"){
  using namespace pdc;
  initPlotStyle();
  TFile *f = TFile::Open(file);
  if(!f || f->IsZombie()){ printf("ERROR: cannot open %s\n", file.Data()); return; }
  const TString outDir = Form("%s/figures/bPurity/PFJets_pp/deepCSV/", repo);
  gSystem->mkdir(outDir, true);

  TH2D *mB[NW], *mC[NW], *mL[NW];
  for(int w = 0; w < NW; w++){
    mB[w] = mapFor(f, {"bJets", "bGSJets"}, wLo[w], wHi[w], Form("mB%d", w));
    mC[w] = mapFor(f, {"cJets"}, wLo[w], wHi[w], Form("mC%d", w));
    mL[w] = mapFor(f, {"dJets", "uJets", "sJets", "gJets"}, wLo[w], wHi[w], Form("mL%d", w));
    if(!mB[w] || !mC[w] || !mL[w]) return;
    printf("%3.0f-%3.0f GeV: b %.3g (eff. entries), light %.3g; fraction above DeepCSV 0.4184: b %.3f, light %.3f\n", wLo[w], wHi[w],
           pow(mB[w]->Integral(), 2)/TMath::Max(1e-30, [&]{ double s = 0; for(int i = 0; i < mB[w]->GetNcells(); i++) s += pow(mB[w]->GetBinError(i), 2); return s; }()),
           pow(mL[w]->Integral(), 2)/TMath::Max(1e-30, [&]{ double s = 0; for(int i = 0; i < mL[w]->GetNcells(); i++) s += pow(mL[w]->GetBinError(i), 2); return s; }()),
           mB[w]->Integral(mB[w]->GetXaxis()->FindBin(0.4184), mB[w]->GetNbinsX(), 1, mB[w]->GetNbinsY())/mB[w]->Integral(),
           mL[w]->Integral(mL[w]->GetXaxis()->FindBin(0.4184), mL[w]->GetNbinsX(), 1, mL[w]->GetNbinsY())/mL[w]->Integral());
  }

  // ---- figure 1: 2D maps, probability density per unit DeepCSV per GeV of ptRel
  {
    gStyle->SetPalette(kViridis); gStyle->SetNumberContours(99);
    TCanvas *cv = new TCanvas("cv2d", "", 2200, 1700);
    const double lm = 0.075, rm = 0.075, bm = 0.075, tm = 0.15;
    GridPads g = makeGridPads(cv, NW, 3, lm, rm, bm, tm);
    TH2D **rowMap[3] = {mB, mC, mL};
    const double zMin = 3e-3, zMax = 30.;
    for(int row = 0; row < 3; row++) for(int w = 0; w < NW; w++){
      TH2D *m = (TH2D*) rowMap[row][w]->Clone(Form("draw%d_%d", row, w)); m->SetDirectory(nullptr);
      m->Scale(1./m->Integral(), "width");   // unit integral, then per unit DeepCSV per GeV
      g.at(w, row)->cd(); gPad->SetLogz();
      TH1F *fr = gPad->DrawFrame(0., 0., 1., 5.); g.styleFrame(fr, w, row);
      for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetTickLength(0.02); }
      fr->GetXaxis()->SetLabelSize(g.bottom(row) ? pxLabel : 0); fr->GetYaxis()->SetLabelSize(g.left(w) ? pxLabel : 0);
      fr->GetXaxis()->SetNdivisions(505);
      m->SetMinimum(zMin); m->SetMaximum(zMax);
      m->Draw(w == NW - 1 ? "COLZ SAME" : "COL SAME");
      if(w == NW - 1){
        gPad->Update();
        TPaletteAxis *pal = (TPaletteAxis*) m->GetListOfFunctions()->FindObject("palette");
        if(pal){ const double x1 = 1. - gPad->GetRightMargin(); pal->SetX1NDC(x1 + 0.03); pal->SetX2NDC(x1 + 0.11); pal->SetY1NDC(gPad->GetBottomMargin()); pal->SetY2NDC(1. - gPad->GetTopMargin());
                 pal->SetLabelFont(43); pal->SetLabelSize(pxLabel - 4); }
      }
      TLine *wp = new TLine(0.4184, 0., 0.4184, 5.); wp->SetLineWidth(4); wp->SetLineStyle(7); wp->SetLineColor(kRed + 1); wp->Draw();   // medium working point
      gPad->RedrawAxis();
    }
    cv->cd();
    // column titles (jet-pT windows) above the top row, row titles left of the y axis
    const double iw = (1. - lm - rm)/NW, ih = (1. - bm - tm)/3.;
    TLatex t; t.SetNDC(); t.SetTextFont(43);
    t.SetTextSize(pxPanel); t.SetTextAlign(21);
    for(int w = 0; w < NW; w++) t.DrawLatex(lm + (w + 0.5)*iw, 1. - tm + 0.012, Form("%.0f-%.0f GeV", wLo[w], wHi[w]));
    t.SetTextFont(63); t.SetTextSize(pxTitle); t.SetTextAngle(90);
    t.DrawLatex(0.016, 1. - tm - 0.5*ih, "b jets"); t.DrawLatex(0.016, 1. - tm - 1.5*ih, "c jets"); t.DrawLatex(0.016, bm + 0.5*ih, "light jets");
    t.SetTextFont(43); t.SetTextSize(pxInfo); t.DrawLatex(0.04, bm + (1. - bm - tm)/2., "Muon #it{p}_{T}^{rel} (GeV)");
    t.DrawLatex(0.992, bm + (1. - bm - tm)/2., "Probability density");
    t.SetTextAngle(0); t.SetTextSize(pxTitle); t.SetTextAlign(21);
    t.DrawLatex(lm + (1. - lm - rm)/2., 0.012, "DeepCSV b-tag discriminant");
    t.SetTextSize(pxInfo); t.SetTextAlign(11);
    t.DrawLatex(lm, 0.895, "PYTHIA 8, muon-tagged anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6, #it{p}_{T}^{#mu} > 15 GeV");
    { GridPads gh = g; gh.tm = 0.06; gh.cmsLabel(cv, "Simulation Internal", "pp (5.02 TeV)", 1.2); }
    savePdfTight(cv, outDir + "ptRelVsDeepCSV_2D_" + tag + ".pdf");
  }
  // ---- figure 2: mean ptRel vs DeepCSV, b and light
  {
    TCanvas *cv = new TCanvas("cvMean", "", 2200, 800);
    GridPads g = makeGridPads(cv, NW, 1, 0.07, 0.012, 0.16, 0.24);
    TH1D *lb = nullptr, *ll = nullptr;
    for(int w = 0; w < NW; w++){
      TH1F *fr = nullptr; g.at(w, 0)->cd(); fr = gPad->DrawFrame(0., 0., 1., 2.6); g.styleFrame(fr, w, 0);
      for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}) a->SetLabelFont(43);
      fr->GetXaxis()->SetLabelSize(pxLabel); fr->GetYaxis()->SetLabelSize(w == 0 ? pxLabel : 0); fr->GetXaxis()->SetNdivisions(505);
      TLine *wp = new TLine(0.4184, 0., 0.4184, 2.6); wp->SetLineWidth(4); wp->SetLineStyle(7); wp->SetLineColor(kRed + 1); wp->Draw();   // medium working point
      TH1D *pb = meanPtRel(mB[w], Form("pb%d", w)), *pl = meanPtRel(mL[w], Form("pl%d", w));
      styleH(pb, okabeHex[1], markFilledCircle, 2.4); pb->SetLineWidth(4); pb->Draw("E1 X0 SAME");
      styleH(pl, okabeHex[5], markOpenSquare, 2.6);  pl->SetLineWidth(4); pl->Draw("E1 X0 SAME");
      if(w == 0){ lb = pb; ll = pl; }
      gPad->RedrawAxis();
      TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(pxPanel); la.SetTextAlign(13);
      la.DrawLatex(g.frameLeft(w) + 0.06, g.frameTop(0) - 0.05, Form("%.0f-%.0f GeV", wLo[w], wHi[w]));
    }
    cv->cd();
    TLegend *lg = new TLegend(0.07, 0.78, 0.55, 0.90); lg->SetNColumns(3); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(pxLeg);
    lg->AddEntry(lb, "b jets", "pe"); lg->AddEntry(ll, "light jets", "pe");
    TLine *dummy = new TLine(); dummy->SetLineWidth(4); dummy->SetLineStyle(7); dummy->SetLineColor(kRed + 1);
    lg->AddEntry(dummy, "medium WP (0.4184)", "l"); lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(pxInfo); t.SetTextAlign(31);
    t.DrawLatex(0.988, 0.845, "PYTHIA 8, muon-tagged anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6, #it{p}_{T}^{#mu} > 15 GeV");
    t.SetTextSize(pxTitle); t.SetTextAlign(21);
    t.DrawLatex(0.07 + (1. - 0.07 - 0.012)/2., 0.02, "DeepCSV b-tag discriminant");
    t.SetTextAngle(90); t.DrawLatex(0.022, 0.16 + (1. - 0.16 - 0.24)/2., "Mean muon #it{p}_{T}^{rel} (GeV)");
    { GridPads gh = g; gh.tm = 0.06; gh.cmsLabel(cv, "Simulation Internal", "pp (5.02 TeV)", 1.35); }
    savePdfTight(cv, outDir + "meanPtRelVsDeepCSV_" + tag + ".pdf");
  }
  // ---- figure 3: ptRel shapes in DeepCSV slices, b vs light
  {
    const int NSl = 3; const double slLo[NSl] = {0., 0.1, 0.4}, slHi[NSl] = {0.1, 0.4, 1.0};
    const char *slLab[NSl] = {"DeepCSV < 0.1", "0.1 < DeepCSV < 0.4", "DeepCSV > 0.4"};
    const char *hexSl[NSl] = {okabeHex[5], okabeHex[3], okabeHex[6]}; const int mkSl[NSl] = {markOpenCircle, markOpenSquare, markFilledDiamond};
    TCanvas *cv = new TCanvas("cvSl", "", 2200, 1150);
    const double lm = 0.07, rm = 0.012, bm = 0.10, tm = 0.20;
    GridPads g = makeGridPads(cv, NW, 2, lm, rm, bm, tm);
    TH1D *leg[NSl] = {nullptr};
    for(int row = 0; row < 2; row++) for(int w = 0; w < NW; w++){
      TH2D *m = row == 0 ? mB[w] : mL[w];
      std::vector<TH1D*> hs; double ymax = 0.;
      for(int k = 0; k < NSl; k++){
        TH1D *h = m->ProjectionY(Form("sl%d_%d_%d", row, w, k), m->GetXaxis()->FindBin(slLo[k] + 1e-6), m->GetXaxis()->FindBin(slHi[k] - 1e-6));
        h->SetDirectory(nullptr); h->Rebin(2);   // 0.5 GeV: the light slices are sparse
        double sw2 = 0.; for(int i = 1; i <= h->GetNbinsX(); i++) sw2 += pow(h->GetBinError(i), 2);
        const double neff = sw2 > 0. ? pow(h->Integral(), 2)/sw2 : 0.;
        if(h->Integral() <= 0. || neff < 20.){ hs.push_back(nullptr); continue; }   // too few effective jets for a shape
        h->Scale(1./h->Integral(), "width");
        for(int i = 1; i <= h->GetNbinsX(); i++) ymax = TMath::Max(ymax, h->GetBinContent(i) + h->GetBinError(i));
        hs.push_back(h);
      }
      g.at(w, row)->cd();
      TH1F *fr = gPad->DrawFrame(0., 0., 5., row == 0 ? 0.85 : 1.6); g.styleFrame(fr, w, row);
      for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}) ax->SetLabelFont(43);
      fr->GetXaxis()->SetLabelSize(g.bottom(row) ? pxLabel : 0); fr->GetYaxis()->SetLabelSize(g.left(w) ? pxLabel : 0); fr->GetXaxis()->SetNdivisions(505);
      for(int k = 0; k < NSl; k++){ if(!hs[k]) continue; styleH(hs[k], hexSl[k], mkSl[k], 1.8); hs[k]->SetLineWidth(3); hs[k]->Draw("E1 X0 SAME"); if(!leg[k]) leg[k] = hs[k]; }
      gPad->RedrawAxis();
    }
    cv->cd();
    const double iw = (1. - lm - rm)/NW, ih = (1. - bm - tm)/2.;
    TLatex t; t.SetNDC(); t.SetTextFont(43);
    t.SetTextSize(pxPanel); t.SetTextAlign(21);
    for(int w = 0; w < NW; w++) t.DrawLatex(lm + (w + 0.5)*iw, 1. - tm + 0.012, Form("%.0f-%.0f GeV", wLo[w], wHi[w]));
    t.SetTextFont(63); t.SetTextSize(pxTitle); t.SetTextAngle(90);
    t.DrawLatex(0.014, 1. - tm - 0.5*ih, "b jets"); t.DrawLatex(0.014, bm + 0.5*ih, "light jets");
    t.SetTextFont(43); t.SetTextSize(pxInfo); t.DrawLatex(0.038, bm + (1. - bm - tm)/2., "Normalized to unit area (per GeV)");
    t.SetTextAngle(0); t.SetTextSize(pxTitle); t.SetTextAlign(21);
    t.DrawLatex(lm + (1. - lm - rm)/2., 0.012, "Muon #it{p}_{T}^{rel} (GeV)");
    TLegend *lg = new TLegend(lm, 0.83, 0.47, 0.90); lg->SetNColumns(3); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(pxLeg);
    for(int k = 0; k < NSl; k++) if(leg[k]) lg->AddEntry(leg[k], slLab[k], "pe");
    lg->Draw();
    t.SetTextSize(pxInfo); t.SetTextAlign(31);
    t.DrawLatex(1. - rm, 0.865, "PYTHIA 8, muon-tagged anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6, #it{p}_{T}^{#mu} > 15 GeV");
    { GridPads gh = g; gh.tm = 0.085; gh.cmsLabel(cv, "Simulation Internal", "pp (5.02 TeV)", 1.2); }
    savePdfTight(cv, outDir + "ptRelInDeepCSVSlices_" + tag + ".pdf");
  }
  // ---- figure 4: DeepCSV b-tag efficiency of muon-tagged b jets (flavor creation + g->bb) vs jet pT, at the
  //      loose / medium / tight working points on the scan's 0.02 grid (0.12 / 0.42 / 0.76, as the cut fits in
  //      fitPtRelDeepCSVCut_pp_PF.C). Denominator: every muon-tagged b jet, any ptRel, jets the tagger did not
  //      evaluate counted as failing. Weighted binomial error.
  {
    const int NWP = 3; const double wpCut[NWP] = {0.12, 0.42, 0.76}; const char *wpName[NWP] = {"loose", "medium", "tight"};
    const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[6]};
    const int mkWP[NWP] = {markFilledSquare, markFilledDiamond, 34};
    TH3D *hb = nullptr;
    for(const char *fl : {"bJets", "bGSJets"}){
      TH3D *h = nullptr; f->GetObject(Form("h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn_%s", fl), h);
      if(!h){ printf("ERROR: map for %s missing\n", fl); return; }
      if(!hb){ hb = (TH3D*) h->Clone("effB3D"); hb->SetDirectory(nullptr); } else hb->Add(h);
    }
    const int y1 = hb->GetYaxis()->FindBin(60. + 1e-6), y2 = hb->GetYaxis()->FindBin(300. - 1e-6);
    std::vector<double> edges; for(int iy = y1; iy <= y2 + 1; iy++) edges.push_back(hb->GetYaxis()->GetBinLowEdge(iy));
    TH1D *he[NWP];
    printf("\nDeepCSV b-tag efficiency, muon-tagged b jets (PYTHIA)\n  jet pT     loose   medium  tight\n");
    for(int p = 0; p < NWP; p++){ he[p] = new TH1D(Form("effB_%s", wpName[p]), "", (int) edges.size() - 1, edges.data()); he[p]->SetDirectory(nullptr); }
    for(int iy = y1; iy <= y2; iy++){
      printf("  %3.0f-%3.0f", hb->GetYaxis()->GetBinLowEdge(iy), hb->GetYaxis()->GetBinUpEdge(iy));
      for(int p = 0; p < NWP; p++){
        const int zc = hb->GetZaxis()->FindBin(wpCut[p] + 1e-6);
        double wP = 0., w2P = 0., wF = 0., w2F = 0.;
        for(int ix = 0; ix <= hb->GetNbinsX() + 1; ix++) for(int iz = 0; iz <= hb->GetNbinsZ() + 1; iz++){
          const double c = hb->GetBinContent(ix, iy, iz), e2 = pow(hb->GetBinError(ix, iy, iz), 2);
          if(iz >= zc && iz <= hb->GetNbinsZ()){ wP += c; w2P += e2; } else { wF += c; w2F += e2; }
        }
        const double W = wP + wF, eff = W > 0. ? wP/W : 0.;
        const double err = W > 0. ? sqrt(pow(1. - eff, 2)*w2P + eff*eff*w2F)/W : 0.;
        he[p]->SetBinContent(iy - y1 + 1, eff); he[p]->SetBinError(iy - y1 + 1, err);
        printf("   %.3f", eff);
      }
      printf("\n");
    }
    TCanvas *cv = new TCanvas("cvEff", "", 1000, 900);
    GridPads g = makeGridPads(cv, 1, 1, 0.14, 0.04, 0.12, 0.07);
    g.at(0, 0)->cd();
    TH1F *fr = gPad->DrawFrame(60., 0., 300., 1.15); g.styleFrame(fr, 0, 0, 0.045);
    TLegend *lg = makeLegend(0.20, 0.14, 0.70, 0.32, 0.040);
    for(int p = 0; p < NWP; p++){
      styleH(he[p], hexWP[p], mkWP[p], 2.4); he[p]->SetLineWidth(3); he[p]->Draw("E1 X0 SAME");
      lg->AddEntry(he[p], Form("DeepCSV > %.2f (%s)", wpCut[p], wpName[p]), "pe");
    }
    lg->Draw();
    g.text(0, 0, 0.07, "PYTHIA 8, muon-tagged b jets, |#it{#eta}^{jet}| < 1.6, #it{p}_{T}^{#mu} > 15 GeV", 0.032);
    g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "b-tag efficiency", 0.045, 0.03, 0.02);
    g.cmsLabel(cv, "Simulation Internal", "pp (5.02 TeV)");
    savePdfTight(cv, outDir + "deepCSVEff_bJets_" + tag + ".pdf");
  }
}
