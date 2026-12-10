// Extraction of the response-statistics systematic of the inclusive jets per Z, PF
// MBcaloMatched deck chain (2026-10-21, systematics walkthrough, item B4).
//
// The systematic (inclusiveJetsPerZSys_PF.C): 500 toy responses, each bin redrawn from a Poisson
// of its effective entries (content/error)^2 and rescaled; each toy unfolds the same measured
// spectrum with the nominal N (truth projection and efficiency rebuilt from the toy). The RMS of
// toy / nominal per reported bin is the uncertainty; uncorrelated between systems.
//
// Figures (figures/systematics/responseStat/, CMS Internal):
//   respStatSys_input_PF.pdf  effective number of simulated jets per generator-level column
//   respStatSys_toys_PF.pdf   toy / nominal distributions, 0-10%, three pT bins, with the RMS; shaded: 1 +- the
//                             assigned (smoothed) value
//   respStatSys_RZ_PF.pdf     on R_Z per class: R_Z, PbPb and pp alone; shaded: assigned (smoothed) from 80 GeV
//                             (style of the JEU / JER / iterations figures, 2026-12-07; the input figure is not in the note)
//
// Inputs: rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root
//           (saveVariations: h_resp_nominal_<sys>, h_toys_responseStat_<sys>)
//         the deck-chain inclusive systematics file (assigned values)
// Usage: root -l -b -q plotRespStatSys_PF.C      (from src/systematics/)
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

namespace rss {
const char *fVar = "../../rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root";
const char *fSys = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
const char *fSmooth = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys.root";
const char *figDir = "../../figures/systematics/responseStat";
const int N = 5;
const char *sysT[N] = {"pp", "C4", "C3", "C2", "C1"};
const char *lab[N]  = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const char *colH[N] = {"#000000", "#56B4E9", "#009E73", "#E69F00", "#D55E00"};
const int   lsty[N] = {1, 1, 7, 1, 7};
const double ptLo = 60., ptHi = 500.;
void cmsHead(TCanvas *c, double lm, double rm, double tm, const char *status, const char *right){
  c->cd(); TLatex t; t.SetNDC(); t.SetTextAlign(11);
  const double y = 1. - tm + 0.018;
  t.SetTextFont(61); t.SetTextSize(0.055); t.DrawLatex(lm, y, "CMS");
  t.SetTextFont(52); t.SetTextSize(0.042); t.DrawLatex(lm + 0.135*(double(c->GetWh())/c->GetWw()), y, status);
  t.SetTextFont(42); t.SetTextAlign(31); t.DrawLatex(1. - rm, y, right);
}
} // namespace rss

void plotRespStatSys_PF(){
  using namespace rss;
  TFile *fv = TFile::Open(fVar), *fs = TFile::Open(fSys);
  if(!fv || fv->IsZombie() || !fs || fs->IsZombie()){ printf("ERROR: input missing (run inclusiveJetsPerZSys_PF.C with saveVariations)\n"); return; }
  initPlotStyle();
  gSystem->mkdir(figDir, true);

  // ---- 1. effective number of simulated jets per generator-level column --------------
  {
    TCanvas *c = new TCanvas("cRSin", "", 900, 750);
    c->SetMargin(0.13, 0.03, 0.13, 0.075); c->SetTicks(1, 1); c->SetLogy();
    TH1F *fr = c->DrawFrame(50., 1e3, ptHi, 2e6);
    fr->GetXaxis()->SetTitle("Generator-level jet #it{p}_{T} (GeV)"); fr->GetYaxis()->SetTitle("Effective simulated jets per 5 GeV column");
    fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    TLegend *lg = makeLegend(0.17, 0.17, 0.50, 0.42, 0.034);
    printf("\n  effective jets per 5 GeV gen column (matched, any reco pT) at 80 / 150 / 300 GeV\n");
    for(int i = 0; i < N; i++){
      TH2D *r = (TH2D*) fv->Get(Form("h_resp_nominal_%s", sysT[i]));
      if(!r){ printf("ERROR: response missing for %s\n", sysT[i]); return; }
      TGraph *g = new TGraph();
      for(int iy = 1; iy <= r->GetNbinsY(); iy++){
        const double gc = r->GetYaxis()->GetBinCenter(iy); if(gc < 50. || gc > ptHi) continue;
        double s = 0., s2 = 0.;
        for(int ix = 1; ix <= r->GetNbinsX(); ix++){ s += r->GetBinContent(ix, iy); s2 += pow(r->GetBinError(ix, iy), 2); }
        if(s > 0. && s2 > 0.) g->SetPoint(g->GetN(), gc, s*s/s2);
      }
      const int col = TColor::GetColor(colH[i]);
      g->SetLineColor(col); g->SetLineWidth(3); g->SetLineStyle(lsty[i]); g->Draw("l same");
      lg->AddEntry(g, lab[i], "l");
      printf("    %-12s %8.0f %8.0f %8.0f\n", lab[i], g->Eval(82.5), g->Eval(152.5), g->Eval(302.5));
    }
    lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034);
    t.DrawLatex(0.55, 0.20, "(#Sigma#it{w})^{2} / #Sigma#it{w}^{2} over the reco axis");
    cmsHead(c, 0.13, 0.03, 0.075, "Simulation Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, Form("%s/respStatSys_input_PF.pdf", figDir));
  }

  TFile *fsm = TFile::Open(fSmooth);
  if(!fsm || fsm->IsZombie()){ printf("ERROR: smoothed-systematics file missing\n"); return; }
  const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
  const int cToy = TColor::GetColor(okabeHex[5]), cG = TColor::GetColor(okabeHex[6]);
  TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);

  // ---- 2. toy distributions, 0-10%, three bins ----------------------------------------
  {
    TH2D *t = (TH2D*) fv->Get("h_toys_responseStat_C1");
    TH1 *as = (TH1*) fsm->Get("h_sysRel_responseStat_C1_incl");
    if(!t || !as){ printf("ERROR: toys missing\n"); return; }
    TCanvas *c = new TCanvas("cRStoy", "", 1500, 600);
    GridPads g = makeGridPads(c, 3, 1, 0.075, 0.015, 0.16, 0.10);
    const double pts[3] = {85., 165., 315.};
    double yMax = 0.;
    TH1D *pr[3];
    for(int k = 0; k < 3; k++){
      const int b = t->GetXaxis()->FindBin(pts[k]);
      pr[k] = t->ProjectionY(Form("toy%d", k), b, b); pr[k]->SetDirectory(nullptr); pr[k]->Rebin(4);
      yMax = TMath::Max(yMax, pr[k]->GetMaximum());
    }
    for(int k = 0; k < 3; k++){
      g.at(k, 0)->cd();
      const int b = t->GetXaxis()->FindBin(pts[k]);
      TH1F *fr = gPad->DrawFrame(0.95, 0., 1.05, 1.75*yMax); g.styleFrame(fr, k, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(k > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      const double aV = as->GetBinContent(as->FindBin(pts[k]));
      TBox *bx = new TBox(1. - aV, 0., 1. + aV, 1.75*yMax*0.62); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
      pr[k]->SetStats(0); pr[k]->SetLineColor(cToy); pr[k]->SetLineWidth(3); pr[k]->SetMarkerSize(0);
      pr[k]->Draw("hist same");
      TF1 *gs = new TF1(Form("gs%d", k), "gaus", 0.95, 1.05);
      gs->SetParameters(pr[k]->GetEntries()*pr[k]->GetBinWidth(1)/(sqrt(2.*TMath::Pi())*pr[k]->GetRMS()), pr[k]->GetMean(), pr[k]->GetRMS());
      gs->SetLineColor(cG); gs->SetLineWidth(3); gs->SetLineStyle(7); gs->Draw("same");
      g.text(k, 0, 0.09, Form("PbPb 0-10%%, %.0f-%.0f GeV", t->GetXaxis()->GetBinLowEdge(b), t->GetXaxis()->GetBinUpEdge(b)), 0.058);
      g.text(k, 0, 0.18, Form("assigned %.2f%%", 100.*aV), 0.050);   // the RMS is not printed (2026-12-08, user)
      if(k == 2){
        TLegend *lg = makeLegend(0.05, 0.28, 0.40, 0.52, 0.050);
        TF1 *lgs = (TF1*) gs->Clone("lgGaus"); lg->AddEntry(pr[k], "toys", "l"); lg->AddEntry(lgs, "Gaussian", "l"); lg->AddEntry(legBand, "assigned", "f"); lg->Draw();
      }
      gPad->RedrawAxis();
    }
    g.titles(c, "Toy / nominal", "Toys", 0.050, 0.022, 0.030, 0.050);
    g.cmsLabel(c, "Internal", "500 toy responses", 1.2);
    savePdfTight(c, Form("%s/respStatSys_toys_PF.pdf", figDir));
  }

  // ---- 3. on R_Z, as the JEU / JER / iterations figures -------------------------------
  {
    TCanvas *c = new TCanvas("cRSrz", "", 1800, 800);
    GridPads g = makeGridPads(c, 4, 1, 0.065, 0.012, 0.14, 0.09);
    const int cAA = TColor::GetColor(okabeHex[6]), cPP = TColor::GetColor(okabeHex[5]);
    TH1 *lH[3] = {nullptr};
    TH1 *hpp = (TH1*) fs->Get("h_sysRel_responseStat_pp_incl");
    for(int p = 0; p < 4; p++){
      const int i = p + 1;
      g.at(p, 0)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, 3.); g.styleFrame(fr, p, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(p > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      TH1 *haa = (TH1*) fs->Get(Form("h_sysRel_responseStat_%s_incl", sysT[i])), *hrz = (TH1*) fs->Get(Form("h_sysRel_responseStat_PbPbOverPP_%s_incl", sysT[i]));
      TH1 *sm = (TH1*) fsm->Get(Form("h_sysRel_responseStat_PbPbOverPP_%s_incl", sysT[i]));
      if(!hpp || !haa || !hrz || !sm){ printf("ERROR: response-statistics histograms missing for %s\n", sysT[i]); return; }
      for(int b = 1; b <= sm->GetNbinsX(); b++){
        const double lo = sm->GetXaxis()->GetBinLowEdge(b), hi = sm->GetXaxis()->GetBinUpEdge(b), v = 100.*sm->GetBinContent(b);
        if(lo < 80. - 1e-6 || hi > ptHi + 1e-6) continue;
        TBox *bx = new TBox(lo, 0., hi, v); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
        if(fabs(hrz->GetBinContent(b) - hypot(haa->GetBinContent(b), hpp->GetBinContent(b))) > 1e-4) printf("NOTE: %s %.0f GeV, stored R_Z differs from the quadrature sum\n", sysT[i], lo);
      }
      TH1D *r = (TH1D*) hrz->Clone(Form("rz%d", p)), *a = (TH1D*) haa->Clone(Form("aa%d", p)), *q = (TH1D*) hpp->Clone(Form("qq%d", p));
      for(TH1D *h : {r, a, q}){ h->SetDirectory(nullptr); h->Scale(100.); h->SetStats(0); h->SetMarkerSize(0); h->SetFillStyle(0); }
      a->SetLineColor(cAA); a->SetLineWidth(4); q->SetLineColor(cPP); q->SetLineWidth(4); q->SetLineStyle(7); r->SetLineColor(kBlack); r->SetLineWidth(5); r->SetLineStyle(1);
      for(TH1D *h : {a, q, r}) h->Draw("hist same");
      if(p == 0){ lH[0] = r; lH[1] = a; lH[2] = q; }
      g.text(p, 0, 0.08, Form("%s / pp", lab[i] + 5), 0.060);
      gPad->RedrawAxis();
    }
    auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c->GetWw(), pd->GetAbsHNDC()*c->GetWh()); };
    g.at(0, 0)->cd();
    TLegend *l0 = makeLegend(g.frameLeft(0) + 0.04, 0.64, 0.98, 0.79, padSize(g.at(0, 0), 26.));
    l0->AddEntry(lH[0], "R_{Z} (quadrature sum)", "l"); l0->AddEntry(legBand, "assigned uncertainty", "f"); l0->Draw();
    g.at(1, 0)->cd();
    TLegend *l1 = makeLegend(0.06, 0.64, 0.98, 0.79, padSize(g.at(1, 0), 26.));
    l1->AddEntry(lH[1], "PbPb alone", "l"); l1->AddEntry(lH[2], "pp alone", "l"); l1->Draw();
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Response statistics (%)", 0.048, 0.020, 0.030, 0.048);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
    savePdfTight(c, Form("%s/respStatSys_RZ_PF.pdf", figDir));
  }
}
