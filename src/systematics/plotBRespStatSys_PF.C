// Response-statistics systematic of the muon-tagged b jets, the b-jet copy of plotRespStatSys_PF.C
// (2026-12-07, user: "Make it the same as for the inclusive jets").
//
// The systematic (bJetsPerZSys_PF_PbPb.C; pp from unfoldBJetSpectrum_caloJets_pp.C): toy responses, each bin redrawn
// from a Poisson of its effective entries, each toy unfolding the same measured spectrum with the nominal N; the RMS
// of toy / nominal per bin is the uncertainty, uncorrelated between systems.
//
// Figures (figures/systematics/responseStat/):
//   bRespStatSys_toys_PF.pdf  toy / nominal distributions, 0-10%, three pT bins, with the RMS; shaded: 1 +- the
//                             assigned (smoothed) value
//   bRespStatSys_RZ_PF.pdf    on R_Z(b) per class: R_Z(b), PbPb and pp alone; shaded: assigned (smoothed)
//
// Inputs: the b-jet systematics file (h_toys_responseStat_<sys>, saved since 2026-12-07), its deck version
//         (h_sysRel_responseStat_*) and the _smoothSys version (assigned values)
// Usage, from src/systematics/:  root -l -b -q plotBRespStatSys_PF.C
#include "TBox.h"
#include "TF1.h"
#include "TH2D.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBRespStatSys_PF(TString tag = "_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt"){
  initPlotStyle();
  const TString D = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + tag, drop = "_noRecoFloor_normSep_noStitch";
  TFile *fr0 = TFile::Open(D + ".root"), *fs = TFile::Open(D + drop + ".root"), *fsm = TFile::Open(D + drop + "_smoothSys.root");
  if(!fr0 || !fs || !fsm || fr0->IsZombie() || fs->IsZombie() || fsm->IsZombie()){ printf("ERROR: input missing\n"); return; }
  const char *figDir = "../../figures/systematics/responseStat"; gSystem->mkdir(figDir, true);
  const char *cls[4] = {"C4", "C3", "C2", "C1"}, *lab[4] = {"50-80%", "30-50%", "10-30%", "0-10%"};
  const double xLo = 80., xHi = 300.;
  const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
  const int cToy = TColor::GetColor(okabeHex[5]), cG = TColor::GetColor(okabeHex[6]);
  TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);

  // ---- 1. toy distributions, 0-10%, three bins ----------------------------------------
  {
    TH2D *t = (TH2D*) fr0->Get("h_toys_responseStat_C1");
    TH1 *as = (TH1*) fsm->Get("h_sysRel_responseStat_b_C1");
    if(!t || !as){ printf("ERROR: toys missing (rerun bJetsPerZSys_PF_PbPb.C)\n"); return; }
    TCanvas *c = new TCanvas("cBRStoy", "", 1500, 600);
    GridPads g = makeGridPads(c, 3, 1, 0.075, 0.015, 0.16, 0.10);
    const double pts[3] = {85., 127., 250.};
    double yMax = 0.; TH1D *pr[3]; double rms[3];
    for(int k = 0; k < 3; k++){
      const int b = t->GetXaxis()->FindBin(pts[k]);
      pr[k] = t->ProjectionY(Form("toy%d", k), b, b); pr[k]->SetDirectory(nullptr);
      rms[k] = pr[k]->GetRMS();
      pr[k]->Rebin(20); yMax = TMath::Max(yMax, pr[k]->GetMaximum());
    }
    for(int k = 0; k < 3; k++){
      g.at(k, 0)->cd();
      const int b = t->GetXaxis()->FindBin(pts[k]);
      TH1F *fr = gPad->DrawFrame(0.75, 0., 1.25, 1.75*yMax); g.styleFrame(fr, k, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(k > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      const double aV = as->GetBinContent(as->FindBin(pts[k]));
      TBox *bx = new TBox(1. - aV, 0., 1. + aV, 1.75*yMax*0.62); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
      pr[k]->GetXaxis()->SetRangeUser(0.75, 1.25);
      pr[k]->SetStats(0); pr[k]->SetLineColor(cToy); pr[k]->SetLineWidth(3); pr[k]->SetMarkerSize(0); pr[k]->Draw("hist same");
      TF1 *gs = new TF1(Form("gs%d", k), "gaus", 0.75, 1.25);
      gs->SetParameters(pr[k]->GetEntries()*pr[k]->GetBinWidth(1)/(sqrt(2.*TMath::Pi())*rms[k]), pr[k]->GetMean(), rms[k]);
      gs->SetNpx(500); gs->SetLineColor(cG); gs->SetLineWidth(3); gs->SetLineStyle(7); gs->Draw("same");
      g.text(k, 0, 0.09, Form("PbPb 0-10%%, %.0f-%.0f GeV", t->GetXaxis()->GetBinLowEdge(b), t->GetXaxis()->GetBinUpEdge(b)), 0.058);
      g.text(k, 0, 0.18, Form("assigned %.1f%%", 100.*aV), 0.050);   // the RMS is not printed (2026-12-08, user)
      printf("  toys C1 %.0f GeV: %.0f entries, RMS %.2f%%, assigned %.2f%%\n", pts[k], pr[k]->GetEntries(), 100.*rms[k], 100.*aV);
      if(k == 2){
        TLegend *lg = makeLegend(0.04, 0.46, 0.34, 0.68, 0.050);
        TF1 *lgs = (TF1*) gs->Clone("lgGaus"); lg->AddEntry(pr[k], "toys", "l"); lg->AddEntry(lgs, "Gaussian", "l"); lg->AddEntry(legBand, "assigned", "f"); lg->Draw();
      }
      gPad->RedrawAxis();
    }
    g.titles(c, "Toy / nominal", "Toys", 0.050, 0.022, 0.030, 0.050);
    g.cmsLabel(c, "Internal", "200 toy #it{b}-jet responses", 1.2);
    savePdfTight(c, Form("%s/bRespStatSys_toys_PF.pdf", figDir));
  }

  // ---- 2. on R_Z(b) --------------------------------------------------------------------
  {
    TCanvas *c = new TCanvas("cBRSrz", "", 1800, 800);
    GridPads g = makeGridPads(c, 4, 1, 0.065, 0.012, 0.14, 0.09);
    const int cAA = TColor::GetColor(okabeHex[6]), cPP = TColor::GetColor(okabeHex[5]);
    TH1 *lH[3] = {nullptr};
    TH1 *hpp = (TH1*) fs->Get("h_sysRel_responseStat_b_pp");
    for(int p = 0; p < 4; p++){
      g.at(p, 0)->cd();
      TH1F *fr = gPad->DrawFrame(xLo, 0., xHi, 14.); g.styleFrame(fr, p, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      TH1 *haa = (TH1*) fs->Get(Form("h_sysRel_responseStat_b_%s", cls[p])), *hrz = (TH1*) fs->Get(Form("h_sysRel_responseStat_b_PbPbOverPP_%s", cls[p]));
      TH1 *sm = (TH1*) fsm->Get(Form("h_sysRel_responseStat_b_PbPbOverPP_%s", cls[p]));
      if(!hpp || !haa || !hrz || !sm){ printf("ERROR: response-statistics histograms missing for %s\n", cls[p]); return; }
      auto inRep = [&](TH1 *h, int b){ const double lo = h->GetXaxis()->GetBinLowEdge(b); return lo >= xLo - 1e-6 && lo < xHi - 1e-6; };
      printf("  R_Z(b) %-7s", lab[p]);
      for(int b = 1; b <= sm->GetNbinsX(); b++){
        if(!inRep(sm, b)) continue;
        const double v = 100.*sm->GetBinContent(b);
        TBox *bx = new TBox(sm->GetXaxis()->GetBinLowEdge(b), 0., sm->GetXaxis()->GetBinUpEdge(b), v); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
        printf("  %4.1f/%4.1f", 100.*hrz->GetBinContent(b), v);
        if(fabs(hrz->GetBinContent(b) - hypot(haa->GetBinContent(b), hpp->GetBinContent(b))) > 1e-4) printf("(NOTE: not the quadrature sum)");
      }
      printf("\n");
      TH1D *r = (TH1D*) hrz->Clone(Form("rz%d", p)), *a = (TH1D*) haa->Clone(Form("aa%d", p)), *q = (TH1D*) hpp->Clone(Form("qq%d", p));
      for(TH1D *h : {r, a, q}){ h->SetDirectory(nullptr); h->Scale(100.); h->SetStats(0); h->SetMarkerSize(0); h->SetFillStyle(0); h->GetXaxis()->SetRangeUser(xLo + 1e-3, xHi - 1e-3); }
      a->SetLineColor(cAA); a->SetLineWidth(4); q->SetLineColor(cPP); q->SetLineWidth(4); q->SetLineStyle(7); r->SetLineColor(kBlack); r->SetLineWidth(5); r->SetLineStyle(1);
      for(TH1D *h : {a, q, r}) h->Draw("hist same");
      if(p == 0){ lH[0] = r; lH[1] = a; lH[2] = q; }
      g.text(p, 0, 0.08, Form("%s / pp", lab[p]), 0.060);
      gPad->RedrawAxis();
    }
    auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c->GetWw(), pd->GetAbsHNDC()*c->GetWh()); };
    g.at(0, 0)->cd();
    TLegend *l0 = makeLegend(g.frameLeft(0) + 0.04, 0.64, 0.98, 0.79, padSize(g.at(0, 0), 26.));
    l0->AddEntry(lH[0], "R_{Z}(b) (quadrature sum)", "l"); l0->AddEntry(legBand, "assigned uncertainty", "f"); l0->Draw();
    g.at(1, 0)->cd();
    TLegend *l1 = makeLegend(0.06, 0.64, 0.98, 0.79, padSize(g.at(1, 0), 26.));
    l1->AddEntry(lH[1], "PbPb alone", "l"); l1->AddEntry(lH[2], "pp alone", "l"); l1->Draw();
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Response statistics (%)", 0.048, 0.020, 0.030, 0.048);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
    savePdfTight(c, Form("%s/bRespStatSys_RZ_PF.pdf", figDir));
  }
}
