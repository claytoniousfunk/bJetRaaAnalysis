// Extraction of the combinatorial ("fake") jet systematic of the inclusive jets per Z, PF
// MBcaloMatched deck chain (2026-10-21, systematics walkthrough, item B5).
//
// The systematic (inclusiveJetsPerZSys_PF.C, since 2026-10-21): the PbPb MinBias leg of the stitched
// spectrum (below the MinBias -> Jet80 stitch point) has the mixed-event random-cone estimate
// subtracted with its 3% real-jet leakage removed and the remaining fraction FITTED with
// exp(a + b pT) (headers/functions/fakeJetLeakFit.h, fakeJets_leakSubFit.root). Variations: the
// fit's 1 sigma band, the geometry-corrected estimate (fitted the same way) and the leakage
// fraction at 0.020 / 0.040; the envelope is the uncertainty. pp has no subtraction,
// so R_Z carries the PbPb value.
//
// Figures (figures/systematics/fakeJets/, CMS Internal):
//   fakeSys_distributions_PF.pdf  per class, log y: the MinBias spectrum, the three fake estimates,
//                            3% x MinBias (the leakage), per event per GeV; 1x4 peripheral to central
//   fakeSys_fraction_PF.pdf  fake / MinBias per class: nominal, geometry-corrected, and the
//                            nominal with its 3% real-jet leakage removed (fakeJets_leakSub.root),
//                            with the stitch point; 1x4 peripheral to central
//   fakeSys_result_PF.pdf    the assigned fakeJets uncertainty per class
//
// Inputs: the calo-matched PbPb MinBias scan of calculateJetsPerZ.cc / plotFakeJetFraction_PF.C,
//         rootFiles/fakeJets/fakeJets{,_RCgeoCorr,_leakSub}.root, the deck-chain inclusive systematics file
// Usage: root -l -b -q plotFakeSys_PF.C      (from src/systematics/)
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

namespace fks {
const char *repo   = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *mbPath = "rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
// since 2026-11-05 the forest-CS estimate is the nominal; the random cone is kept as the reference
// in slot [1] (its geometry-corrected twin is no longer a variation). Slot [2], the unfitted
// leak-subtracted random-cone estimate, is deprecated with it: only fakeSys_result_PF.pdf is current.
const char *fkPath[3] = {"rootFiles/fakeJets/fakeJets_forestCS.root", "rootFiles/fakeJets/fakeJets.root", "rootFiles/fakeJets/fakeJets_leakSub.root"};
const char *fkLab[3]  = {"full estimate (forest CS)", "random cone (deprecated)", "3% leakage removed (random cone)"};
const char *fkFitPath = "rootFiles/fakeJets/fakeJets_leakSubFit.root";   // the nominal: leak removed, fitted
const char *fSys = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
const char *figDir = "../../figures/systematics/fakeJets";
// classes peripheral to central: coarse index (0 = 0-10%) and stitch point (inclusiveJetsPerZSys_PF.C cntJ80Lo[C1..C4],
// the prescale stitch, nominal since 2026-11-17; the spectrum-matched stitch: tsJ80Lo, 120 115 145 140)
const int    cls[4]    = {3, 2, 1, 0};
const double stitch[4] = {120., 130., 145., 170.};   // 50-80, 30-50, 10-30, 0-10
const char  *clsL[4]   = {"PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const double edges[] = {60, 65, 70, 75, 80, 85, 90, 95, 100, 110, 120, 135, 150, 175, 200};
const int nE = sizeof(edges)/sizeof(edges[0]) - 1;
} // namespace fks

void plotFakeSys_PF(){
  using namespace fks;
  TFile *fm = TFile::Open(Form("%s/%s", repo, mbPath)), *fs = TFile::Open(fSys);
  TFile *ff[3]; for(int k = 0; k < 3; k++) ff[k] = TFile::Open(Form("%s/%s", repo, fkPath[k]));
  TFile *fFit = TFile::Open(Form("%s/%s", repo, fkFitPath));
  if(!fm || !fs || !ff[0] || !ff[1] || !ff[2] || !fFit){ printf("ERROR: an input did not open\n"); return; }
  const int cFit = TColor::GetColor(okabeHex[5]);
  initPlotStyle();
  gSystem->mkdir(figDir, true);
  const int col[3] = {TColor::GetColor(hexData), TColor::GetColor(okabeHex[1]), TColor::GetColor(okabeHex[5])};
  const int mk[3]  = {markFilledCircle, markOpenSquare, markOpenDiamond};

  // ---- 0. the distributions: MinBias spectrum, the fake estimates, 3% x MinBias --------
  {
    TCanvas *c = new TCanvas("cFkDist", "", 1800, 800);
    GridPads g = makeGridPads(c, 4, 1, 0.075, 0.012, 0.15, 0.10);
    TObject *legO[5] = {nullptr}; TGraph *legFit = nullptr;
    for(int p = 0; p < 4; p++){
      g.at(p, 0)->cd(); gPad->SetLogy();
      TH1F *fr = gPad->DrawFrame(40., 2e-9, 250., 300.); g.styleFrame(fr, p, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(p > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      TBox *bx = new TBox(stitch[p], 2e-9, 250., 300.); bx->SetFillColorAlpha(kGray, 0.30); bx->SetLineWidth(0); bx->Draw();
      TH1D *mb = coarseSum1(fm, "h_inclRecoJetPt", cls[p], "dMB"), *vz = coarseSum1(fm, "h_vz", cls[p], "dVz");
      if(!mb || !vz){ printf("ERROR: MinBias input missing\n"); return; }
      mb = (TH1D*) mb->Clone(Form("dmb%d", p)); mb->SetDirectory(nullptr); mb->Scale(1./vz->Integral(), "width");   // per event per GeV
      styleH(mb, hexData, markFilledCircle, 0.8); mb->SetLineWidth(2);
      TH1D *lk = (TH1D*) mb->Clone(Form("dlk%d", p)); lk->Scale(0.030);
      lk->SetLineColor(TColor::GetColor(okabeHex[3])); lk->SetLineStyle(2); lk->SetLineWidth(3); lk->SetMarkerSize(0);
      lk->GetXaxis()->SetRangeUser(40., 250.);
      lk->Draw("hist same");
      mb->GetXaxis()->SetRangeUser(40., 250.);
      mb->Draw("pe same");
      if(p == 0){ legO[0] = mb; legO[4] = lk; }
      for(int k = 0; k < 3; k++){
        TH1D *fk = nullptr; ff[k]->GetObject(Form("h_fakeJets_C%d", cls[p] + 1), fk);
        if(!fk){ printf("ERROR: fake estimate %d missing\n", k); return; }
        fk = (TH1D*) fk->Clone(Form("dfk%d_%d", k, p)); fk->SetDirectory(nullptr); fk->Scale(1., "width");
        TGraphErrors *gr = new TGraphErrors();
        for(int i = 1; i <= fk->GetNbinsX(); i++){
          const double x = fk->GetBinCenter(i); if(x < 40. || x > 250. || fk->GetBinContent(i) <= 0.) continue;
          const int n = gr->GetN(); gr->SetPoint(n, x, fk->GetBinContent(i)); gr->SetPointError(n, 0., fk->GetBinError(i));
        }
        gr->SetMarkerStyle(mk[k]); gr->SetMarkerSize(k == 2 ? 1.6 : 1.2); gr->SetMarkerColor(col[k]); gr->SetLineColor(col[k]); gr->SetLineWidth(2);
        if(k == 0){ gr->SetMarkerStyle(markFilledSquare); gr->SetMarkerColor(TColor::GetColor(okabeHex[6])); gr->SetLineColor(TColor::GetColor(okabeHex[6])); }
        gr->Draw("pz same");
        if(p == 0) legO[k+1] = gr;
      }
      { TH1D *ft = nullptr; fFit->GetObject(Form("h_fakeJets_C%d", cls[p] + 1), ft);
        if(ft){ TGraph *gl = new TGraph();
          for(int i = 1; i <= ft->GetNbinsX(); i++){ const double x = ft->GetBinCenter(i), w = ft->GetBinWidth(i); if(x < 40. || x > 250. || ft->GetBinContent(i) <= 2e-9*w) continue; gl->SetPoint(gl->GetN(), x, ft->GetBinContent(i)/w); }
          gl->SetLineColor(cFit); gl->SetLineWidth(4); if(gl->GetN() > 1) gl->Draw("l same"); if(p == 0) legFit = gl; } }
      g.text(p, 0, 0.08, clsL[p], 0.060);
      g.text(p, 0, 0.17, Form("triggered above %.0f GeV", stitch[p]), 0.046);
      gPad->RedrawAxis();
    }
    auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c->GetWw(), pd->GetAbsHNDC()*c->GetWh()); };
    g.at(0, 0)->cd();
    TLegend *l0 = makeLegend(g.frameLeft(0) + 0.04, 0.60, 0.98, 0.72, padSize(g.at(0, 0), 28.));
    l0->AddEntry(legO[0], "MinBias jets", "pe");
    l0->AddEntry(legO[4], "3% #times MinBias", "l");
    l0->Draw();
    g.at(1, 0)->cd();
    TLegend *l1 = makeLegend(0.05, 0.50, 0.98, 0.74, padSize(g.at(1, 0), 28.));
    l1->AddEntry(legO[1], "fakes, full estimate", "pe");
    l1->AddEntry(legO[2], "fakes, geo.-corrected", "pe");
    l1->AddEntry(legO[3], "fakes, leak removed", "pe");
    l1->AddEntry(legFit, "nominal: fit", "l");
    l1->Draw();
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Jets per MinBias event per GeV", 0.050, 0.020, 0.035, 0.050);
    g.cmsLabel(c, "Internal", "PbPb MinBias, #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
    savePdfTight(c, Form("%s/fakeSys_distributions_PF.pdf", figDir));
  }

  // ---- 1. fake / MinBias per class ----------------------------------------------------
  {
    TCanvas *c = new TCanvas("cFkFr", "", 1800, 650);
    GridPads g = makeGridPads(c, 4, 1, 0.065, 0.012, 0.16, 0.10);
    TGraphErrors *legG[3] = {nullptr}; TGraph *legFitF = nullptr;
    printf("\n  fake / MinBias (%%) at 80-85 / 100-110 / 120-135 GeV: nominal | geoCorr | leakSub\n");
    for(int p = 0; p < 4; p++){
      g.at(p, 0)->cd();
      TH1F *fr = gPad->DrawFrame(60., 0., 200., 0.45); g.styleFrame(fr, p, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(p > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      TBox *bx = new TBox(stitch[p], 0., 200., 0.45); bx->SetFillColorAlpha(kGray, 0.30); bx->SetLineWidth(0); bx->Draw();
      TH1D *mb = coarseSum1(fm, "h_inclRecoJetPt", cls[p], "fkMB"), *vz = coarseSum1(fm, "h_vz", cls[p], "fkVz");
      if(!mb || !vz){ printf("ERROR: MinBias input missing\n"); return; }
      mb = (TH1D*) mb->Clone(Form("mb%d", p)); mb->SetDirectory(nullptr); mb->Scale(1./vz->Integral());
      TH1D *mbR = (TH1D*) mb->Rebin(nE, Form("mbR%d", p), edges); mbR->SetDirectory(nullptr);
      printf("    %-12s", clsL[p]);
      for(int k = 0; k < 3; k++){
        TH1D *fk = nullptr; ff[k]->GetObject(Form("h_fakeJets_C%d", cls[p] + 1), fk);
        if(!fk){ printf("ERROR: fake estimate %d missing\n", k); return; }
        TH1D *fkR = (TH1D*) fk->Rebin(nE, Form("fkR%d_%d", k, p), edges); fkR->SetDirectory(nullptr);
        TGraphErrors *gr = new TGraphErrors();
        for(int i = 1; i <= nE; i++){
          const double m = mbR->GetBinContent(i); if(m <= 0.) continue;
          const double r = fkR->GetBinContent(i)/m, e = r*hypot(fkR->GetBinContent(i) > 0. ? fkR->GetBinError(i)/fkR->GetBinContent(i) : 0., mbR->GetBinError(i)/m);
          const int n = gr->GetN(); gr->SetPoint(n, mbR->GetBinCenter(i), r); gr->SetPointError(n, 0., e);
        }
        gr->SetMarkerStyle(mk[k]); gr->SetMarkerSize(k == 2 ? 1.8 : 1.4); gr->SetMarkerColor(col[k]); gr->SetLineColor(col[k]); gr->SetLineWidth(2);
        gr->Draw("pz same");
        if(p == 0) legG[k] = gr;
        printf("  |");
        for(double x : {82., 105., 127.}){ const int b = fkR->FindBin(x); printf(" %5.1f", 100.*fkR->GetBinContent(b)/mbR->GetBinContent(b)); }
      }
      printf("\n");
      { TH1D *ft = nullptr; fFit->GetObject(Form("h_fakeJets_C%d", cls[p] + 1), ft);
        if(ft){ TGraph *gl = new TGraph();
          for(int i = 1; i <= ft->GetNbinsX(); i++){ const double x = ft->GetBinCenter(i), m = mb->GetBinContent(i); if(x < 60. || x > 200. || m <= 0.) continue; gl->SetPoint(gl->GetN(), x, ft->GetBinContent(i)/m); }
          gl->SetLineColor(cFit); gl->SetLineWidth(4); gl->Draw("l same"); if(p == 0) legFitF = gl; } }
      g.text(p, 0, 0.08, clsL[p], 0.060);
      g.text(p, 0, 0.17, Form("triggered above %.0f GeV", stitch[p]), 0.046);
      gPad->RedrawAxis();
    }
    auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c->GetWw(), pd->GetAbsHNDC()*c->GetWh()); };
    g.at(0, 0)->cd();
    TLegend *lg = makeLegend(g.frameLeft(0) + 0.04, 0.46, 0.98, 0.72, padSize(g.at(0, 0), 24.));
    for(int k = 0; k < 3; k++) lg->AddEntry(legG[k], fkLab[k], "pe");
    lg->AddEntry(legFitF, "nominal: fit", "l");
    lg->Draw();
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Combinatorial / MinBias jets", 0.050, 0.020, 0.035, 0.050);
    g.cmsLabel(c, "Internal", "PbPb MinBias, #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
    savePdfTight(c, Form("%s/fakeSys_fraction_PF.pdf", figDir));
  }

  // ---- 2. the assigned fakeJets uncertainty ---------------------------------------------
  {
    TCanvas *c = new TCanvas("cFkRes", "", 900, 750);
    c->SetMargin(0.13, 0.03, 0.13, 0.075); c->SetTicks(1, 1);
    TH1F *fr = c->DrawFrame(60., 0., 500., 15.);
    fr->GetXaxis()->SetTitle("Jet #it{p}_{T} (GeV)"); fr->GetYaxis()->SetTitle("Combinatorial-jet uncertainty (%)");
    fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    const char *colH[4] = {"#56B4E9", "#009E73", "#E69F00", "#D55E00"};
    const int lsty[4] = {1, 7, 1, 7};
    TLegend *lg = makeLegend(0.55, 0.66, 0.95, 0.90, 0.036);
    for(int p = 0; p < 4; p++){
      TH1 *h0 = (TH1*) fs->Get(Form("h_sysRel_fakeJets_C%d_incl", cls[p] + 1));
      if(!h0){ printf("ERROR: assigned fakeJets missing\n"); return; }
      TH1D *h = (TH1D*) h0->Clone(Form("fs%d", p)); h->SetDirectory(nullptr); h->Scale(100.);
      h->SetLineColor(TColor::GetColor(colH[p])); h->SetLineWidth(4); h->SetLineStyle(lsty[p]); h->SetMarkerSize(0);
      h->Draw("hist same");
      lg->AddEntry(h, clsL[p], "l");
    }
    lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034);
    t.DrawLatex(0.55, 0.60, "spectra and #it{R}_{Z} (pp: no subtraction)");
    c->cd(); TLatex h; h.SetNDC(); h.SetTextAlign(11);
    h.SetTextFont(61); h.SetTextSize(0.055); h.DrawLatex(0.13, 0.943, "CMS");
    h.SetTextFont(52); h.SetTextSize(0.042); h.DrawLatex(0.13 + 0.135*0.833, 0.943, "Internal");
    h.SetTextFont(42); h.SetTextAlign(31); h.DrawLatex(0.97, 0.943, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, Form("%s/fakeSys_result_PF.pdf", figDir));
  }
}
