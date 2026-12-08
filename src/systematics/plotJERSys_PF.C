// Extraction of the jet energy resolution (JER) systematic of the inclusive jets per Z,
// PF MBcaloMatched deck chain (2026-10-21, systematics walkthrough, item B2).
//
// The systematic (inclusiveJetsPerZSys_PF.C, headers/functions/jerSmear.h), since 2026-11-19: the NOMINAL
// response is the simulation's own (x1.0, unsmeared) and the variation smears it to x1.15 its width (extra
// Gaussian of width sqrt(1.15^2 - 1) = 0.568 x the column's own relative resolution x pT^gen). The figure
// labels follow jerSmear::nomScale() / varScale(). The measured spectrum is unfolded with the
// nominal N; |smeared / nominal - 1| is the JER. Since 2026-11-05 (user) the "measured spectrum" is the
// SIMULATION's reco spectrum (the nominal response's reco projection), so the stitching, fake subtraction and
// data fluctuations do not enter; the ratio is applied to the data nominal. The data-based ratio is
// not drawn since 2026-12-07 (user). The variation is one-sided, applied symmetrically. In PbPb / pp the
// pp and PbPb JER are CORRELATED (2026-10-22, user; uncorrelated 2026-10-21 to 10-22): the R_Z value is
// |ratio of the varied spectra - 1|. Sources without a
// pT trend are replaced by their mean over the reported bins (flattenSources).
//
// Figures (figures/systematics/JER/, CMS Internal):
//   JERSys_resolution_PF.pdf  relative resolution of the response vs pT^gen, nominal and smeared
//   JERSys_shifts_PF.pdf      smeared / nominal unfolded spectrum per system, 3x2 shared borders;
//                             shaded: 1 +- the assigned (smoothed) value from 80 GeV (_smoothSys file)
//   JERSys_RZ_PF.pdf          on R_Z per class: R_Z (pp and PbPb correlated), PbPb and pp alone; shaded:
//                             the assigned (smoothed) value from 80 GeV (style of JEUSys_RZ_PF.pdf, 2026-12-07)
//
// Inputs: rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root
//           (saveVariations: h_nominal_<sys>, h_var_JER_0_<sys>, h_resp_{nominal,JERsmeared}_<sys>)
//         the deck-chain inclusive systematics file (assigned values, reporting axis)
// Usage: root -l -b -q plotJERSys_PF.C      (from src/systematics/)
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/functions/jerSmear.h"

namespace jers {
const char *fVar = "../../rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root";
const char *fSmooth = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys.root";
const char *fSys = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
const char *figDir = "../../figures/systematics/JER";
const int N = 5;
const char *sysT[N] = {"pp", "C4", "C3", "C2", "C1"};
const char *lab[N]  = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const char *colH[N] = {"#000000", "#56B4E9", "#009E73", "#E69F00", "#D55E00"};
const double ptLo = 60., ptHi = 500.;

TH1D* toAxis(TH1D *h, TH1 *ref, const char *name){
  TH1D *o = (TH1D*) ref->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const int j = o->FindBin(h->GetBinCenter(i)); if(j < 1 || j > o->GetNbinsX()) continue;
    o->SetBinContent(j, o->GetBinContent(j) + h->GetBinContent(i));
  }
  return o;
}
TH1D* ratioH(TH1D *a, TH1D *b, const char *name){
  TH1D *r = (TH1D*) a->Clone(name); r->SetDirectory(nullptr);
  for(int i = 1; i <= r->GetNbinsX(); i++){ const double d = b->GetBinContent(i); r->SetBinContent(i, d > 0. ? a->GetBinContent(i)/d : 0.); r->SetBinError(i, 0.); }
  return r;
}
// relative resolution per gen column, as smearResp computes it: weighted RMS of pT^reco/pT^gen
TGraph* resolution(TH2D *r, double gLo, double gHi){
  TGraph *g = new TGraph();
  for(int iy = 1; iy <= r->GetNbinsY(); iy++){
    const double gc = r->GetYaxis()->GetBinCenter(iy); if(gc < gLo || gc > gHi) continue;
    double sw = 0., s1 = 0., s2 = 0.;
    for(int ix = 1; ix <= r->GetNbinsX(); ix++){
      const double w = r->GetBinContent(ix, iy); if(w <= 0.) continue;
      const double x = r->GetXaxis()->GetBinCenter(ix)/gc; sw += w; s1 += w*x; s2 += w*x*x;
    }
    if(sw <= 0.) continue;
    const double m = s1/sw;
    g->SetPoint(g->GetN(), gc, sqrt(TMath::Max(0., s2/sw - m*m)));
  }
  return g;
}
void styleLineH(TH1 *h, int col, int ls, int lw){ h->SetLineColor(col); h->SetLineStyle(ls); h->SetLineWidth(lw); h->SetMarkerSize(0); }
} // namespace jers

void plotJERSys_PF(){
  using namespace jers;
  TFile *fv = TFile::Open(fVar), *fs = TFile::Open(fSys);
  if(!fv || fv->IsZombie() || !fs || fs->IsZombie()){ printf("ERROR: input missing (run inclusiveJetsPerZSys_PF.C with saveVariations)\n"); return; }
  initPlotStyle();
  gSystem->mkdir(figDir, true);
  TH1 *axRef = (TH1*) fs->Get("h_nom_C1_incl");

  // ---- 1. resolution of the response, nominal and smeared --------------------------
  {
    TCanvas *c = new TCanvas("cJERres", "", 900, 750);
    c->SetMargin(0.13, 0.03, 0.13, 0.075); c->SetTicks(1, 1);
    TH1F *fr = c->DrawFrame(50., 0., ptHi, 0.45);
    fr->GetXaxis()->SetTitle("Generator-level jet #it{p}_{T} (GeV)"); fr->GetYaxis()->SetTitle("#sigma(#it{p}_{T}^{reco} / #it{p}_{T}^{gen})");
    fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    TLegend *lg = makeLegend(0.55, 0.58, 0.95, 0.90, 0.034);
    TGraph *gn0 = nullptr, *gs0 = nullptr;
    printf("\n  relative resolution at pT^gen = 80 / 150 / 300 GeV: nominal -> smeared\n");
    for(int i = 0; i < N; i++){
      TH2D *r0 = (TH2D*) fv->Get(Form("h_resp_nominal_%s", sysT[i])), *r1 = (TH2D*) fv->Get(Form("h_resp_JERsmeared_%s", sysT[i]));
      if(!r0 || !r1){ printf("ERROR: responses missing for %s\n", sysT[i]); return; }
      TGraph *g0 = resolution(r0, 50., ptHi), *g1 = resolution(r1, 50., ptHi);
      const int col = TColor::GetColor(colH[i]);
      g0->SetLineColor(col); g0->SetLineWidth(3); g0->SetLineStyle(1); g0->Draw("l same");
      g1->SetLineColor(col); g1->SetLineWidth(3); g1->SetLineStyle(7); g1->Draw("l same");
      lg->AddEntry(g0, lab[i], "l");
      if(i == 0){ gn0 = g0; gs0 = g1; }
      printf("    %-12s", lab[i]);
      for(double x : {82.5, 152.5, 302.5}) printf("  %.3f -> %.3f", g0->Eval(x), g1->Eval(x));
      printf("\n");
    }
    lg->Draw();
    TLegend *ls = makeLegend(0.18, 0.78, 0.50, 0.90, 0.034);
    TGraph *dn = (TGraph*) gn0->Clone(), *ds = (TGraph*) gs0->Clone();
    ls->AddEntry(dn, jerSmear::nomScale() == 1. ? TString("nominal") : TString(Form("nominal (#times%.2f)", jerSmear::nomScale())), "l"); ls->AddEntry(ds, Form("variation (#times%.2f)", jerSmear::nomScale()*jerSmear::varScale()), "l"); ls->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034); t.DrawLatex(0.18, 0.72, "anti-#it{k}_{T} #it{R} = 0.4 PF, |#it{#eta}^{jet}| < 1.6");
    c->cd(); TLatex h; h.SetNDC(); h.SetTextAlign(11);
    h.SetTextFont(61); h.SetTextSize(0.055); h.DrawLatex(0.13, 0.943, "CMS");
    h.SetTextFont(52); h.SetTextSize(0.042); h.DrawLatex(0.13 + 0.135*0.833, 0.943, "Simulation Internal");
    h.SetTextFont(42); h.SetTextAlign(31); h.DrawLatex(0.97, 0.943, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, Form("%s/JERSys_resolution_PF.pdf", figDir));
  }

  // ---- 2. smeared / nominal unfolded spectrum per system -----------------------------
  {
    TCanvas *c = new TCanvas("cJERsh", "", 1500, 1000);
    GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
    const double yLo = 0.65, yHi = 1.35;
    TH1D *legR = nullptr;
    TFile *fsm = TFile::Open(fSmooth);
    if(!fsm || fsm->IsZombie()){ printf("ERROR: smoothed-systematics file missing\n"); return; }
    const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
    TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);
    printf("\n  JER, reported bins: |smeared/nominal - 1| (bin by bin) vs the assigned value (file)\n");
    for(int p = 0; p < 6; p++){
      const int ix = p % 3, iy = p / 3;
      g.at(ix, iy)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, ix, iy, 0.060);
      if(!g.top(iy) && g.left(ix)) fr->GetYaxis()->ChangeLabel(0);   // styleFrame hides the top label; here 1.2 is clear of the seam
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      if(p == 5){
        auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
        TLegend *lg = makeLegend(g.frameLeft(ix) + 0.05, 0.74, 0.95, 0.88, padSize(26.));
        lg->AddEntry(legR, "JER variation", "l");
        lg->AddEntry(legBand, "assigned uncertainty", "f");
        lg->Draw();
        g.text(ix, iy, 0.40, "reco spectrum unfolded with the", 0.050);
        g.text(ix, iy, 0.48, Form("response smeared #times%.2f", jerSmear::varScale()), 0.050);
        g.text(ix, iy, 0.56, "/ nominal, nominal #it{N}_{iter}", 0.050);
        continue;
      }
      const int i = p;
      TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(3); one->SetLineColor(kGray+2); one->Draw();
      TH1D *n0 = (TH1D*) fv->Get(Form("h_nominal_%s", sysT[i])), *v0 = (TH1D*) fv->Get(Form("h_var_JER_0_%s", sysT[i]));
      if(!n0 || !v0){ printf("ERROR: JER variation missing for %s\n", sysT[i]); return; }
      TH1D *r = ratioH(toAxis(v0, axRef, Form("v%d", i)), toAxis(n0, axRef, Form("n%d", i)), Form("r%d", i));
      TH1 *sm = (TH1*) fsm->Get(Form("h_sysRel_JER_%s_incl", sysT[i]));
      if(!sm){ printf("ERROR: smoothed JER missing for %s\n", sysT[i]); return; }
      for(int b = 1; b <= sm->GetNbinsX(); b++){
        const double lo = sm->GetXaxis()->GetBinLowEdge(b), hi = sm->GetXaxis()->GetBinUpEdge(b), v = sm->GetBinContent(b);
        if(lo < 80. - 1e-6 || hi > ptHi + 1e-6) continue;
        if(1. + v > yHi || 1. - v < yLo) printf("WARNING: band outside the frame, %s %.0f GeV (%.3f)\n", sysT[i], lo, v);
        TBox *bx = new TBox(lo, 1. - v, hi, 1. + v); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
      }
      styleLineH(r, TColor::GetColor(okabeHex[5]), 1, 5); r->Draw("hist same");
      if(i == 0) legR = r;
      g.text(ix, iy, 0.10, lab[i], 0.066);
      TH1 *as = (TH1*) fs->Get(i == 0 ? "h_sysRel_JER_pp_incl" : Form("h_sysRel_JER_%s_incl", sysT[i]));
      printf("    %-12s", lab[i]);
      for(int b = 1; b <= r->GetNbinsX(); b++) printf("  %5.1f(%4.1f)", 100.*fabs(r->GetBinContent(b) - 1.), as ? 100.*as->GetBinContent(b) : -1.);
      printf("\n");
      gPad->RedrawAxis();
    }
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Smeared / nominal", 0.036, 0.022, 0.025);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, Form("%s/JERSys_shifts_PF.pdf", figDir));
  }

  // ---- 3. on R_Z --------------------------------------------------------------------
  {
    TCanvas *c = new TCanvas("cJERrz", "", 1800, 800);
    GridPads g = makeGridPads(c, 4, 1, 0.065, 0.012, 0.14, 0.09);
    const int cAA = TColor::GetColor(okabeHex[6]), cPP = TColor::GetColor(okabeHex[5]);   // as the JEU R_Z figure
    TFile *fsm = TFile::Open(fSmooth);
    if(!fsm || fsm->IsZombie()){ printf("ERROR: smoothed-systematics file missing\n"); return; }
    const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
    TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);
    TH1 *lH[3] = {nullptr};
    TH1 *hpp = (TH1*) fs->Get("h_sysRel_JER_pp_incl");
    for(int p = 0; p < 4; p++){
      const int i = p + 1;
      g.at(p, 0)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, 35.); g.styleFrame(fr, p, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(p > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      TH1 *haa = (TH1*) fs->Get(Form("h_sysRel_JER_%s_incl", sysT[i])), *hrz = (TH1*) fs->Get(Form("h_sysRel_JER_PbPbOverPP_%s_incl", sysT[i]));
      TH1D *as = (TH1D*) hrz->Clone(Form("as%d", p)), *a = (TH1D*) haa->Clone(Form("a%d", p)), *q = (TH1D*) hpp->Clone(Form("q%d", p));
      for(TH1D *h : {as, a, q}){ h->SetDirectory(nullptr); h->Scale(100.); }
      TH1 *sm = (TH1*) fsm->Get(Form("h_sysRel_JER_PbPbOverPP_%s_incl", sysT[i]));
      if(!sm){ printf("ERROR: smoothed R_Z JER missing for %s\n", sysT[i]); return; }
      for(int b = 1; b <= sm->GetNbinsX(); b++){
        const double lo = sm->GetXaxis()->GetBinLowEdge(b), hi = sm->GetXaxis()->GetBinUpEdge(b), v = 100.*sm->GetBinContent(b);
        if(lo < 80. - 1e-6 || hi > ptHi + 1e-6) continue;
        TBox *bx = new TBox(lo, 0., hi, v); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
      }
      styleLineH(a, cAA, 1, 4); styleLineH(q, cPP, 7, 4); styleLineH(as, kBlack, 1, 5);
      for(TH1D *h : {a, q, as}) h->Draw("hist same");
      if(p == 0){ lH[0] = as; lH[1] = a; lH[2] = q; }
      g.text(p, 0, 0.08, Form("%s / pp", lab[i] + 5), 0.060);
      gPad->RedrawAxis();
    }
    auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c->GetWw(), pd->GetAbsHNDC()*c->GetWh()); };
    g.at(0, 0)->cd();
    TLegend *l0 = makeLegend(g.frameLeft(0) + 0.04, 0.64, 0.98, 0.79, padSize(g.at(0, 0), 26.));
    l0->AddEntry(lH[0], "R_{Z} (correlated)", "l");
    l0->AddEntry(legBand, "assigned uncertainty", "f");
    l0->Draw();
    g.at(1, 0)->cd();
    TLegend *l1 = makeLegend(0.06, 0.64, 0.98, 0.79, padSize(g.at(1, 0), 26.));
    l1->AddEntry(lH[1], "PbPb alone", "l");
    l1->AddEntry(lH[2], "pp alone", "l");
    l1->Draw();
    g.titles(c, "Jet #it{p}_{T} (GeV)", "JER (%)", 0.048, 0.020, 0.030, 0.048);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
    savePdfTight(c, Form("%s/JERSys_RZ_PF.pdf", figDir));
  }
}
