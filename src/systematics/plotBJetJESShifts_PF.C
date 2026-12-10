// plotBJetJESShifts_PF.C  (2026-12-08, user: "make the b-jet JES uncertainty plot exactly like the inclusive one")
//
// The muon-tagged b-jet JES in the layout of the inclusive JEUSys_shifts_PF.pdf (figure 2 of plotJEUSys_PF.C,
// copied): per system (pp, 50-80 ... 0-10%) the unfolded b jets per Z, shifted / nominal, up and down, on a
// 3x2 shared-border grid; shaded: 1 +- the assigned (smoothed) value. Differences from the inclusive figure:
// the shift is applied to the smooth fit of the MEASURED b spectrum (not to simulation), and the axis is the
// reported 80-300 GeV.
//
// Inputs: rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr<bTag>.root          (h_varRel_JEU_{up,down}_b_<sys>)
//         ..._<bTag>_smoothSys.root                                                          (h_sysRel_JEU_b_<sys>)
// Output: figures/systematics/JEU/bJetJESSys_shifts_PF.pdf
// Run from src/systematics/:  root -l -b -q plotBJetJESShifts_PF.C
#include "TBox.h"
#include "TLine.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBJetJESShifts_PF(TString bTag = "_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch")
{
  initPlotStyle();
  const TString base = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + bTag;
  TFile *fv = TFile::Open(base + ".root"), *fsm = TFile::Open(base + "_smoothSys.root");
  if(!fv || fv->IsZombie() || !fsm || fsm->IsZombie()){ printf("ERROR: input missing\n"); return; }
  const char *sysT[5] = {"pp", "C4", "C3", "C2", "C1"};
  const char *lab[5]  = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const double ptLo = 80., ptHi = 300., yLo = 0.55, yHi = 1.55;
  const int cUp = TColor::GetColor(okabeHex[6]), cDn = TColor::GetColor(okabeHex[5]);
  const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;

  TCanvas *c = new TCanvas("cBJEUsh", "", 1500, 1000);
  GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
  TH1D *legH[2] = {nullptr};
  TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);
  printf("\n  b-jet JEU: unfolded up / down (assigned)\n");
  for(int p = 0; p < 6; p++){
    const int ix = p % 3, iy = p / 3;
    g.at(ix, iy)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, ix, iy, 0.060);
    fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
    if(p == 5){
      auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
      TLegend *lg = makeLegend(g.frameLeft(ix) + 0.05, 0.58, 0.95, 0.88, padSize(26.));
      lg->AddEntry(legH[0], "+JEU, unfolded", "l");
      lg->AddEntry(legH[1], "#minusJEU, unfolded", "l");
      lg->AddEntry(legBand, "assigned uncertainty", "f");
      lg->Draw();
      g.text(ix, iy, 0.58, "measured (fit), shifted / nominal", 0.050);
      g.text(ix, iy, 0.66, "nominal response and #it{N}_{iter} per system", 0.050);
      g.text(ix, iy, 0.74, "#it{b} jets, |#it{#eta}^{jet}| < 1.6", 0.050);
      continue;
    }
    TH1 *sm = (TH1*) fsm->Get(Form("h_sysRel_JEU_b_%s", sysT[p]));
    TH1 *up = (TH1*) fv->Get(Form("h_varRel_JEU_up_b_%s", sysT[p])), *dn = (TH1*) fv->Get(Form("h_varRel_JEU_down_b_%s", sysT[p]));
    if(!sm || !up || !dn){ printf("ERROR: b JEU histograms missing for %s\n", sysT[p]); return; }
    for(int b = 1; b <= sm->GetNbinsX(); b++){
      const double lo = sm->GetXaxis()->GetBinLowEdge(b), hi = sm->GetXaxis()->GetBinUpEdge(b), v = sm->GetBinContent(b);
      if(lo < ptLo - 1e-6 || hi > ptHi + 1e-6) continue;
      TBox *bx = new TBox(lo, 1. - v, hi, 1. + v); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
    }
    TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(3); one->SetLineColor(kGray+2); one->Draw();
    // shifted / nominal = 1 + stored relative shift, on the reported bins only
    auto ratio = [&](TH1 *h, int col){
      TH1D *r = (TH1D*) h->Clone(Form("%s_r", h->GetName())); r->SetDirectory(nullptr);
      for(int b = 1; b <= r->GetNbinsX(); b++){ r->SetBinContent(b, 1. + h->GetBinContent(b)); r->SetBinError(b, 0.); }
      r->GetXaxis()->SetRangeUser(ptLo + 1e-3, ptHi - 1e-3);
      r->SetLineColor(col); r->SetLineStyle(1); r->SetLineWidth(5); r->SetMarkerSize(0); r->Draw("hist same");
      return r;
    };
    TH1D *uu = ratio(up, cUp), *ud = ratio(dn, cDn);
    if(p == 0){ legH[0] = uu; legH[1] = ud; }
    printf("    %-12s", lab[p]);
    for(int b = 1; b <= up->GetNbinsX(); b++){
      const double lo = up->GetXaxis()->GetBinLowEdge(b);
      if(lo < ptLo - 1e-6 || lo >= ptHi - 1e-6) continue;
      printf("  %5.1f/%5.1f(%4.1f)", 100.*up->GetBinContent(b), 100.*dn->GetBinContent(b), 100.*sm->GetBinContent(sm->GetXaxis()->FindBin(up->GetBinCenter(b))));
    }
    printf("\n");
    g.text(ix, iy, 0.10, lab[p], 0.066);
    gPad->RedrawAxis();
  }
  g.titles(c, "Jet #it{p}_{T} (GeV)", "Shifted / nominal", 0.036, 0.022, 0.025);
  g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  gSystem->mkdir("../../figures/systematics/JEU", true);
  savePdfTight(c, "../../figures/systematics/JEU/bJetJESSys_shifts_PF.pdf");
}
