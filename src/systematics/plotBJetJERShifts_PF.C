// plotBJetJERShifts_PF.C  (2026-12-08, user: the b-jet JES figure like the inclusive one, then "same with JER")
//
// The muon-tagged b-jet JER in the layout of the inclusive JERSys_shifts_PF.pdf (figure 2 of plotJERSys_PF.C,
// copied): per system (pp, 50-80 ... 0-10%) the smeared / nominal unfolded b spectrum on a 3x2 shared-border
// grid; shaded: 1 +- the assigned (smoothed) value. Axis: the reported 80-300 GeV.
//
// Inputs: rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp<ppVar>.root   (h_unf_varRel_JERresp)
//         rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr<bTag>.root        (h_bJER_varMC_<sys>)
//         ..._<bTag>_smoothSys.root                                                        (h_sysRel_JER_b_<sys>)
// Output: figures/systematics/JER/bJetJERSys_shifts_PF.pdf
// Run from src/systematics/:  root -l -b -q plotBJetJERShifts_PF.C
#include "TBox.h"
#include "TLine.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/functions/jerSmear.h"

void plotBJetJERShifts_PF(TString bTag = "_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch",
                          TString ppVar = "_csvV2_2D7bins_nIterOpt")
{
  initPlotStyle();
  const TString base = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + bTag;
  TFile *fv = TFile::Open(base + ".root"), *fsm = TFile::Open(base + "_smoothSys.root");
  TFile *fp = TFile::Open("../../rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp" + ppVar + ".root");
  if(!fv || fv->IsZombie() || !fsm || fsm->IsZombie() || !fp || fp->IsZombie()){ printf("ERROR: input missing\n"); return; }
  const char *sysT[5] = {"pp", "C4", "C3", "C2", "C1"};
  const char *lab[5]  = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const double ptLo = 80., ptHi = 300., yLo = 0.65, yHi = 1.35;
  const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;

  TCanvas *c = new TCanvas("cBJERsh", "", 1500, 1000);
  GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
  TH1D *legR = nullptr;
  TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);
  printf("\n  b-jet JER: smeared / nominal - 1 (assigned)\n");
  for(int p = 0; p < 6; p++){
    const int ix = p % 3, iy = p / 3;
    g.at(ix, iy)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, ix, iy, 0.060);
    if(!g.top(iy) && g.left(ix)) fr->GetYaxis()->ChangeLabel(0);   // as the inclusive figure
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
      g.text(ix, iy, 0.66, "#it{b} jets, |#it{#eta}^{jet}| < 1.6", 0.050);
      continue;
    }
    TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(3); one->SetLineColor(kGray+2); one->Draw();
    TH1 *v = p == 0 ? (TH1*) fp->Get("h_unf_varRel_JERresp") : (TH1*) fv->Get(Form("h_bJER_varMC_%s", sysT[p]));
    TH1 *sm = (TH1*) fsm->Get(Form("h_sysRel_JER_b_%s", sysT[p])), *raw = (TH1*) fv->Get(Form("h_sysRel_JER_b_%s", sysT[p]));
    if(!v || !sm || !raw){ printf("ERROR: b JER histograms missing for %s\n", sysT[p]); return; }
    for(int b = 1; b <= sm->GetNbinsX(); b++){
      const double lo = sm->GetXaxis()->GetBinLowEdge(b), hi = sm->GetXaxis()->GetBinUpEdge(b), s = sm->GetBinContent(b);
      if(lo < ptLo - 1e-6 || hi > ptHi + 1e-6) continue;
      if(1. + s > yHi || 1. - s < yLo) printf("WARNING: band outside the frame, %s %.0f GeV (%.3f)\n", sysT[p], lo, s);
      TBox *bx = new TBox(lo, 1. - s, hi, 1. + s); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
    }
    // one histogram bin per reported bin of the assigned axis; the line must be the source's own value
    TH1D *r = (TH1D*) raw->Clone(Form("r%d", p)); r->SetDirectory(nullptr); r->Reset();
    printf("    %-12s", lab[p]);
    for(int b = 1; b <= r->GetNbinsX(); b++){
      const double lo = r->GetXaxis()->GetBinLowEdge(b), hi = r->GetXaxis()->GetBinUpEdge(b);
      if(lo < ptLo - 1e-6 || hi > ptHi + 1e-6) continue;
      const double x = r->GetBinCenter(b), d = v->GetBinContent(v->GetXaxis()->FindBin(x));
      if(fabs(fabs(d) - fabs(raw->GetBinContent(b))) > 1e-4){ printf("\nERROR: %s %.0f GeV: variation %.4f, source %.4f\n", sysT[p], lo, d, raw->GetBinContent(b)); return; }
      if(1. + d > yHi || 1. + d < yLo) printf("WARNING: line outside the frame, %s %.0f GeV\n", sysT[p], lo);
      r->SetBinContent(b, 1. + d); r->SetBinError(b, 0.);
      printf("  %5.1f(%4.1f)", 100.*d, 100.*sm->GetBinContent(b));
    }
    printf("\n");
    r->GetXaxis()->SetRangeUser(ptLo + 1e-3, ptHi - 1e-3);
    r->SetLineColor(TColor::GetColor(okabeHex[5])); r->SetLineStyle(1); r->SetLineWidth(5); r->SetMarkerSize(0); r->Draw("hist same");
    if(p == 0) legR = r;
    g.text(ix, iy, 0.10, lab[p], 0.066);
    gPad->RedrawAxis();
  }
  g.titles(c, "Jet #it{p}_{T} (GeV)", "Smeared / nominal", 0.036, 0.022, 0.025);
  g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  gSystem->mkdir("../../figures/systematics/JER", true);
  savePdfTight(c, "../../figures/systematics/JER/bJetJERSys_shifts_PF.pdf");
}
