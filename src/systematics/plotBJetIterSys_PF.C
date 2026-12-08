// Iterations systematic of the b-jet unfolding (2026-11-05), the b-jet copy of plotIterSys_PF.C since 2026-12-07
// (user: "Yes, split it"): two figures, as for the inclusive jets.
//   bJetIterSys_PF<outSfx>.pdf     (N-1)/N and (N+1)/N per system, 3x2 shared borders; shaded: 1 +- the assigned
//                                  (smoothed) value
//   bJetIterSys_RZ_PF<outSfx>.pdf  on R_Z(b) per class: quadrature sum, PbPb and pp alone, bin by bin; shaded:
//                                  assigned (smoothed)
//
// Inputs: the b-jet systematics file (h_bIter_{nom,up,dn}_C<i>, h_sysRel_iterations_*), its _smoothSys version, and
// the pp unfolded file (h_bJetPt_unfolded and the N -+ 1 spectra).
// Usage, from src/systematics/:  root -l -b -q plotBJetIterSys_PF.C

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TBox.h"
#include "TLine.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBJetIterSys_PF(TString fSys = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch.root",
                        TString fPP = "../../rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp_csvV2_2D7bins_nIterOpt.root",
                        int nPP = 2, TString outSfx = "_csvV2_2D7bins_nIterOpt")
{
  initPlotStyle();
  TString fSmName = fSys; fSmName.ReplaceAll(".root", "_smoothSys.root");
  TFile *fs = TFile::Open(fSys), *fsm = TFile::Open(fSmName), *fp = TFile::Open(fPP);
  if(!fs || !fsm || !fp || fs->IsZombie() || fsm->IsZombie() || fp->IsZombie()){ printf("ERROR: input missing\n"); return; }
  const char *sys[5] = {"pp", "C4", "C3", "C2", "C1"};
  const char *lab[5] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const double xLo = 80., xHi = 300.;
  const int cLo = TColor::GetColor(okabeHex[5]), cHi = TColor::GetColor(okabeHex[6]);
  const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
  TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);
  gSystem->mkdir("../../figures/systematics/iterations", kTRUE);
  auto inRep = [&](TH1 *h, int b){ const double lo = h->GetXaxis()->GetBinLowEdge(b); return lo >= xLo - 1e-6 && lo < xHi - 1e-6; };
  auto band = [&](const TString &name, bool symmetric, double scale){   // 1 +- v, or 0 to scale*v
    TH1 *sm = (TH1*) fsm->Get(name);
    if(!sm){ printf("ERROR: %s missing\n", name.Data()); return; }
    for(int b = 1; b <= sm->GetNbinsX(); b++){
      if(!inRep(sm, b)) continue;
      const double v = scale*sm->GetBinContent(b);
      TBox *bx = new TBox(sm->GetXaxis()->GetBinLowEdge(b), symmetric ? 1. - v : 0., sm->GetXaxis()->GetBinUpEdge(b), symmetric ? 1. + v : v);
      bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
    }
  };

  // ratios (N -+ 1) / N per system
  TH1D *rUp[5] = {}, *rDn[5] = {}, *uBin[5] = {}; int nOpt[5] = {nPP, 0, 0, 0, 0};
  for(int k = 0; k < 5; k++){
    TH1D *nom = nullptr, *up = nullptr, *dn = nullptr;
    if(k == 0){ fp->GetObject("h_bJetPt_unfolded", nom); fp->GetObject(Form("h_bJetPt_unfolded_N%d", nPP + 1), up); fp->GetObject(Form("h_bJetPt_unfolded_N%d", nPP - 1), dn); }
    else { fs->GetObject(Form("h_bIter_nom_%s", sys[k]), nom); fs->GetObject(Form("h_bIter_up_%s", sys[k]), up); fs->GetObject(Form("h_bIter_dn_%s", sys[k]), dn);
           if(nom) sscanf(nom->GetTitle(), "N = %d", &nOpt[k]); }
    if(!nom || !up){ printf("ERROR: spectra missing for %s (rerun bJetsPerZSys_PF_PbPb.C)\n", lab[k]); return; }
    rUp[k] = (TH1D*) up->Clone(Form("rUp%d", k)); rUp[k]->SetDirectory(nullptr); rUp[k]->Divide(nom);
    if(dn){ rDn[k] = (TH1D*) dn->Clone(Form("rDn%d", k)); rDn[k]->SetDirectory(nullptr); rDn[k]->Divide(nom); }
    uBin[k] = (TH1D*) rUp[k]->Clone(Form("ub%d", k)); uBin[k]->SetDirectory(nullptr);
    for(int b = 1; b <= uBin[k]->GetNbinsX(); b++){ double e = fabs(rUp[k]->GetBinContent(b) - 1.); if(rDn[k]) e = TMath::Max(e, fabs(rDn[k]->GetBinContent(b) - 1.)); uBin[k]->SetBinContent(b, e); uBin[k]->SetBinError(b, 0.); }
    for(TH1D *h : {rUp[k], rDn[k]}) if(h){ for(int b = 1; b <= h->GetNbinsX(); b++) h->SetBinError(b, 0.);
      h->GetXaxis()->SetRangeUser(xLo + 1e-3, xHi - 1e-3); h->SetMarkerSize(0); h->SetLineWidth(5); h->SetFillStyle(0); }
    rUp[k]->SetLineColor(cHi); rUp[k]->SetLineStyle(7); if(rDn[k]){ rDn[k]->SetLineColor(cLo); rDn[k]->SetLineStyle(1); }
  }

  // ---- figure 1: per system ------------------------------------------------------------
  {
    TCanvas *c = new TCanvas("cBItSh", "", 1500, 1000);
    GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
    for(int p = 0; p < 6; p++){
      const int ix = p % 3, iy = p / 3;
      g.at(ix, iy)->cd();
      TH1F *fr = gPad->DrawFrame(xLo, 0.75, xHi, 1.25); g.styleFrame(fr, ix, iy, 0.060);
      if(!g.top(iy) && g.left(ix)) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(p == 5){
        auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
        TLegend *lg = makeLegend(g.frameLeft(ix) + 0.05, 0.64, 0.95, 0.90, padSize(26.));
        lg->AddEntry(rDn[2], "#it{N} #minus 1", "l"); lg->AddEntry(rUp[2], "#it{N} + 1", "l"); lg->AddEntry(legBand, "assigned uncertainty", "f"); lg->Draw();
        g.text(ix, iy, 0.48, "measured spectrum unfolded with", 0.050);
        g.text(ix, iy, 0.56, "#it{N} #pm 1 iterations, over #it{N}", 0.050);
        g.text(ix, iy, 0.64, "muon-tagged #it{b} jets", 0.050);
        continue;
      }
      band(Form("h_sysRel_iterations_b_%s", sys[p]), true, 1.);
      TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(3); one->SetLineColor(kGray+2); one->Draw();
      if(rDn[p]) rDn[p]->Draw("hist same");
      rUp[p]->Draw("hist same");
      g.text(ix, iy, 0.10, Form("%s,  #it{N} = %d", lab[p], nOpt[p]), 0.066);
      printf("  %-12s N %d  max |N+-1 / N - 1| (%%):", lab[p], nOpt[p]);
      for(int b = 1; b <= uBin[p]->GetNbinsX(); b++) if(inRep(uBin[p], b)) printf(" %.1f", 100.*uBin[p]->GetBinContent(b));
      printf("\n");
      gPad->RedrawAxis();
    }
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Varied / nominal", 0.036, 0.022, 0.025);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, "../../figures/systematics/iterations/bJetIterSys_PF" + outSfx + ".pdf");
  }

  // ---- figure 2: on R_Z(b) -------------------------------------------------------------
  {
    TCanvas *c = new TCanvas("cBItRz", "", 1800, 800);
    GridPads g = makeGridPads(c, 4, 1, 0.065, 0.012, 0.14, 0.09);
    TH1 *lH[3] = {nullptr};
    for(int p = 0; p < 4; p++){
      const int i = p + 1;
      g.at(p, 0)->cd();
      TH1F *fr = gPad->DrawFrame(xLo, 0., xHi, 30.); g.styleFrame(fr, p, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      TH1D *r = (TH1D*) uBin[i]->Clone(Form("r%d", p)), *a = (TH1D*) uBin[i]->Clone(Form("a%d", p)), *q = (TH1D*) uBin[0]->Clone(Form("q%d", p));
      for(TH1D *h : {r, a, q}){ h->SetDirectory(nullptr); h->GetXaxis()->SetRangeUser(xLo + 1e-3, xHi - 1e-3); h->SetMarkerSize(0); h->SetFillStyle(0); }
      for(int b = 1; b <= r->GetNbinsX(); b++) r->SetBinContent(b, hypot(uBin[i]->GetBinContent(b), uBin[0]->GetBinContent(uBin[0]->FindBin(r->GetBinCenter(b)))));
      TH1D *st = nullptr; fs->GetObject(Form("h_sysRel_iterations_b_PbPbOverPP_%s", sys[i]), st);
      if(!st){ printf("ERROR: stored R_Z(b) iterations missing for %s\n", lab[i]); return; }
      for(int b = 1; b <= r->GetNbinsX(); b++) if(inRep(r, b) && fabs(st->GetBinContent(b) - r->GetBinContent(b)) > 2e-3) printf("NOTE: %s %.0f GeV, stored %.2f%% vs quadrature sum %.2f%%\n", lab[i], r->GetBinLowEdge(b), 100.*st->GetBinContent(b), 100.*r->GetBinContent(b));
      band(Form("h_sysRel_iterations_b_PbPbOverPP_%s", sys[i]), false, 100.);
      for(TH1D *h : {r, a, q}) h->Scale(100.);
      a->SetLineColor(cHi); a->SetLineWidth(4); a->SetLineStyle(1); q->SetLineColor(cLo); q->SetLineWidth(4); q->SetLineStyle(7); r->SetLineColor(kBlack); r->SetLineWidth(5); r->SetLineStyle(1);
      for(TH1D *h : {a, q, r}) h->Draw("hist same");   // as the inclusive figure: the sum on top
      if(p == 0){ lH[0] = r; lH[1] = a; lH[2] = q; }
      g.text(p, 0, 0.08, Form("%s / pp", lab[i] + 5), 0.060);
      gPad->RedrawAxis();
    }
    auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c->GetWw(), pd->GetAbsHNDC()*c->GetWh()); };
    g.at(0, 0)->cd();
    TLegend *l0 = makeLegend(g.frameLeft(0) + 0.04, 0.64, 0.98, 0.79, padSize(g.at(0, 0), 26.));
    l0->AddEntry(lH[0], "R_{Z}(b) (quadrature sum)", "l"); l0->AddEntry(legBand, "assigned uncertainty", "f"); l0->Draw();
    g.at(1, 0)->cd();
    TLegend *l1 = makeLegend(0.06, 0.64, 0.98, 0.79, padSize(g.at(1, 0), 26.));
    l1->AddEntry(lH[1], "PbPb alone", "l"); l1->AddEntry(lH[2], "pp alone", "l"); l1->Draw();
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Iterations (%)", 0.048, 0.020, 0.030, 0.048);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
    savePdfTight(c, "../../figures/systematics/iterations/bJetIterSys_RZ_PF" + outSfx + ".pdf");
  }
}
