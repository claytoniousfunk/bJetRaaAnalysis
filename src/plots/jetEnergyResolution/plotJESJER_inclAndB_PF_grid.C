// PF-jet energy scale (top) and resolution (bottom) vs gen jet pT, INCLUSIVE jets (left)
// and MUON-TAGGED b jets (right), pp and the four PbPb classes overlaid, peripheral to
// central, 2 x 2 shared-border panels with common y axes, CMS style (AN fig:jesjer,
// 2026-12-04, user: "make a second column which shows the muon-tagged jets. Make the
// y-axis labels bigger"). Combines plotJESJER_PF_grid.C (inclusive, moments read by
// plotJESJER_caloVsPF.C's getResult) and plotMuTaggedJESJER_PF_grid.C (b jets, moments
// of plotMuTaggedJES_caloVsPF.C's response maps); both included, numbers unchanged.
//
// Usage: root -l -b -q 'plotJESJER_inclAndB_PF_grid.C'   (from src/plots/jetEnergyResolution/)
// Writes figures/jetEnergyResolution/JESJER_inclAndMuTaggedB_PFJets_grid.pdf

#include "plotJESJER_caloVsPF.C"
#include "plotMuTaggedJES_caloVsPF.C"
#include "../../../headers/plotting/gridPads.h"

void plotJESJER_inclAndB_PF_grid()
{
  initPlotStyle();
  const int nP = 5;
  const int inclCls[nP] = {0, 4, 3, 2, 1};    // plotJESJER_caloVsPF.C index: 0 = pp, 1 = 0-10% ...
  const int bCls[nP]    = {-1, 3, 2, 1, 0};   // coarse class for getMap, -1 = pp
  const char *lab[nP] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const char *hex[nP] = {"#000000", "#0072B2", "#009E73", "#E69F00", "#D55E00"};
  const int   mk[nP]  = {markOpenSquare, markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle};
  const double sz[nP] = {1.9, 1.8, 1.7, 2.3, 1.9};
  const double xLo = 60., xHi = 300.;

  TH1D *mu[2][nP], *sig[2][nP];
  for(int i = 0; i < nP; i++){
    mu[0][i] = getResult("JES", 1, inclCls[i]); sig[0][i] = getResult("JER", 1, inclCls[i]);
    TH2D *m = getMap(bCls[i] < 0 ? ppPF : phPF, bCls[i], true);
    if(!mu[0][i] || !sig[0][i] || !m) return;
    mu[1][i]  = new TH1D(Form("muB_%d", i),  "", nGen, genEdges);
    sig[1][i] = new TH1D(Form("sigB_%d", i), "", nGen, genEdges);
    moments(m, mu[1][i], sig[1][i]);
  }

  TCanvas *cv = new TCanvas("cvJESJER2", "", 1700, 1150);
  GridPads g = makeGridPads(cv, 2, 2, 0.13, 0.02, 0.10, 0.07);
  const double yLo[2] = {0.751, 0.051}, yHi[2] = {1.099, 0.339};   // headroom above unity for the column titles
  const char  *yT[2]  = {"#LT#it{p}_{T}^{reco} / #it{p}_{T}^{gen}#GT", "#sigma(#it{p}_{T}^{reco} / #it{p}_{T}^{gen})"};   // scale, resolution (named in the caption)
  const char  *colT[2] = {"Inclusive jets", "Muon-tagged #it{b} jets"};
  // every label and title in pixels (font 43 / 63), so all are the same size whatever the pad (2026-12-04, user)
  const int TXT = 36, LEG = 42, TTL = 46;   // labels and notes, legend, axis titles

  TLegend *leg = nullptr;
  for(int col = 0; col < 2; col++) for(int row = 0; row < 2; row++){
    g.at(col, row)->cd();
    TH1F *fr = gPad->DrawFrame(xLo, yLo[row], xHi, yHi[row]);
    g.styleFrame(fr, col, row);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(TXT); ax->SetTitleFont(43); ax->SetTitleSize(TTL); }
    if(row == 0) fr->GetXaxis()->SetLabelSize(0.);
    if(col == 1) fr->GetYaxis()->SetLabelSize(0.);
    fr->GetXaxis()->SetLabelOffset(0.015);
    fr->GetYaxis()->SetNdivisions(506);
    if(col == 0){
      fr->GetYaxis()->SetTitle(yT[row]); fr->GetYaxis()->SetTitleOffset(2.15);
      fr->GetYaxis()->CenterTitle();
    }
    if(row == 0){
      TLine *one = new TLine(xLo, 1., xHi, 1.);
      one->SetLineStyle(7); one->SetLineWidth(2); one->SetLineColor(kGray + 1); one->Draw();
      TLatex t; t.SetNDC(); t.SetTextFont(63); t.SetTextSize(TXT); t.SetTextAlign(13);
      t.DrawLatex(g.frameLeft(col) + 0.05, 1. - gPad->GetTopMargin() - 0.045, colT[col]);   // column title inside the frame, below the unity line
    }
    // legend in the empty lower part of the inclusive scale panel (points there sit above 0.95)
    if(col == 0 && row == 0){ leg = makeLegend(g.frameLeft(0) + 0.05, 0.04, 0.97, 0.44, 0.060); leg->SetTextFont(43); leg->SetTextSize(LEG); leg->SetNColumns(2); }
    for(int i = 0; i < nP; i++){
      TH1D *h = (TH1D*) (row ? sig[col][i] : mu[col][i])->Clone(Form("g_%d_%d_%d", col, row, i));
      for(int b = 1; b <= h->GetNbinsX(); b++){
        const double lo = h->GetXaxis()->GetBinLowEdge(b), hi = h->GetXaxis()->GetBinUpEdge(b);
        if(lo < (col == 0 ? xMin : xLo) - 1e-6 || hi > xHi + 1e-6 || h->GetBinContent(b) == 0.){ h->SetBinContent(b, -1.); h->SetBinError(b, 0.); }
      }
      styleH(h, hex[i], mk[i], sz[i]); h->SetLineWidth(3);
      h->Draw("E1 X0 same");
      if(leg && col == 0 && row == 0) leg->AddEntry(h, lab[i], "p");
    }
    gPad->RedrawAxis();
  }
  g.at(0, 0)->cd(); leg->Draw();
  // annotations top right of the resolution panels, clear of the points (which fall with pT)
  auto note = [&](int col, double down, const char *txt){
    g.at(col, 1)->cd(); TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(TXT); t.SetTextAlign(33);
    t.DrawLatex(1. - gPad->GetRightMargin() - 0.03, 1. - gPad->GetTopMargin() - down, txt);
  };
  note(0, 0.05, "Anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
  note(0, 0.15, "PYTHIA (pp), PYTHIA+HYDJET (PbPb)");
  note(1, 0.05, "#it{p}_{T}^{#mu} > 15 GeV");

  // x title at the same pixel size as the labels
  cv->cd(); { TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(TTL); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.012, "Generator-level jet #it{p}_{T} (GeV)"); }
  g.cmsLabel(cv, "Simulation Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.0);

  savePdfTight(cv, Form("%sJESJER_inclAndMuTaggedB_PFJets_grid.pdf", outDir));
}
