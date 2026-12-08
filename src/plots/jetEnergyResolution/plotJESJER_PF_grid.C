// Inclusive PF-jet energy scale (top) and resolution (bottom) vs gen jet pT,
// pp and the four PbPb classes overlaid, peripheral to central (pp, 50-80 ...
// 0-10%), the two panels sharing their border, CMS style (AN figure,
// 2026-11-03). Replaces JESJER_PFJets_simple.pdf in the AN.
//
// Same inputs and definitions as plotJESJER_caloVsPF.C (included; its
// getResult reads rootFiles/JES, rootFiles/JER, PF jets): scale = mean and
// resolution = standard deviation of pT^reco / pT^gen for matched jets, PYTHIA
// (pp) and PYTHIA+HYDJET (PbPb), manual-JEC response scans of 2026-09-21.
//
// Usage: root -l -b -q 'plotJESJER_PF_grid.C'   (from src/plots/jetEnergyResolution/)
// Writes figures/jetEnergyResolution/JESJER_PFJets_grid.pdf

#include "plotJESJER_caloVsPF.C"
#include "../../../headers/plotting/gridPads.h"

void plotJESJER_PF_grid()
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);

  // draw order and style: pp, then peripheral to central (index into clsLabel)
  const int   order[NCls] = {0, 4, 3, 2, 1};
  const char *hex[NCls]   = {"#000000", "#0072B2", "#009E73", "#E69F00", "#D55E00"};
  const int   mk[NCls]    = {markOpenSquare, markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle};
  const double sz[NCls]   = {1.7, 1.6, 1.5, 2.1, 1.7};
  const double xHi = 300.;

  TH1D *mu[NCls], *sig[NCls];
  for(int c = 0; c < NCls; c++){
    mu[c] = getResult("JES", 1, c); sig[c] = getResult("JER", 1, c);
    if(!mu[c] || !sig[c]) return;
  }

  TCanvas *cv = new TCanvas("cv", "", 1000, 1100);
  GridPads g = makeGridPads(cv, 1, 2, 0.15, 0.03, 0.10, 0.06);
  const double yLo[2] = {0.951, 0.05}, yHi[2] = {1.019, 0.33};
  const char  *yT[2]  = {"Scale  #LT#it{p}_{T}^{reco} / #it{p}_{T}^{gen}#GT", "Resolution  #sigma(#it{p}_{T}^{reco} / #it{p}_{T}^{gen})"};

  TLegend *leg = nullptr;
  for(int row = 0; row < 2; row++){
    g.at(0, row)->cd();
    TH1F *fr = gPad->DrawFrame(xMin, yLo[row], xHi, yHi[row]);
    g.styleFrame(fr, 0, row, 0.050);
    fr->GetYaxis()->SetTitle(yT[row]); fr->GetYaxis()->SetTitleFont(42);
    fr->GetYaxis()->SetTitleSize(0.052); fr->GetYaxis()->SetTitleOffset(1.35);
    fr->GetYaxis()->CenterTitle();
    if(row == 0){
      TLine *one = new TLine(xMin, 1., xHi, 1.);
      one->SetLineStyle(7); one->SetLineWidth(2); one->SetLineColor(kGray + 1); one->Draw();
    } else leg = makeLegend(0.70, 0.52, 0.95, 0.94, 0.052);

    for(int i = 0; i < NCls; i++){
      const int c = order[i];
      TH1D *h = (TH1D*) (row ? sig[c] : mu[c])->Clone(Form("grid_%d_%d", row, c));
      for(int b = 1; b <= h->GetNbinsX(); b++)   // bins below xMin and the calculator's skipped (zero) bins
        if(h->GetXaxis()->GetBinLowEdge(b) < xMin - 1e-6 || h->GetBinContent(b) == 0.){ h->SetBinContent(b, -1.); h->SetBinError(b, 0.); }
      styleH(h, hex[i], mk[i], sz[i]); h->SetLineWidth(3);
      h->Draw("E1 X0 same");
      if(leg) leg->AddEntry(h, c == 0 ? "pp" : Form("PbPb %s", clsLabel[c]), "p");
    }
    gPad->RedrawAxis();
  }

  g.at(0, 1)->cd(); leg->Draw();
  g.at(0, 0)->cd();
  g.text(0, 0, 0.13, "Anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6", 0.050);
  g.text(0, 0, 0.21, "PYTHIA (pp), PYTHIA+HYDJET (PbPb)", 0.050);

  g.titles(cv, "Generator-level jet #it{p}_{T} (GeV)", "", 0.042, 0.03, 0.025);
  g.cmsLabel(cv, "Simulation Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.0);

  savePdfTight(cv, Form("%sJESJER_PFJets_grid.pdf", outDir));
}
