// PF-jet energy scale (top) and resolution (bottom) of MUON-TAGGED b jets vs gen
// jet pT, pp and the four PbPb classes overlaid, peripheral to central (pp,
// 50-80 ... 0-10%), the two panels sharing their border, CMS style (AN figure
// for the b-jet unfolding section, 2026-11-04). Layout and styles of
// plotJESJER_PF_grid.C, the inclusive-jet figure it is read against.
//
// Moments from plotMuTaggedJES_caloVsPF.C (included; its PF response scans,
// getMap and moments are used unchanged): mean and standard deviation of
// pT^reco / pT^gen of generator b jets (flavor creation + g->bb) matched to a
// muon-tagged reco PF jet, per gen window 60-300 GeV, reco bin centers, reco
// above 20 GeV. PYTHIA (pp) and PYTHIA+HYDJET (PbPb), the response scans of the
// b-jet unfolding.
//
// Usage: root -l -b -q 'plotMuTaggedJESJER_PF_grid.C'   (from src/plots/jetEnergyResolution/)
// Writes figures/jetEnergyResolution/JESJER_muTaggedB_PFJets_grid.pdf

#include "plotMuTaggedJES_caloVsPF.C"
#include "../../../headers/plotting/gridPads.h"

void plotMuTaggedJESJER_PF_grid()
{
  initPlotStyle();
  const int nP = 5;
  const int cls[nP] = {-1, 3, 2, 1, 0};   // pp, then coarse class 50-80 ... 0-10%
  const char *lab[nP] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const char *hex[nP] = {"#000000", "#0072B2", "#009E73", "#E69F00", "#D55E00"};
  const int   mk[nP]  = {markOpenSquare, markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle};
  const double sz[nP] = {1.7, 1.6, 1.5, 2.1, 1.7};
  const double xLo = 60., xHi = 300.;

  TH1D *mu[nP], *sig[nP];
  for(int i = 0; i < nP; i++){
    TH2D *m = getMap(cls[i] < 0 ? ppPF : phPF, cls[i], true);
    if(!m) return;
    mu[i]  = new TH1D(Form("muB_%d", i),  "", nGen, genEdges);
    sig[i] = new TH1D(Form("sigB_%d", i), "", nGen, genEdges);
    moments(m, mu[i], sig[i]);
    printf("%-12s mean:", lab[i]);  for(int g = 1; g < nGen; g++) printf(" %.3f", mu[i]->GetBinContent(g));
    printf("   sigma:");            for(int g = 1; g < nGen; g++) printf(" %.3f", sig[i]->GetBinContent(g));
    printf("\n");
  }

  TCanvas *cv = new TCanvas("cvMuB", "", 1000, 1100);
  GridPads g = makeGridPads(cv, 1, 2, 0.15, 0.03, 0.10, 0.06);
  const double yLo[2] = {0.751, 0.08}, yHi[2] = {1.019, 0.32};
  const char  *yT[2]  = {"Scale  #LT#it{p}_{T}^{reco} / #it{p}_{T}^{gen}#GT", "Resolution  #sigma(#it{p}_{T}^{reco} / #it{p}_{T}^{gen})"};

  TLegend *leg = nullptr;
  for(int row = 0; row < 2; row++){
    g.at(0, row)->cd();
    TH1F *fr = gPad->DrawFrame(xLo, yLo[row], xHi, yHi[row]);
    g.styleFrame(fr, 0, row, 0.050);
    fr->GetYaxis()->SetTitle(yT[row]); fr->GetYaxis()->SetTitleFont(42);
    fr->GetYaxis()->SetTitleSize(0.052); fr->GetYaxis()->SetTitleOffset(1.35);
    fr->GetYaxis()->CenterTitle();
    if(row == 0){
      TLine *one = new TLine(xLo, 1., xHi, 1.);
      one->SetLineStyle(7); one->SetLineWidth(2); one->SetLineColor(kGray + 1); one->Draw();
    } else leg = makeLegend(0.70, 0.52, 0.95, 0.94, 0.052);

    for(int i = 0; i < nP; i++){
      TH1D *h = (TH1D*) (row ? sig[i] : mu[i])->Clone(Form("gridB_%d_%d", row, i));
      for(int b = 1; b <= h->GetNbinsX(); b++)
        if(h->GetXaxis()->GetBinLowEdge(b) > xHi - 1e-6 || h->GetBinContent(b) == 0.){ h->SetBinContent(b, -1.); h->SetBinError(b, 0.); }
      styleH(h, hex[i], mk[i], sz[i]); h->SetLineWidth(3);
      h->Draw("E1 X0 same");
      if(leg) leg->AddEntry(h, lab[i], "p");
    }
    gPad->RedrawAxis();
  }

  g.at(0, 1)->cd(); leg->Draw();
  g.at(0, 0)->cd();
  g.text(0, 0, 0.13, "Muon-tagged #it{b} jets, anti-#it{k}_{T} #it{R} = 0.4 PF, |#it{#eta}^{jet}| < 1.6, #it{p}_{T}^{#mu} > 15 GeV", 0.044);
  g.text(0, 0, 0.21, "PYTHIA (pp), PYTHIA+HYDJET (PbPb)", 0.044);

  g.titles(cv, "Generator-level jet #it{p}_{T} (GeV)", "", 0.042, 0.03, 0.025);
  g.cmsLabel(cv, "Simulation Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.0);

  savePdfTight(cv, "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/jetEnergyResolution/JESJER_muTaggedB_PFJets_grid.pdf");
}
