// plotMuonTagFrequency_ppPbPb_PF.C  (2026-12-07)
//
// Muon-tag frequency f_tag of b jets versus generator-level jet pT, pp and the four PbPb classes
// superimposed (AN fig:tagFreq, user: "plots for the pp and PbPb tag frequency of equation 16 ...
// all the systems superimposed"). pp = h_muTagFrequency of the pp chain (tagged over all matched
// generator b jets of the pp response, correctMuonTagFrequency_caloJets_pp.C); PbPb = Eq. (16) of
// the AN, f_pp x eps_mu^MC(c) / eps_mu^MC(pp), exactly as the PbPb chain divides by it
// (muTagFreq_C<i> of bJetChain_PFJets_PbPb_dedicatedPurity<tag>.root). Error bars = the binomial
// error of f_pp (scaled with it in PbPb). Reported range only.
//
// Output: figures/bJetSpectra/muonTagFrequency_ppPbPb_PFJets<tag>.pdf
// Run from src/calculateBJetsPerZ/:  root -l -b -q plotMuonTagFrequency_ppPbPb_PF.C

#include "../../headers/plotting/plotStyle.h"

void plotMuonTagFrequency_ppPbPb_PF(TString tag = "_csvV2_2D7bins_nIterOpt", double xLo = 80., double xHi = 300.)
{
  initPlotStyle(); gStyle->SetOptStat(0);
  const TString base = "../../";
  TFile *fpp = TFile::Open(base + "rootFiles/CorrectedBJetSpectra/Data/bJetSpectrum_inclusive_PFJets_pp" + tag + ".root");
  TFile *fAA = TFile::Open(base + "rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity" + tag + ".root");
  if(!fpp || !fAA){ printf("ERROR: input missing\n"); return; }

  const int nP = 5;
  const char *lab[nP] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const char *key[nP] = {"h_muTagFrequency", "muTagFreq_C4", "muTagFreq_C3", "muTagFreq_C2", "muTagFreq_C1"};   // peripheral to central
  const char *hex[nP] = {"#000000", "#0072B2", "#009E73", "#E69F00", "#D55E00"};   // as the JES / JER overlays
  const int   mk[nP]  = {markOpenSquare, markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle};
  const double sz[nP] = {1.7, 1.6, 1.5, 2.1, 1.7};

  TH1D *h[nP]; double yMax = 0.;
  for(int i = 0; i < nP; i++){
    TH1D *g = (TH1D*) (i == 0 ? fpp : fAA)->Get(key[i]);
    if(!g){ printf("ERROR: %s missing\n", key[i]); return; }
    h[i] = (TH1D*) g->Clone(Form("tf_%d", i)); h[i]->SetDirectory(nullptr);
    printf("%-12s", lab[i]);
    for(int b = 1; b <= h[i]->GetNbinsX(); b++){
      const double lo = h[i]->GetBinLowEdge(b), hi = lo + h[i]->GetBinWidth(b);
      if(lo < xLo - 1e-6 || hi > xHi + 1e-6){ h[i]->SetBinContent(b, -999.); h[i]->SetBinError(b, 0.); continue; }
      yMax = TMath::Max(yMax, h[i]->GetBinContent(b) + h[i]->GetBinError(b));
      printf("  %3.0f-%3.0f %.4f", lo, hi, h[i]->GetBinContent(b));
    }
    printf("\n");
    styleH(h[i], hex[i], mk[i], sz[i]); h[i]->SetLineWidth(2);
  }

  TCanvas *c = new TCanvas("cTF", "", 800, 700);
  c->SetLeftMargin(0.15); c->SetBottomMargin(0.13); c->SetRightMargin(0.04); c->SetTopMargin(0.07);
  TH1F *fr = c->DrawFrame(xLo, 0., xHi, 1.45*yMax);
  fr->GetXaxis()->SetTitle("gen #it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("muon-tag frequency #it{f}_{tag}");
  fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
  fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042);
  fr->GetXaxis()->SetTitleOffset(1.15); fr->GetYaxis()->SetTitleOffset(1.4);
  for(int i = nP - 1; i >= 0; i--) h[i]->Draw("E1 X0 same");
  for(int i = 0; i < nP; i++) h[i]->SetLineWidth(2);

  TLegend *lg = makeLegend(0.56, 0.17, 0.94, 0.45, 0.038);   // lower right: f_tag rises with pT
  for(int i = 0; i < nP; i++) lg->AddEntry(h[i], lab[i], "lp");
  lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42);
  la.SetTextSize(0.050); la.SetTextFont(62); la.DrawLatex(0.15, 0.945, "CMS");
  la.SetTextFont(52); la.SetTextSize(0.040); la.DrawLatex(0.255, 0.945, "Simulation Internal");
  la.SetTextFont(42); la.SetTextAlign(31); la.DrawLatex(0.96, 0.945, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  la.SetTextAlign(11); la.SetTextSize(0.036);
  la.DrawLatex(0.19, 0.86, "muon-tagged #it{b} jets, PYTHIA (pp)");
  la.DrawLatex(0.19, 0.79, "#it{f}_{tag}^{PbPb} = #it{f}_{tag}^{pp} #times #frac{#varepsilon_{#mu}^{PbPb}}{#varepsilon_{#mu}^{pp}}");

  gSystem->mkdir(base + "figures/bJetSpectra", true);
  savePdfTight(c, base + "figures/bJetSpectra/muonTagFrequency_ppPbPb_PFJets" + tag + ".pdf");
}
