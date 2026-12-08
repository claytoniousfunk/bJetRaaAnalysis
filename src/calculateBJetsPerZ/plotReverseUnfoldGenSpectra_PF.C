// Gen-level PbPb b-jet spectra from the "reverse unfolding", PF (2026-10-09):
// per class, the unfolded muon-tagged b-jet counts (dN/dpT, before the muon
// efficiency / tag-frequency / N_Z factors) from
//   rescan    the event-weighted PYTHIA+HYDJET response's gen side, rescaled so its
//             reco matches the data (bJetPt_scanWeighted_<cls>)
//   offline   the offline reco-column reweighting, w(r) = power-law fit (bJetPt_reverse_<cls>)
//   Bayes     the nominal chain (bJetPt_unf_<cls>: Bayes, data-driven prior)
//   MC gen    the response's own gen projection (resp_<cls>), SHAPE only:
//             normalized to Bayes over 80-300 GeV
// with each over Bayes below.
// Inputs: rootFiles/BJetPerZ_PFJets/reverseUnfold_PFJets_PbPb.root (run
// reverseUnfoldReweight_PF_PbPb.C("pow",false,<rescan>) after the chain) and the chain output.
// Output: figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/genSpectra_reverseVsBayes.pdf
// Usage, from src/calculateBJetsPerZ/:  root -l -b -q plotReverseUnfoldGenSpectra_PF.C
#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/ratioPanel.h"

void plotReverseUnfoldGenSpectra_PF(){
  initPlotStyle();
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fR = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/reverseUnfold_PFJets_PbPb.root", base));
  TFile *fC = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity.root", base));
  if(!fR || !fC){ printf("ERROR: inputs\n"); return; }
  const char *cls[4] = {"C1", "C2", "C3", "C4"}, *lab[4] = {"PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const double xLo = 80., xHi = 300.;
  TCanvas *cv = new TCanvas("cg", "", 2*560, 2*560); cv->Divide(2, 2, 0.001, 0.001);
  printf("gen b-jet counts / Bayes\n  cls  method    ");
  for(double e : {80., 100., 120., 150., 200.}) printf("  %3.0f+", e); printf("\n");
  for(int c = 0; c < 4; c++){
    TH1D *hS = (TH1D*) fR->Get(Form("bJetPt_scanWeighted_%s", cls[c])), *hO = (TH1D*) fR->Get(Form("bJetPt_reverse_%s", cls[c]));
    TH1D *hB = (TH1D*) fC->Get(Form("bJetPt_unf_%s", cls[c])); TH2D *R = (TH2D*) fC->Get(Form("resp_%s", cls[c]));
    if(!hS || !hO || !hB || !R){ printf("ERROR: %s histograms missing\n", cls[c]); return; }
    // MC gen on the analysis bins (by bin centre), shape normalized to Bayes over 80-300
    TH1D *g = R->ProjectionY(Form("g%d", c), 0, R->GetNbinsX() + 1); TH1D *hM = (TH1D*) hB->Clone(Form("mc%d", c)); hM->Reset();
    for(int i = 1; i <= g->GetNbinsX(); i++){ int b = hM->FindBin(g->GetBinCenter(i)); if(b >= 1 && b <= hM->GetNbinsX()){ hM->SetBinContent(b, hM->GetBinContent(b) + g->GetBinContent(i)); hM->SetBinError(b, std::hypot(hM->GetBinError(b), g->GetBinError(i))); } }
    const int b1 = hB->FindBin(xLo + 1e-6), b2 = hB->FindBin(xHi - 1e-6);
    hM->Scale(hB->Integral(b1, b2)/hM->Integral(b1, b2));
    TH1D *h[4] = {(TH1D*) hB->Clone(Form("B%d", c)), (TH1D*) hS->Clone(Form("S%d", c)), (TH1D*) hO->Clone(Form("O%d", c)), hM};
    const char *nm[4] = {"Bayes (nominal)", "reverse, event-weighted rescan", "reverse, offline reweight", "PYTHIA+HYDJET gen (shape)"};
    const char *hx[4] = {hexData, okabeHex[6], okabeHex[1], okabeHex[5]};
    const int mk[4] = {markFilledCircle, markFilledSquare, markOpenDiamond, markOpenCircle};
    TH1D *r[4];
    for(int k = 0; k < 4; k++){ h[k]->SetDirectory(nullptr); r[k] = makeRatio(h[k], hB, Form("r%d%d", c, k)); h[k]->Scale(1., "width"); }
    printf("  %s ", cls[c]); for(int k = 1; k < 4; k++){ printf("%s%-9.9s", k > 1 ? "\n      " : "", nm[k] + (k == 3 ? 0 : 9)); for(int b = b1; b <= b2; b++) printf("  %.2f", r[k]->GetBinContent(b)); } printf("\n");
    cv->cd(c + 1); TPad *top, *bot; splitPads(top, bot);
    top->cd(); top->SetLogy();
    double ymax = 0., ymin = 1e30; for(int k = 0; k < 4; k++) for(int b = b1; b <= b2; b++){ ymax = std::max(ymax, h[k]->GetBinContent(b)); if(h[k]->GetBinContent(b) > 0) ymin = std::min(ymin, h[k]->GetBinContent(b)); }
    TH1F *fr = top->DrawFrame(xLo, 0.3*ymin, xHi, 5.*ymax); fr->GetYaxis()->SetTitle("unfolded b jets, dN/d#it{p}_{T} [GeV^{-1}]"); fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitleSize(0.05);
    TLegend *lg = c == 0 ? makeLegend(0.30, 0.62, 0.97, 0.91, 0.040) : nullptr;
    styleLine(h[3], hx[3], 2); h[3]->Draw("hist same");   // MC gen shape as a line
    for(int k = 2; k >= 0; k--){ styleH(h[k], hx[k], mk[k], mk[k] == markOpenDiamond ? 1.6 : 1.1); h[k]->Draw("E1 X0 same"); }
    if(lg){ for(int k = 0; k < 4; k++) lg->AddEntry(h[k], nm[k], k == 3 ? "l" : "pe"); lg->Draw(); }
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.05); la.DrawLatex(0.20, 0.10, lab[c]);
    bot->cd(); TH1F *fb = bot->DrawFrame(xLo, 0.5, xHi, 1.6);
    styleRatioAxes((TH1D*) fb, "gen #it{p}_{T}^{jet} [GeV]", "/ Bayes");
    unityLine(xLo, xHi)->Draw();
    styleLine(r[3], hx[3], 2); for(int b = 1; b <= r[3]->GetNbinsX(); b++) r[3]->SetBinError(b, 0.); r[3]->Draw("hist same");
    for(int k = 2; k >= 1; k--){ styleH(r[k], hx[k], mk[k], mk[k] == markOpenDiamond ? 1.6 : 1.1); r[k]->Draw("E1 X0 same"); }
  }
  savePdfTight(cv, Form("%s/figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/genSpectra_reverseVsBayes.pdf", base));
}
