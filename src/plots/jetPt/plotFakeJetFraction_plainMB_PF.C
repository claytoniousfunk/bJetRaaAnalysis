// The PbPb combinatorial-jet FRACTION of the inclusive chain (nominal since 2026-12-10, user): f = forest-CS
// mixed-event estimate / ALL plain-PF MinBias jets (2026-10-05 scan, no calo match), per MinBias event of the
// class; the chain scales the calo-matched MinBias spectrum by 1 - f (inclusiveJetsPerZSys_PF.C, applyFakeFrac).
// Copy of the AN figure of plotFakeJetFraction_forestCS_PF.C: top row the plain-PF and calo-matched MinBias jets
// and the combinatorial estimate per event per GeV (log y), bottom row f. Writes no root file.
//
// Output: figures/jetKinematics/fakeJets/fakeJetFraction_plainMB_PF.pdf (AN fig:fakeJetSubtraction)
// Usage:  root -l -b -q plotFakeJetFraction_plainMB_PF.C   (from src/plots/jetPt/)
#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TMath.h"

const double fEdges[] = {60, 65, 70, 75, 80, 85, 90, 95, 100, 110, 120, 135, 150, 175, 200};
const int nFE = sizeof(fEdges)/sizeof(fEdges[0]) - 1;

// per-event spectrum of coarse class c
TH1D *perEvent(TFile *f, const char *base, int c, const char *tag)
{
  TH1D *h = coarseSum1(f, base, c, tag); const double nev = coarseEvents(f, c, "h_vz");
  if(!h || nev <= 0.){ printf("ERROR: %s class %d\n", base, c); return nullptr; }
  h = (TH1D*) h->Clone(Form("pe_%s_%d", tag, c)); h->SetDirectory(nullptr); h->Scale(1./nev);
  return h;
}
TH1D *fracOf(TH1D *num, TH1D *den, const char *tag)
{
  TH1D *n = (TH1D*) num->Rebin(nFE, Form("n_%s", tag), fEdges), *d = (TH1D*) den->Rebin(nFE, Form("d_%s", tag), fEdges);
  n->SetDirectory(nullptr); d->SetDirectory(nullptr);
  n->Divide(n, d); delete d;
  return n;
}

void plotFakeJetFraction_plainMB_PF(){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TString pre = Form("%s/rootFiles/scanningOuput/PbPb/", repo);
  TString a = "PbPb_MinBias_Part1_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_";
  TString b = "_pseudoJetCandPtMin-0.0_caloConstituents_bkgMapOverride_2026-10-29_forestCS_ultraFineCentBins.root";
  TFile *fMix = TFile::Open(pre + a + "mixedEventPFClustering_fastJetResamples-100" + b);
  TFile *fCM = TFile::Open(pre + "PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root");
  TFile *fPl = TFile::Open(pre + "PbPb_MinBias_Part1_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-5_ultraFineCentBins.root");
  if(!fMix || !fCM || !fPl){ printf("ERROR: an input did not open\n"); return; }
  initPlotStyle();
  const int order[4] = {3, 2, 1, 0};  // peripheral to central
  gSystem->mkdir(Form("%s/figures/jetKinematics/fakeJets", repo), true);
  TH1D *spMB[4], *spCM[4], *spFk[4], *rF[4];
  printf("fake / all plain-PF MinBias (%%)  60-65 70-75 80-85 90-95 100-110 120-135 150-175\n");
  for(int c = 0; c < 4; c++){
    TH1D *fk = perEvent(fMix, "h_csJetPt_JEC", c, Form("mixS%d", c)), *pl = perEvent(fPl, "h_inclRecoJetPt", c, Form("plS%d", c)),
         *cm = perEvent(fCM, "h_inclRecoJetPt", c, Form("cmS%d", c));
    if(!fk || !pl || !cm) return;
    rF[c] = fracOf(fk, pl, Form("frac%d", c));
    printf("  %-7s", coarseLabel[c]); for(double x : {62., 72., 82., 92., 105., 125., 160.}) printf(" %6.2f", 100.*rF[c]->GetBinContent(rF[c]->FindBin(x))); printf("\n");
    spFk[c] = (TH1D*) fk->Rebin(nFE, Form("spFk%d", c), fEdges); spMB[c] = (TH1D*) pl->Rebin(nFE, Form("spPl%d", c), fEdges); spCM[c] = (TH1D*) cm->Rebin(nFE, Form("spCM%d", c), fEdges);
    for(TH1D *h : {spFk[c], spMB[c], spCM[c]}){ h->SetDirectory(nullptr); h->Scale(1., "width"); }   // after the fraction's counts
    delete fk; delete pl; delete cm;
  }
  double yMax = 0., yMin = 1e30;
  for(int c = 0; c < 4; c++) for(int i = 1; i <= nFE; i++){
    yMax = TMath::Max(yMax, spMB[c]->GetBinContent(i));
    if(spFk[c]->GetBinContent(i) > 0.) yMin = TMath::Min(yMin, spFk[c]->GetBinContent(i));
  }
  const double yLo = TMath::Power(10., TMath::Floor(TMath::Log10(yMin))), yHi = 20.*yMax;
  TCanvas *cc = new TCanvas("cvFakePl", "", 1800, 1050);
  GridPads g = makeGridPads(cc, 4, 2, 0.090, 0.012, 0.10, 0.065);
  for(int p = 0; p < 4; p++){ const int c = order[p];
    g.at(p, 0)->cd(); gPad->SetLogy();
    TH1F *f1 = gPad->DrawFrame(60., yLo, 200., yHi);
    g.styleFrame(f1, p, 0, 0.070);
    f1->GetYaxis()->SetLabelSize(p == 0 ? 0.070 : 0.);
    f1->GetYaxis()->ChangeLabel(1, -1, 0.);
    styleH(spMB[c], hexData, markFilledCircle, 1.8); spMB[c]->SetLineWidth(3); spMB[c]->Draw("E1 X0 same");
    styleH(spCM[c], okabeHex[0], markOpenCircle, 1.8); spCM[c]->SetLineWidth(3); spCM[c]->Draw("E1 X0 same");
    styleH(spFk[c], okabeHex[5], markFilledSquare, 1.8); spFk[c]->SetLineWidth(3); spFk[c]->Draw("E1 X0 same");
    g.text(p, 0, 0.12, Form("PbPb %s", coarseLabel[c]), 0.075);
    if(p == 3){
      TLegend *lgS = makeLegend(0.04, 0.04, 0.55, 0.30, 0.060*g.sizeScale()); lgS->SetMargin(0.15);
      lgS->AddEntry(spMB[c], "MinBias, all jets", "pe");
      lgS->AddEntry(spCM[c], "MinBias, calo-matched", "pe");
      lgS->AddEntry(spFk[c], "Combinatorial", "pe");
      lgS->Draw();
    }
    gPad->RedrawAxis();
    g.at(p, 1)->cd();
    TH1F *f2 = gPad->DrawFrame(60., 0., 200., 0.12);
    g.styleFrame(f2, p, 1, 0.070);
    f2->GetXaxis()->SetLabelSize(0.070*g.padW(0)/g.padW(p)); f2->GetXaxis()->SetNdivisions(504);
    styleH(rF[c], hexData, markFilledCircle, 1.8); rF[c]->SetLineWidth(3); rF[c]->Draw("E1 X0 same");
    gPad->RedrawAxis();
  }
  g.at(1, 0)->cd(); g.text(1, 0, 0.24, "anti-#it{k}_{T} #it{R} = 0.4, |#it{#eta}^{jet}| < 1.6", 0.060);
  cc->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextAlign(21);
    t.SetTextSize(0.040); t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.012, "#it{p}_{T}^{jet} (GeV)");
    const double ih = (1. - g.bm - g.tm)/2.;
    t.SetTextAngle(90); t.SetTextSize(0.032);
    t.DrawLatex(0.026, g.bm + 1.5*ih, "#it{N}_{evt}^{-1} d#it{N}_{jet}/d#it{p}_{T} (GeV^{-1})");
    t.DrawLatex(0.026, g.bm + 0.5*ih, "Combinatorial / all MinBias"); }
  g.cmsLabel(cc, "Internal", "PbPb #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.15);
  savePdfTight(cc, Form("%s/figures/jetKinematics/fakeJets/fakeJetFraction_plainMB_PF.pdf", repo));
}
