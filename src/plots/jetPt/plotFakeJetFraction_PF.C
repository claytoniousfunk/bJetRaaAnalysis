// Combinatorial ("fake") jet fraction of the PbPb MinBias jet spectrum vs jet
// pT, per coarse class, CMS publication style, for talks (2026-10-09).
//
// Exactly what calculateJetsPerZ.cc subtracts in its MBcaloMatched mode:
//   MinBias  the calo-matched 2026-10-06 MinBias scan, h_inclRecoJetPt per
//            5% slice summed into the coarse class (coarseSum1), divided by
//            the class's event count (h_vz integral)   -> jets per event per 5 GeV bin
//   fakes    rootFiles/fakeJets/fakeJets.root, h_fakeJets_C<n>: FastJet anti-kT
//            on mixed-event PF candidates, JEC, background-subtracted with the
//            random-cone method, already per event and on the same 5 GeV bins
// fraction = fakes / MinBias, both rebinned to 5 GeV below 100 GeV and
// coarser above (the mixed-event estimate is sparse there), drawn 60-200 GeV
// with the statistical error of both. Points are placed at the bin centre.
//
// leakSub (2026-10-13): read fakeJets_leakSub.root instead, the estimate with its
// real-jet leading-fragment leakage removed (makeFakeJetFile_leakSub.C: the flat
// 3% plateau of fake / MinBias at every pT and centrality), output _leakSub.
// Usage: root -l -b -q plotFakeJetFraction_PF.C          (from src/plots/jetPt/)
//        root -l -b -q 'plotFakeJetFraction_PF.C(true)'   leak-corrected estimate
// Output: figures/jetKinematics/fakeJets/fakeJetFraction_PF_MBcaloMatched[_leakSub].pdf
#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/plotting/plotStyle.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include "TColor.h"

void plotFakeJetFraction_PF(bool leakSub = false){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const char *mbPath = "rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
  const char *fakePath = leakSub ? "rootFiles/fakeJets/fakeJets_leakSub.root" : "rootFiles/fakeJets/fakeJets.root";
  const double ptMin = 60., ptMax = 200., yMax = 0.5;
  TFile *fm = TFile::Open(Form("%s/%s", repo, mbPath)), *ff = TFile::Open(Form("%s/%s", repo, fakePath));
  if(!fm || !ff){ printf("ERROR: an input did not open\n"); return; }

  initPlotStyle();
  const int mark[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, 34};   // 34 = filled cross
  const int colIdx[4] = {0, 1, 2, 6};   // Okabe-Ito: vermilion-free ordering as plotStyle's okabeHex
  TCanvas *cv = new TCanvas("cvFake", "", 600, 600);
  gPad->SetTicks(1, 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
  TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, yMax);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); fr->GetYaxis()->SetTitle("combinatorial fraction of MinBias jets");
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); ax->SetTitleSize(0.050); ax->SetLabelSize(0.045); ax->SetNdivisions(505); }
  fr->GetXaxis()->SetTitleOffset(1.1); fr->GetYaxis()->SetTitleOffset(1.4);
  TLegend *lg = makeLegend(0.62, 0.52, 0.94, 0.76, 0.046);
  printf("fake fraction (%%):  class    80-85  100-105  120-125  150-155\n");
  for(int c = 0; c < 4; c++){
    TH1D *mb = coarseSum1(fm, "h_inclRecoJetPt", c, "fakeFrac");
    TH1D *vz = coarseSum1(fm, "h_vz", c, "fakeFracVz");
    TH1D *fk = nullptr; ff->GetObject(Form("h_fakeJets_C%d", c+1), fk);
    if(!mb || !vz || !fk){ printf("ERROR: C%d input missing\n", c+1); return; }
    mb = (TH1D*) mb->Clone(Form("mb_%d", c)); mb->SetDirectory(nullptr); mb->Scale(1./vz->Integral());
    // coarser bins above 100 GeV: the mixed-event estimate has few entries there
    const double edges[] = {60, 65, 70, 75, 80, 85, 90, 95, 100, 110, 120, 135, 150, 175, 200};
    const int nE = sizeof(edges)/sizeof(edges[0]) - 1;
    TH1D *fkR = (TH1D*) fk->Rebin(nE, Form("fkR_%d", c), edges); fkR->SetDirectory(nullptr);
    TH1D *mbR = (TH1D*) mb->Rebin(nE, Form("mbR_%d", c), edges); mbR->SetDirectory(nullptr);
    TH1D *r = (TH1D*) fkR->Clone(Form("frac_%d", c)); r->SetDirectory(nullptr);
    r->Divide(fkR, mbR);
    for(int i = 1; i <= r->GetNbinsX(); i++) if(r->GetBinLowEdge(i) < ptMin - 1e-6 || r->GetBinLowEdge(i) + r->GetBinWidth(i) > ptMax + 1e-6){ r->SetBinContent(i, -999.); r->SetBinError(i, 0.); }
    styleH(r, okabeHex[colIdx[c]], mark[c], 1.2); r->Draw("E1 X0 same");
    lg->AddEntry(r, Form("PbPb %s", coarseLabel[c]), "pe");
    printf("                    %-7s", coarseLabel[c]); for(double x : {82., 102., 122., 152.}) printf("  %6.1f", 100.*r->GetBinContent(r->FindBin(x))); printf("\n");
  }
  lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.046); la.DrawLatex(0.15, 0.935, "CMS Internal");
  la.SetTextFont(42); la.SetTextSize(0.040); la.SetTextAlign(31); la.DrawLatex(0.96, 0.935, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  la.SetTextAlign(11); la.SetTextSize(0.040);
  la.DrawLatex(0.19, 0.86, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
  la.DrawLatex(0.19, 0.80, "mixed-event estimate");
  if(leakSub){ la.DrawLatex(0.19, 0.80 - 0.055, "3% real-jet leakage removed"); }
  gSystem->mkdir(Form("%s/figures/jetKinematics/fakeJets", repo), true);
  savePdfTight(cv, Form("%s/figures/jetKinematics/fakeJets/fakeJetFraction_PF_MBcaloMatched%s.pdf", repo, leakSub ? "_leakSub" : ""));
  delete cv;
}
