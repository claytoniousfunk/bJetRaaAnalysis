// Combinatorial jet fraction of PbPb MinBias akCs4PF jets from the 2026-10-29
// forest-CS scans (copy of plotFakeJetFraction_PF.C with the new inputs).
//
//   fakes     mixed-event scan, h_csJetPt_JEC per 5% slice summed into the class,
//             over the class's h_vz: the exact akCs4PF emulation run on each mixed
//             event (doForestCSJets; forestCS_nMixedResamples passes, each weighted
//             1 / passes, so already per event). No random-cone map: the background
//             is the mixed event's own, subtracted as the forest does.
//   MinBias   same-event scan, h_csJetPt_JEC: the same emulation on the real events,
//             the like-for-like denominator. Not calo-matched.
//
// Compared with the estimate the chain uses: fakeJets.root (random-cone FastJet on
// mixed events), over the chain's calo-matched 2026-10-06 MinBias scan, and the new
// fakes over that same denominator.
//
// Errors are statistical from the histograms; the mixed passes share events, so the
// mixed-event error is approximate.
//
// Output: rootFiles/fakeJets/fakeJets_forestCS.root, h_fakeJets_C0..C4 per event
//         (not read by the chain)
//         figures/jetKinematics/fakeJets/fakeJetFraction_forestCS_PF.pdf
//         figures/jetKinematics/fakeJets/fakeJetFraction_forestCS_vsChain_PF.pdf
// Usage:  root -l -b -q plotFakeJetFraction_forestCS_PF.C   (from src/plots/jetPt/)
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

void plotFakeJetFraction_forestCS_PF(){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TString pre = Form("%s/rootFiles/scanningOuput/PbPb/", repo);
  TString a = "PbPb_MinBias_Part1_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_";
  TString b = "_pseudoJetCandPtMin-0.0_caloConstituents_bkgMapOverride_2026-10-29_forestCS_ultraFineCentBins.root";
  TFile *fMix = TFile::Open(pre + a + "mixedEventPFClustering_fastJetResamples-100" + b);
  TFile *fSame = TFile::Open(pre + a + "sameEventPFClustering" + b);
  TFile *fCM = TFile::Open(pre + "PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root");
  TFile *fOld = TFile::Open(Form("%s/rootFiles/fakeJets/fakeJets.root", repo));
  if(!fMix || !fSame || !fCM || !fOld){ printf("ERROR: an input did not open\n"); return; }
  initPlotStyle();

  TH1D *rNew[4], *rNewCM[4], *rOld[4];
  TFile *fo = TFile::Open(Form("%s/rootFiles/fakeJets/fakeJets_forestCS.root", repo), "RECREATE");
  { TH1D *h0 = nullptr, *v0 = nullptr; fMix->GetObject("h_csJetPt_JEC_C0", h0); fMix->GetObject("h_vz_C0", v0);
    if(!h0 || !v0){ printf("ERROR: C0 input missing\n"); return; }
    TH1D *o = (TH1D*) h0->Clone("h_fakeJets_C0"); o->Scale(1./v0->Integral()); fo->cd(); o->Write(); }
  printf("fraction (%%)  class     60-65 70-75 80-85 90-95 100-110 120-135 150-175\n");
  for(int c = 0; c < 4; c++){
    TH1D *fk = perEvent(fMix, "h_csJetPt_JEC", c, "mix"), *sm = perEvent(fSame, "h_csJetPt_JEC", c, "same"), *cm = perEvent(fCM, "h_inclRecoJetPt", c, "cm");
    TH1D *old = nullptr; fOld->GetObject(Form("h_fakeJets_C%d", c + 1), old);
    if(!fk || !sm || !cm || !old){ printf("ERROR: C%d input missing\n", c + 1); return; }
    fo->cd(); fk->Clone(Form("h_fakeJets_C%d", c + 1))->Write();
    rNew[c] = fracOf(fk, sm, Form("new%d", c)); rNewCM[c] = fracOf(fk, cm, Form("newCM%d", c)); rOld[c] = fracOf(old, cm, Form("old%d", c));
    const char *lab[3] = {"CS / same-event CS", "CS / calo-matched", "chain RC / calo-matched"};
    TH1D *rr[3] = {rNew[c], rNewCM[c], rOld[c]};
    for(int k = 0; k < 3; k++){
      printf("%-24s %-7s", lab[k], coarseLabel[c]);
      for(double x : {62., 72., 82., 92., 105., 125., 160.}) printf(" %6.2f", 100.*rr[k]->GetBinContent(rr[k]->FindBin(x)));
      printf("\n");
    }
  }
  fo->Close();

  const int order[4] = {3, 2, 1, 0};  // peripheral to central
  gSystem->mkdir(Form("%s/figures/jetKinematics/fakeJets", repo), true);

  // the new fraction, CMS style, one panel
  const int mark[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, 34};
  const int colIdx[4] = {0, 1, 2, 6};
  TCanvas *cv = new TCanvas("cvFakeCS", "", 600, 600);
  gPad->SetTicks(1, 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
  TH1F *fr = gPad->DrawFrame(60., 0., 200., 0.5);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); fr->GetYaxis()->SetTitle("combinatorial fraction of MinBias jets");
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); ax->SetTitleSize(0.050); ax->SetLabelSize(0.045); ax->SetNdivisions(505); }
  fr->GetXaxis()->SetTitleOffset(1.1); fr->GetYaxis()->SetTitleOffset(1.4);
  TLegend *lg = makeLegend(0.62, 0.52, 0.94, 0.76, 0.046);
  for(int p = 0; p < 4; p++){ const int c = order[p];
    styleH(rNew[c], okabeHex[colIdx[c]], mark[c], 1.3); rNew[c]->SetLineWidth(2); rNew[c]->Draw("E1 X0 same");
    lg->AddEntry(rNew[c], Form("PbPb %s", coarseLabel[c]), "pe");
  }
  lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.046); la.DrawLatex(0.15, 0.935, "CMS Internal");
  la.SetTextFont(42); la.SetTextSize(0.040); la.SetTextAlign(31); la.DrawLatex(0.96, 0.935, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  la.SetTextAlign(11);
  la.DrawLatex(0.19, 0.86, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
  la.DrawLatex(0.19, 0.80, "mixed-event estimate, forest CS emulation");
  savePdfTight(cv, Form("%s/figures/jetKinematics/fakeJets/fakeJetFraction_forestCS_PF.pdf", repo));
  delete cv;

  // AN figure (2026-11-05, user: the random-cone and same-event series removed; 2026-11-06, user:
  // the spectra in a panel above so it is clear the ratio is of jets per event): top row the
  // calo-matched MinBias jets and the forest-CS combinatorial estimate per event per GeV (log y),
  // bottom row their ratio (linear); peripheral to central, shared borders, CMS style
  TH1D *spMB[4], *spFk[4];
  for(int c = 0; c < 4; c++){
    TH1D *fk = perEvent(fMix, "h_csJetPt_JEC", c, Form("mixS%d", c)), *cm = perEvent(fCM, "h_inclRecoJetPt", c, Form("cmS%d", c));
    spFk[c] = (TH1D*) fk->Rebin(nFE, Form("spFk%d", c), fEdges); spMB[c] = (TH1D*) cm->Rebin(nFE, Form("spMB%d", c), fEdges);
    spFk[c]->SetDirectory(nullptr); spMB[c]->SetDirectory(nullptr); delete fk; delete cm;
    spFk[c]->Scale(1., "width"); spMB[c]->Scale(1., "width");   // after the ratio's counts, which rNewCM already holds
  }
  double yMax = 0., yMin = 1e30;
  for(int c = 0; c < 4; c++) for(int i = 1; i <= nFE; i++){
    yMax = TMath::Max(yMax, spMB[c]->GetBinContent(i));
    if(spFk[c]->GetBinContent(i) > 0.) yMin = TMath::Min(yMin, spFk[c]->GetBinContent(i));
  }
  printf("spectra range per event per GeV: %.3g .. %.3g\n", yMin, yMax);
  const double yLo = TMath::Power(10., TMath::Floor(TMath::Log10(yMin))), yHi = 20.*yMax;
  TCanvas *cc = new TCanvas("cvFakeCmp", "", 1800, 1050);
  GridPads g = makeGridPads(cc, 4, 2, 0.090, 0.012, 0.10, 0.065);
  TLegend *lgS = nullptr;
  for(int p = 0; p < 4; p++){ const int c = order[p];
    g.at(p, 0)->cd(); gPad->SetLogy();
    TH1F *f1 = gPad->DrawFrame(60., yLo, 200., yHi);
    g.styleFrame(f1, p, 0, 0.070);
    f1->GetYaxis()->SetLabelSize(p == 0 ? 0.070 : 0.);
    f1->GetYaxis()->ChangeLabel(1, -1, 0.);   // bottom decade against the ratio row's top
    styleH(spMB[c], hexData, markFilledCircle, 1.8); spMB[c]->SetLineWidth(3); spMB[c]->Draw("E1 X0 same");
    styleH(spFk[c], okabeHex[5], markFilledSquare, 1.8); spFk[c]->SetLineWidth(3); spFk[c]->Draw("E1 X0 same");
    g.text(p, 0, 0.12, Form("PbPb %s", coarseLabel[c]), 0.075);
    if(p == 3){   // 0-10%: the lower left is empty
      lgS = makeLegend(0.04, 0.04, 0.50, 0.24, 0.060*g.sizeScale()); lgS->SetMargin(0.15);
      lgS->AddEntry(spMB[c], "MinBias, calo-matched", "pe");
      lgS->AddEntry(spFk[c], "Combinatorial", "pe");
      lgS->Draw();
    }
    gPad->RedrawAxis();

    g.at(p, 1)->cd();
    TH1F *f2 = gPad->DrawFrame(60., 0., 200., 0.25);
    g.styleFrame(f2, p, 1, 0.070);
    f2->GetXaxis()->SetLabelSize(0.070*g.padW(0)/g.padW(p)); f2->GetXaxis()->SetNdivisions(504);
    TH1D *a0 = (TH1D*) rNewCM[c]->Clone(Form("a0%d", c));
    styleH(a0, hexData, markFilledCircle, 1.8); a0->SetLineWidth(3); a0->Draw("E1 X0 same");
    gPad->RedrawAxis();
  }
  g.at(1, 0)->cd(); g.text(1, 0, 0.24, "anti-#it{k}_{T} #it{R} = 0.4, |#it{#eta}^{jet}| < 1.6", 0.060);
  cc->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextAlign(21);
    t.SetTextSize(0.040); t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.012, "#it{p}_{T}^{jet} (GeV)");
    const double ih = (1. - g.bm - g.tm)/2.;
    t.SetTextAngle(90); t.SetTextSize(0.032);
    t.DrawLatex(0.026, g.bm + 1.5*ih, "#it{N}_{evt}^{-1} d#it{N}_{jet}/d#it{p}_{T} (GeV^{-1})");
    t.DrawLatex(0.026, g.bm + 0.5*ih, "Combinatorial / MinBias"); }
  g.cmsLabel(cc, "Internal", "PbPb #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.15);
  savePdfTight(cc, Form("%s/figures/jetKinematics/fakeJets/fakeJetFraction_forestCS_vsChain_PF.pdf", repo));
}
