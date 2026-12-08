// PF-candidate fake-jet fraction, the PF counterpart of plotTowerPUSubFakeJets.C.
//
// Fake estimate exactly as the PF chain builds it (makeFakeJetFile.C): the
// mixed-event FastJet PF jets with the random-cone UE subtracted per jet and
// JEC applied, h_fastJetPt_PF_JEC_bkgSub_RC, per event (one clustering per
// event in this scan generation). Denominator: h_inclRecoJetPt of the SAME
// mixed-event scan -- the forest akCs4PF jets of the real MinBias events, same
// weights, so the fraction needs no normalisation.
//
// The same artifact as the towers, smaller. Any mixing that copies objects out
// of real events also copies the pieces of their real jets, and a single
// high-pT PF candidate clusters into a "jet" on its own. A PF candidate carries
// a smaller share of its jet than a calo tower does (one particle against
// everything in a 0.087 x 0.087 cell), and on a ~pT^-5 spectrum that cuts the
// artifact by a large factor -- but it does not remove it. Where combinatorial
// background cannot make a jet (peripheral, high pT), whatever is left is that
// artifact. The tower curve is overlaid in the overview for comparison.
//
// Figures (figures/jetKinematics/fakeJets/):
//   PF_fakeJets_<class>.pdf        spectra per event + fraction, per class
//   fakeJetFraction_PFvsTowers.pdf  fraction, PF vs towers, four classes
//
// Usage: root -l -b -q 'plotPFFakeJetFraction.C'
// Run from: src/plots/jetPt/fakeJets/

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TSystem.h"
#include "../../../../headers/plotting/plotStyle.h"
#include "../../../../headers/plotting/coarseCent.h"
#include "../../../../headers/plotting/ratioPanel.h"

namespace {

const char *repo   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/";
const char *outDir = "../../../../figures/jetKinematics/fakeJets/";
const double e[]   = {40, 45, 50, 60, 70, 80, 100, 120, 150, 200, 300};
const int    ne    = sizeof(e)/sizeof(double) - 1;

// fake fraction (counts) for one class; nullptr if anything is missing
TH1D* fraction(TFile *f, const char *fakeBase, int ci, const char *name, TH1D **fkOut = nullptr, TH1D **rlOut = nullptr)
{
  TH1D *fk0 = coarseSum1(f, fakeBase, ci, Form("%s_fk0", name));
  TH1D *rl0 = coarseSum1(f, "h_inclRecoJetPt", ci, Form("%s_rl0", name));
  if(!fk0 || !rl0) return nullptr;
  TH1D *fk = rebinTo(fk0, ne, e, Form("%s_fk", name));
  TH1D *rl = rebinTo(rl0, ne, e, Form("%s_rl", name));
  delete fk0; delete rl0;
  TH1D *fr = makeRatio(fk, rl, name, RatioErr::kBoth);
  if(fkOut) *fkOut = fk; else delete fk;
  if(rlOut) *rlOut = rl; else delete rl;
  return fr;
}

} // namespace

void plotPFFakeJetFraction(
  const char *pfPath    = "PbPb_MinBias_Part1_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_mixedEventPFClustering_pseudoJetCandPtMin-0.0_2026-8-11_ultraFineCentBins.root",
  const char *towerPath = "PbPb_MinBias_Part1_caloJets_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_mixedEventPFClustering_fastJetResamples-100_pseudoJetCandPtMin-0.0_towers_etMin-0.30_etaCluster-3.0_towerPUSubVeto_bkgMapOverride_2026-10-3_ultraFineCentBins.root")
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);
  TFile *fp = TFile::Open(Form("%s%s", repo, pfPath));
  TFile *ft = TFile::Open(Form("%s%s", repo, towerPath));
  if(!fp || fp->IsZombie() || !ft || ft->IsZombie()){ printf("ERROR: input did not open\n"); return; }

  TH1D *frP[NCoarse] = {nullptr}, *frT[NCoarse] = {nullptr};
  printf("\n  fake fraction, PF (mixed RC-sub JEC / akCs4PF), corrected pT\n");
  for(int ci = 0; ci < NCoarse; ci++){
    TH1D *fk = nullptr, *rl = nullptr;
    frP[ci] = fraction(fp, "h_fastJetPt_PF_JEC_bkgSub_RC", ci, Form("frP_%d", ci), &fk, &rl);
    frT[ci] = fraction(ft, "h_fastJetPt_towerPUSub_JEC",   ci, Form("frT_%d", ci));
    if(!frP[ci]){ printf("  ERROR: PF inputs missing for %s\n", coarseLabel[ci]); continue; }
    printf("  %-7s", coarseLabel[ci]);
    for(int b = 1; b <= ne; b++)
      if(frP[ci]->GetBinContent(b) > kAbsent) printf(" %3.0f:%.3f", e[b-1], frP[ci]->GetBinContent(b));
    printf("\n");

    // ---- per-class figure, same layout as towerPUSub_fakeJets_<class> ----
    const double nEvt = coarseEvents(fp, ci);
    for(TH1D *h : {fk, rl}){ h->Scale(1./nEvt); h->Scale(1., "width"); }
    TCanvas *c = new TCanvas(Form("c_pf_%d", ci), "", 700, 800);
    TPad *top, *bot;
    splitPads(top, bot);
    top->cd(); top->SetLogy();   // falls ~5 decades; zero bins simply absent
    styleH(rl, hexData, markFilledCircle, 1.0);
    styleH(fk, hexMixed, markOpenSquare, 1.0);
    rl->SetTitle(""); rl->GetXaxis()->SetLabelSize(0.);
    rl->GetYaxis()->SetTitle("1/N_{evt} dN/d#it{p}_{T} [GeV^{-1}]");
    rl->GetYaxis()->SetTitleSize(0.055); rl->GetYaxis()->SetLabelSize(0.045);
    rl->GetYaxis()->SetTitleOffset(1.35);
    double mn = 1e30;
    for(TH1D *h : {fk, rl}) for(int b = 1; b <= h->GetNbinsX(); b++)
      if(h->GetBinContent(b) > 0.) mn = TMath::Min(mn, h->GetBinContent(b));
    rl->SetMaximum(TMath::Max(rl->GetMaximum(), fk->GetMaximum()) * 50.);
    rl->SetMinimum(mn * 0.3);
    rl->Draw("E"); fk->Draw("E SAME");
    TLegend *lg = makeLegend(0.38, 0.62, 0.92, 0.76, 0.042);
    lg->AddEntry(rl, "forest akCs4PF (real events)", "pl");
    lg->AddEntry(fk, "mixed events, PF, random-cone sub", "pl");
    lg->Draw();
    TLatex l; l.SetNDC(); l.SetTextSize(0.047);
    l.DrawLatex(0.21, 0.86, Form("PbPb %s", coarseLabel[ci]));

    bot->cd();
    TH1D *fr = (TH1D*) frP[ci]->Clone(Form("frPdraw_%d", ci));
    styleH(fr, hexMixed, markOpenSquare, 1.0);
    styleRatioAxes(fr, "corrected #it{p}_{T} [GeV]", "fake fraction");
    fr->SetMinimum(0.);
    fr->SetMaximum(1.1 * ratioMax(fr, rl, e[0], e[ne], 0.1, 0.));
    fr->Draw("E");
    savePdfTight(c, Form("%sPF_fakeJets_%s.pdf", outDir, coarseTag[ci]));
  }

  // ---- overview: fraction, PF vs towers ----
  TCanvas *co = new TCanvas("co", "", 1100, 900);
  co->Divide(2, 2, 0.001, 0.001);
  for(int ci = 0; ci < NCoarse; ci++){
    if(!frP[ci] || !frT[ci]) continue;
    co->cd(ci + 1);
    gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.04);
    styleH(frT[ci], hexMixed, markOpenSquare, 1.0);
    styleH(frP[ci], hexSame,  markFilledCircle, 1.0);
    frT[ci]->SetTitle("");
    frT[ci]->GetXaxis()->SetTitle("corrected #it{p}_{T} [GeV]");
    frT[ci]->GetYaxis()->SetTitle("mixed-event jets / real jets");
    frT[ci]->GetXaxis()->SetTitleSize(0.05); frT[ci]->GetYaxis()->SetTitleSize(0.05);
    frT[ci]->GetXaxis()->SetLabelSize(0.045); frT[ci]->GetYaxis()->SetLabelSize(0.045);
    frT[ci]->GetYaxis()->SetTitleOffset(1.4);
    // fixed 0-0.3 so the classes read against each other; the 0-10% low-pT
    // points above it are the genuine combinatorial rise, printed above
    frT[ci]->SetMinimum(0.); frT[ci]->SetMaximum(0.3);
    frT[ci]->Draw("E"); frP[ci]->Draw("E SAME");
    TLatex l; l.SetNDC(); l.SetTextSize(0.055);
    l.DrawLatex(0.60, 0.87, coarseLabel[ci]);
    if(ci == 0){
      TLegend *lg = makeLegend(0.35, 0.62, 0.95, 0.80, 0.045);
      lg->AddEntry(frT[ci], "towers, tower-level PU sub", "pl");
      lg->AddEntry(frP[ci], "PF, random-cone sub", "pl");
      lg->Draw();
    }
  }
  savePdfTight(co, Form("%sfakeJetFraction_PFvsTowers.pdf", outDir));
  printf("\n  figures in %s\n", outDir);
}
