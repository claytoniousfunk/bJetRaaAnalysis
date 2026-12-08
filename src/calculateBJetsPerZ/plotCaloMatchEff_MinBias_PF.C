// Calo-match requirement (requireCaloJetMatch: an akPu4Calo jet within dR < 0.2
// of the PF jet) on the sample where the analysis applies it, the PbPb
// MinBias inclusive jets, per coarse class in one 1 x 4 shared-border row,
// peripheral to central, CMS style (AN figure, 2026-11-03).
//
//   data   fraction of plain-PF MinBias jets that survive the match, per reco
//          PF jet pT: calo-matched / plain-PF jets per event, MinBias Part1
//          2026-10-06 calo-matched vs 2026-10-05 plain (same forest and
//          options; event counts differ by 0.13%, hence per event). Genuine-jet
//          efficiency times combinatorial-jet rejection; binomial errors.
//   MC     PYTHIA+HYDJET genuine (gen-matched) jets, h_eff_incl_C<c> of
//          measureCaloMatchEff.C (calo-matched / plain response, normalized over
//          150-300 GeV); run that macro first.
// The difference between the two at low pT is the combinatorial-jet rejection.
//
// The other two panels of the old caloMatchEff.pdf (muon-tagged b jets in MC
// and in data) stay in measureCaloMatchEff.C: the analysis does not apply the
// requirement to muon-tagged jets.
//
// Usage (from src/calculateBJetsPerZ/): root -l -b -q plotCaloMatchEff_MinBias_PF.C
// Writes figures/correctionFactors/caloMatchEff_MinBias_PF.pdf
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLine.h"
#include "TSystem.h"

namespace cmeMB {
const TString scan   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/";
const TString fMatch = scan + "PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
const TString fPlain = scan + "PbPb_MinBias_Part1_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-5_ultraFineCentBins.root";
const TString fMC    = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/correctionFactors/caloMatchEff.root";
const TString outFig = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/correctionFactors/caloMatchEff_MinBias_PF.pdf";
// every edge on a 5 GeV boundary of the scan histogram
const double edges[] = {40,45,50,55,60,65,70,75,80,85,90,95,100,110,120,130,140,150,175,200,250,300};
const int nEdges = sizeof(edges)/sizeof(double) - 1;
const double xLo = 40., xHi = 300.;
}
using namespace cmeMB;

void plotCaloMatchEff_MinBias_PF()
{
  initPlotStyle();
  TFile *M = TFile::Open(fMatch), *P = TFile::Open(fPlain), *E = TFile::Open(fMC);
  for(TFile *f : {M, P, E}) if(!f || f->IsZombie()){ printf("ERROR: cannot open an input\n"); return; }

  TCanvas *cv = new TCanvas("cv", "", 1800, 650);
  GridPads g = makeGridPads(cv, 4, 1, 0.07, 0.022, 0.16, 0.10);
  const int order[4] = {3, 2, 1, 0};   // coarse index: 50-80, 30-50, 10-30, 0-10%
  TH1D *dLeg = nullptr, *mLeg = nullptr;

  printf("fraction of plain-PF MinBias jets kept by the calo match (data) / P+H genuine-jet efficiency\n");
  for(int ix = 0; ix < 4; ix++){
    const int ci = order[ix];
    TH1D *m = coarseSum1(M, "h_inclRecoJetPt", ci, "mMB"), *p = coarseSum1(P, "h_inclRecoJetPt", ci, "pMB");
    const double nM = coarseEvents(M, ci), nP = coarseEvents(P, ci);
    TH1D *mr = rebinTo(m, nEdges, edges, Form("mr_%d", ci)), *pr = rebinTo(p, nEdges, edges, Form("pr_%d", ci));
    TH1D *d = (TH1D*) pr->Clone(Form("effData_%d", ci)); d->Reset();
    for(int i = 1; i <= nEdges; i++){
      const double np = pr->GetBinContent(i), nm = mr->GetBinContent(i);
      if(np <= 0.) continue;
      const double e = (nm/nM)/(np/nP);
      d->SetBinContent(i, e);
      d->SetBinError(i, sqrt(TMath::Max(e*(1. - e), 0.)/np + 1./np/np));   // binomial, floored for e -> 1
    }
    TH1D *mc5 = nullptr; E->GetObject(Form("h_eff_incl_C%d", ci + 1), mc5);
    if(!mc5){ printf("ERROR: h_eff_incl_C%d missing; run measureCaloMatchEff.C\n", ci + 1); return; }
    // MC ratio stored in 5 GeV bins: inverse-variance mean onto the data binning
    TH1D *mc = (TH1D*) d->Clone(Form("effMC_%d", ci)); mc->Reset();
    for(int i = 1; i <= nEdges; i++){
      double sw = 0., swx = 0.;
      for(int b = mc5->FindBin(edges[i-1] + 1e-6); b <= mc5->FindBin(edges[i] - 1e-6); b++){
        const double e = mc5->GetBinError(b); if(e <= 0.) continue;
        sw += 1./(e*e); swx += mc5->GetBinContent(b)/(e*e);
      }
      if(sw > 0.){ mc->SetBinContent(i, swx/sw); mc->SetBinError(i, 1./sqrt(sw)); }
    }

    printf("  %-7s", coarseLabel[ci]);
    for(double lo : {50., 60., 70., 80., 100., 120., 150.}){
      int b = d->FindBin(lo + 1e-6), bm = mc->FindBin(lo + 1e-6);
      printf("  %3.0f: %.3f / %.3f", lo, d->GetBinContent(b), mc->GetBinContent(bm));
    }
    printf("\n");

    g.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(xLo, 0., xHi, 1.32);
    g.styleFrame(fr, ix, 0, 0.068);
    // ROOT sizes labels by the pad's smaller side, here its width: inner pads are
    // narrower than the first, so scale their x labels up to match
    fr->GetXaxis()->SetLabelSize(0.068*g.padW(0)/g.padW(ix));
    TLine *one = new TLine(xLo, 1., xHi, 1.);
    one->SetLineStyle(3); one->SetLineWidth(2); one->SetLineColor(kGray + 1); one->Draw();

    styleH(mc, hexMC, markOpenSquare, 1.6); mc->SetLineWidth(3);
    mc->Draw("E1 X0 same");
    styleH(d, hexData, markFilledCircle, 1.6); d->SetLineWidth(3);
    d->Draw("E1 X0 same");

    g.text(ix, 0, 0.10, Form("PbPb %s", coarseLabel[ci]), 0.072);
    gPad->RedrawAxis();
    if(ix == 0){ dLeg = d; mLeg = mc; }
  }

  g.at(0, 0)->cd();
  TLegend *leg = makeLegend(g.frameLeft(0) + 0.12, g.frameBottom(0) + 0.05, 0.99, g.frameBottom(0) + 0.30, 0.048*g.sizeScale());
  leg->AddEntry(dLeg, "Data", "pe");
  leg->AddEntry(mLeg, "PYTHIA+HYDJET", "pe");
  leg->Draw();

  g.titles(cv, "PF jet #it{p}_{T} (GeV)", "Calorimeter-matched fraction", 0.058, 0.020, 0.030);
  g.cmsLabel(cv, "Internal", "anti-#it{k}_{T} #it{R} = 0.4,  |#it{#eta}^{jet}| < 1.6     PbPb #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.35);

  gSystem->mkdir(gSystem->DirName(outFig), kTRUE);
  savePdfTight(cv, outFig);
}
