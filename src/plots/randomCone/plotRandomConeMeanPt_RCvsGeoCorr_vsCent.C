// Mean random-cone pT vs centrality, RC and RC_geoCorr on one plot with a
// ratio panel, from the calo-tower background-map scan.
//
// INPUT. h_pseudoJetPt_C{1..18} (RC) and h_pseudoJetPt_geoCorr_C{1..18}
// (RC_geoCorr) of PbPb_caloTowerAnalyzer.C. Slice i is centrality
// (i-1)*5 - i*5 %, covering the full ultraFine range 0-90%; C0 (the scan's
// own inclusive bin) is not used. The mean of each histogram is exact (from
// the stored sums), so no binning choice enters this plot.
//
// RC is the plain cone sum: dR_kl < dR_max_pfcand candidates around the random
// (eta, phi), summed as-is. RC_geoCorr weights each candidate's pT by
// cos(dR_kl) before summing -- a small correction for candidates that fall
// near the cone edge rather than its center, which should matter more the
// bigger the ratio of edge-to-center area, i.e. it should be a roughly
// constant few-percent effect across centrality if it is doing what it says.
//
// STATISTICS. Full MinBias Part1 scan (2026-09-28), ~515-545k events and
// 51-55M cones per slice -- large enough that the means are effectively exact;
// no error bars are drawn (GetMeanError() on 5*10^7 entries is far below line
// width).
//
// Usage: root -l -b -q 'plotRandomConeMeanPt_RCvsGeoCorr_vsCent.C("/path/to/file.root")'
// Run from: src/plots/randomCone/

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TSystem.h"
#include "TNamed.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"

void plotRandomConeMeanPt_RCvsGeoCorr_vsCent(const char *path =
    "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/"
    "PbPb_MinBias_Part1_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_"
    "mixedEventPFClustering_fastJetResamples-100_pseudoJetCandPtMin-0.0_towers_"
    "etMin-0.30_etaCluster-3.0_bkgMapMaking_2026-9-28_ultraFineCentBins.root")
{
  initPlotStyle();
  const char *outDir = "../../../figures/randomCone/";
  gSystem->mkdir(outDir, kTRUE);

  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }

  const int nSl = 18;
  TH1D *hRC = new TH1D("hRC", "", nSl, 0., 90.);
  TH1D *hGC = new TH1D("hGC", "", nSl, 0., 90.);
  hRC->SetDirectory(nullptr); hGC->SetDirectory(nullptr);

  printf("  %-8s %12s %12s %10s\n", "cent", "RC [GeV]", "geoCorr [GeV]", "ratio");
  for(int i = 1; i <= nSl; i++){
    TH1D *rc = nullptr, *gc = nullptr;
    f->GetObject(Form("h_pseudoJetPt_C%d", i), rc);
    f->GetObject(Form("h_pseudoJetPt_geoCorr_C%d", i), gc);
    if(!rc || !gc){ printf("ERROR: C%d pseudoJetPt (RC or geoCorr) missing\n", i); return; }
    const double mRC = rc->GetMean(), mGC = gc->GetMean();
    hRC->SetBinContent(i, mRC); hRC->SetBinError(i, rc->GetMeanError());
    hGC->SetBinContent(i, mGC); hGC->SetBinError(i, gc->GetMeanError());
    printf("  %2d-%-5d %12.3f %12.3f %10.4f\n", (i-1)*5, i*5, mRC, mGC, mGC/mRC);
  }
  if(TNamed *p = (TNamed*) f->Get("provenance"))
    printf("\n  provenance: %.60s...\n", p->GetTitle());

  TCanvas *c = new TCanvas("c", "", 900, 800);
  TPad *padTop, *padBot;
  splitPads(padTop, padBot, 0.34, 0.16);

  padTop->cd();
  styleH(hRC, hexData, markFilledCircle, 1.0);
  styleH(hGC, hexCorrected, markOpenSquare, 1.0);
  hRC->SetTitle("");
  hRC->GetYaxis()->SetTitle("#LT cone #it{p}_{T} #GT [GeV]");
  hRC->GetYaxis()->SetTitleSize(0.06); hRC->GetYaxis()->SetTitleOffset(1.15);
  hRC->GetYaxis()->SetLabelSize(0.05);
  hRC->GetXaxis()->SetLabelSize(0.); hRC->GetXaxis()->SetTitle("");
  hRC->SetMinimum(0.); hRC->SetMaximum(hRC->GetMaximum() * 1.3);
  hRC->Draw("E");
  hGC->Draw("E SAME");

  TLegend *leg = makeLegend(0.55, 0.68, 0.90, 0.85, 0.05);
  leg->AddEntry(hRC, "RC", "pl");
  leg->AddEntry(hGC, "RC_{geoCorr}", "pl");
  leg->Draw();

  TLatex l; l.SetNDC(); l.SetTextSize(0.05);
  l.DrawLatex(0.22, 0.86, "PbPb random cones, calo towers");
  l.DrawLatex(0.22, 0.79, "MinBias Part1, full scan");

  padBot->cd();
  TH1D *ratio = makeRatio(hGC, hRC, "ratio_geoCorr_RC", RatioErr::kNumerator);
  styleH(ratio, hexData, markFilledCircle, 0.9);
  styleRatioAxes(ratio, "centrality [%]", "geoCorr / RC");
  const double rMax = ratioMax(ratio, hRC, 0., 90., 1.2);
  ratio->SetMinimum(2. - rMax); ratio->SetMaximum(rMax);
  ratio->Draw("E");
  TLine *unity = unityLine(0., 90.);
  unity->Draw();

  savePdfTight(c, Form("%srandomConeMeanPt_RCvsGeoCorr_vsCent.pdf", outDir));
  printf("\n  figure in %s\n", outDir);
}
