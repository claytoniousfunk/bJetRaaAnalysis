// Flavor make-up of INCLUSIVE jets vs GEN jet pT, PYTHIA calo jets labeled with
// the matched PF jet's flavor (the 2026-09-29 response scan).
//
// Single-sample counterpart of plotFlavorFraction_inclusive_caloVsPF.C, same
// categories, colors and binning, so the figures read side by side. Differences
// forced by the input being a RESPONSE scan (PYTHIA_scan_response.C):
//
//   - the histogram is h_inclGenJetPt_flavor, so the x axis is GEN jet pT,
//     not reco jet pT
//   - the flavor is that of the reco calo jet nearest the gen jet (dR < 0.4),
//     taken from the nearest PF jet's jtPartonFlavor within dR < 0.2
//     (caloFlavorFromPFMatch), falling back to refparton_flavor when no PF jet
//     is that close
//   - there is no bHadronNumber, so no gluon-splitting (bGS, 17) category
//
// CAVEAT. The scan fills h_inclGenJetPt_flavor for every gen jet, including
// those with no reco match, and for those recoJetFlavorFlag is still 0 -- they
// get the flavor of reco jet 0. h_unmatchedGenJetPt counts them, and the table
// prints their share per bin so it is visible how much of each fraction that
// mislabel can touch.
//
// Usage: root -l -b -q 'plotFlavorFraction_inclusive_caloPFflavor.C'
// Run from: src/plots/flavorFraction/

#include <vector>
#include "TH1D.h"
#include "TH2D.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TSystem.h"
#include "../../../headers/plotting/plotStyle.h"

const char *inFile =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/"
  "PYTHIA_DiJet_response_caloJets_PFflavor_manualJEC_evenEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-29.root";

const char *histName      = "h_inclGenJetPt_flavor";
const char *unmatchedName = "h_unmatchedGenJetPt";
const char *outDir        = "../../../figures/flavorFraction/";

const double edgeJetPt[] = {50, 60, 80, 100, 120, 150, 200, 300, 500};
const int    nEdgeJetPt  = sizeof(edgeJetPt)/sizeof(double) - 1;

// drawn bottom to top; colors match plotFlavorFraction_inclusive_caloVsPF.C
const int NCat = 5;
const char *catLabel[NCat] = {"#it{b}", "#it{c}", "#it{uds}", "#it{g}", "unmatched (x)"};
const char *catTag[NCat]   = {"b", "c", "uds", "g", "x"};
const char *catHex[NCat]   = {"#D55E00", "#009E73", "#56B4E9", "#0072B2", "#CC79A7"};
const std::vector<std::vector<int>> catFlavors = {
  {5, -5}, {4, -4}, {1, -1, 2, -2, 3, -3}, {21}, {0}
};

static TH1D* jetPtCounts(TH2D *H, const std::vector<int> &vals, const char *name)
{
  TH1D *sum = nullptr;
  for(int v : vals){
    int iy = H->GetYaxis()->FindBin(v + 0.5);   // mid-bin, never an edge
    if(iy < 1 || iy > H->GetNbinsY()) continue;
    TH1D *p = H->ProjectionX(Form("%s_v%d", name, v), iy, iy);
    p->SetDirectory(nullptr);
    if(!sum) sum = p;
    else { sum->Add(p); delete p; }
  }
  if(!sum) return nullptr;
  TH1D *r = rebinTo(sum, nEdgeJetPt, edgeJetPt, name);
  delete sum;
  return r;
}

void plotFlavorFraction_inclusive_caloPFflavor()
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);

  TFile *f = TFile::Open(inFile);
  if(!f || f->IsZombie()){ printf("ERROR: cannot open %s\n", inFile); return; }
  TH2D *H = nullptr; f->GetObject(histName, H);
  if(!H){ printf("ERROR: %s missing\n", histName); return; }
  TH1D *hUnm = nullptr; f->GetObject(unmatchedName, hUnm);

  // denominator: the whole flavor axis, under/overflow included, so a code
  // outside the categories shows up as a sum below 1
  TH1D *pAll = H->ProjectionX("all", 0, -1);
  pAll->SetDirectory(nullptr);
  TH1D *all = rebinTo(pAll, nEdgeJetPt, edgeJetPt, "allR");
  delete pAll;
  TH1D *unm = hUnm ? rebinTo(hUnm, nEdgeJetPt, edgeJetPt, "unmR") : nullptr;

  TH1D *frac[NCat];
  for(int c = 0; c < NCat; c++){
    frac[c] = new TH1D(Form("frac_%s", catTag[c]), "", nEdgeJetPt, edgeJetPt);
    frac[c]->SetDirectory(nullptr);
    TH1D *h = jetPtCounts(H, catFlavors[c], Form("cnt_%s", catTag[c]));
    if(h){ frac[c]->Add(h); delete h; }
    for(int b = 1; b <= nEdgeJetPt; b++){
      double n = all->GetBinContent(b);
      frac[c]->SetBinContent(b, n > 0. ? frac[c]->GetBinContent(b)/n : 0.);
      frac[c]->SetBinError(b, 0.);
    }
  }

  // ---- table ----------------------------------------------------------------
  printf("\ncalo jets, flavor from matched PF jet (PYTHIA pThat > 15, 2026-09-29), vs gen jet pT\n  %-9s", "jet pT");
  for(int c = 0; c < NCat; c++) printf(" %7s", catTag[c]);
  printf(" %6s %10s\n", "sum", "noRecoMtch");
  for(int b = 1; b <= nEdgeJetPt; b++){
    printf("  %3.0f-%-5.0f", edgeJetPt[b-1], edgeJetPt[b]);
    double tot = 0.;
    for(int c = 0; c < NCat; c++){ printf(" %7.3f", frac[c]->GetBinContent(b)); tot += frac[c]->GetBinContent(b); }
    double n = all->GetBinContent(b);
    printf(" %6.3f %10.3f\n", tot, (unm && n > 0.) ? unm->GetBinContent(b)/n : -1.);
  }
  printf("\n  'sum' is a closure check. 'noRecoMtch' is the share of gen jets with no reco\n"
         "  match; the scan gives those the flavor of reco jet 0 (see header).\n");

  // ---- figure ---------------------------------------------------------------
  TCanvas *cv = new TCanvas("c_flav", "", 700, 800);
  TPad *pad = new TPad("pad", "", 0, 0, 1, 1);
  pad->Draw(); pad->cd();
  pad->SetLeftMargin(0.15); pad->SetRightMargin(0.30);
  pad->SetTopMargin(0.10);  pad->SetBottomMargin(0.12);

  TH1D *cum[NCat];
  for(int c = 0; c < NCat; c++){
    cum[c] = (TH1D*) frac[c]->Clone(Form("%s_cum", frac[c]->GetName()));
    cum[c]->SetDirectory(nullptr);
    if(c > 0) cum[c]->Add(cum[c-1]);
    int col = TColor::GetColor(catHex[c]);
    cum[c]->SetFillColor(col); cum[c]->SetLineColor(col); cum[c]->SetStats(0);
  }
  TH1D *frame = cum[NCat-1];
  frame->SetTitle("");
  frame->SetMinimum(0.); frame->SetMaximum(1.);
  frame->GetXaxis()->SetTitle("#it{p}_{T}^{gen jet} [GeV]");
  frame->GetXaxis()->SetTitleSize(0.050); frame->GetXaxis()->SetLabelSize(0.042);
  frame->GetXaxis()->SetNdivisions(505);
  frame->GetYaxis()->SetTitle("fraction of inclusive jets");
  frame->GetYaxis()->SetTitleSize(0.050); frame->GetYaxis()->SetTitleOffset(1.35);
  frame->GetYaxis()->SetLabelSize(0.042);
  frame->Draw("hist");
  for(int c = NCat-2; c >= 0; c--) cum[c]->Draw("hist same");
  frame->Draw("AXIS same");

  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040);
  la.DrawLatex(0.15, 0.925, "PYTHIA calo jets, PF-matched #it{jtPartonFlavor}");

  TLegend *leg = makeLegend(0.71, 0.50, 0.99, 0.85, 0.036);
  for(int k = NCat-1; k >= 0; k--) leg->AddEntry(cum[k], catLabel[k], "f");
  leg->Draw();
  TLatex lg; lg.SetNDC(); lg.SetTextFont(42); lg.SetTextSize(0.034);
  lg.DrawLatex(0.715, 0.87, "inclusive jets");

  cv->SaveAs(Form("%sflavorFraction_inclusive_caloPFflavor.pdf", outDir));
  printf("\nfigure in %s\n", outDir);
}
