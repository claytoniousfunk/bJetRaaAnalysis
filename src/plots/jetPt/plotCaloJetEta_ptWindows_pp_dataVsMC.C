// pp inclusive calo-jet eta in exclusive jet-pT windows, data vs PYTHIA.
//
// Built to localise the eta disagreement seen in
// plotInclusiveCaloJetKinematics_dataVsMC.C, which projects everything above
// 90 GeV in one go. Split into windows, the data eta shape is normal below
// 90 GeV, turns double-humped and ~6% asymmetric in 90-110 GeV, and recovers
// gradually above. That is the signature of an eta-dependent Jet100 turn-on:
// the 90 GeV plateau was derived eta-integrated, on the leading jet. The MC
// carries no Jet100 requirement, so it cannot show it.
//
// Also note the MC is a forest-JEC scan (no manualJEC in the filename), so
// even well above the turn-on the comparison carries an eta-dependent scale
// difference between the two.
//
// Outputs
//   ppCaloJetEta_ptWindows_overlay.pdf       every window on one frame, data | MC
//   ppCaloJetEta_pt<lo>to<hi>_dataVsMC.pdf   one data/MC ratio figure per window
//
// SHAPES ONLY: each window is normalized to unit area.
//
// Usage: root -l -b -q plotCaloJetEta_ptWindows_pp_dataVsMC.C
// Run from: src/plots/jetPt/

#include "TH1D.h"
#include "TH2D.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TSystem.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/plotting/shapeComparison.h"

namespace {

const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/";

const char *ppData = "pp/pp_HighEGJet_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_"
                     "deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root";
const char *ppMC   = "PYTHIA/PYTHIA_DiJet_caloJets_pThat-15_mu12_pTmu-15to999_tight_"
                     "vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_2026-9-15.root";

const char *outDir = "../../../figures/jetKinematics/inclusiveCaloJets/etaPtWindows/";

// every edge on the scans' 5 GeV pT grid
const double winLo[] = { 20,  60,  90, 110, 130, 160, 200};
const double winHi[] = { 60,  90, 110, 130, 160, 200, 500};
const int    NWin    = sizeof(winLo)/sizeof(double);

const int etaRebin = 4;   // 160 bins of 0.02 -> 0.08

// Okabe-Ito minus yellow, which is unreadable as a line on white
const char *winHex[NWin]  = {"#000000", "#E69F00", "#D55E00", "#009E73",
                             "#56B4E9", "#0072B2", "#CC79A7"};
const int   winMark[NWin] = {markFilledCircle, markOpenCircle, markFilledSquare, markOpenSquare,
                             markFilledDiamond, markOpenDiamond, markCross};

// eta for jets in [lo, hi), unit area, per unit eta
TH1D* etaWindow(TH2D *H, double lo, double hi, const char *name)
{
  TH1D *p = H->ProjectionY(name, H->GetXaxis()->FindBin(lo + 1e-6),
                                 H->GetXaxis()->FindBin(hi - 1e-6));
  p->SetDirectory(nullptr);
  p->Rebin(etaRebin);
  if(p->Integral() <= 0.){ printf("  ERROR: %s empty\n", name); delete p; return nullptr; }
  p->Scale(1./p->Integral());
  divideByBinwidth(p);
  return p;
}

} // namespace

void plotCaloJetEta_ptWindows_pp_dataVsMC()
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);

  TFile *fD = TFile::Open(Form("%s%s", base, ppData));
  TFile *fM = TFile::Open(Form("%s%s", base, ppMC));
  if(!fD || fD->IsZombie() || !fM || fM->IsZombie()){ printf("ERROR: a file did not open\n"); return; }

  TH2D *HD = nullptr, *HM = nullptr;
  fD->GetObject("h_inclRecoJetPt_inclRecoJetEta", HD);
  fM->GetObject("h_inclRecoJetPt_inclRecoJetEta", HM);
  if(!HD || !HM){ printf("ERROR: h_inclRecoJetPt_inclRecoJetEta missing\n"); return; }

  const TString kt = "anti-#it{k}_{T} #it{R} = 0.4 calo jets";

  TH1D *eD[NWin], *eM[NWin];
  printf("\n  %-9s %28s   %28s\n", "", "data", "MC");
  printf("  %-9s %9s %9s %9s   %9s %9s %9s\n", "pT", "mean", "RMS", "c/e", "mean", "RMS", "c/e");
  for(int w = 0; w < NWin; w++){
    eD[w] = etaWindow(HD, winLo[w], winHi[w], Form("etaD_%d", w));
    eM[w] = etaWindow(HM, winLo[w], winHi[w], Form("etaM_%d", w));
    if(!eD[w] || !eM[w]) continue;

    // centre/edge: |eta| < 0.4 over |eta| > 1.2, a one-number shape summary
    auto ce = [](TH1D *h){
      double c = h->Integral(h->FindBin(-0.4 + 1e-6), h->FindBin(0.4 - 1e-6));
      double e = h->Integral(1, h->FindBin(-1.2 - 1e-6))
               + h->Integral(h->FindBin(1.2 + 1e-6), h->GetNbinsX());
      return e > 0. ? c/e : -1.;
    };
    printf("  %3.0f-%-5.0f %9.4f %9.4f %9.2f   %9.4f %9.4f %9.2f\n", winLo[w], winHi[w],
           eD[w]->GetMean(), eD[w]->GetRMS(), ce(eD[w]),
           eM[w]->GetMean(), eM[w]->GetRMS(), ce(eM[w]));
  }

  // ------------------------------------------------ overlay: data | MC ------
  TCanvas *c = new TCanvas("cOverlay", "", 1400, 650);
  c->Divide(2, 1, 0.001, 0.001);
  double ymax = 0.;
  for(int w = 0; w < NWin; w++){
    if(eD[w]) ymax = TMath::Max(ymax, eD[w]->GetMaximum());
    if(eM[w]) ymax = TMath::Max(ymax, eM[w]->GetMaximum());
  }
  TH1D **sets[2] = {eD, eM};
  const char *setLab[2] = {"pp data, HLT_HIAK4CaloJet100", "PYTHIA dijet, no jet trigger"};
  for(int s = 0; s < 2; s++){
    TPad *p = (TPad*) c->cd(s + 1);
    p->SetLeftMargin(0.15); p->SetRightMargin(0.03); p->SetTopMargin(0.06); p->SetBottomMargin(0.13);
    TLegend *leg = makeLegend(0.36, 0.14, 0.72, 0.42, 0.036);
    bool first = true;
    for(int w = 0; w < NWin; w++){
      TH1D *h = sets[s][w];
      if(!h) continue;
      h = (TH1D*) h->Clone(Form("%s_ov", h->GetName()));
      styleH(h, winHex[w], winMark[w], 0.9);
      if(first){
        h->SetTitle("");
        h->GetXaxis()->SetTitle("#it{#eta}^{jet}");
        h->GetYaxis()->SetTitle("1/N dN/d#it{#eta}");
        h->GetXaxis()->SetTitleSize(0.050); h->GetYaxis()->SetTitleSize(0.050);
        h->GetXaxis()->SetLabelSize(0.042); h->GetYaxis()->SetLabelSize(0.042);
        h->GetYaxis()->SetTitleOffset(1.35);
        h->SetMinimum(0.); h->SetMaximum(ymax*1.30);
        h->Draw("E");
        first = false;
      }
      else h->Draw("E same");
      leg->AddEntry(h, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", winLo[w], winHi[w]), "lp");
    }
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040);
    la.DrawLatex(0.19, 0.88, Form("%s", setLab[s]));
    la.DrawLatex(0.19, 0.83, Form("pp 5.02 TeV, %s", kt.Data()));
  }
  c->SaveAs(Form("%sppCaloJetEta_ptWindows_overlay.pdf", outDir));
  delete c;

  // ----------------------------------------- one data/MC figure per window --
  for(int w = 0; w < NWin; w++){
    if(!eD[w] || !eM[w]) continue;
    const double chi2 = drawShapeComparison(
      eD[w], eM[w], "#it{#eta}^{jet}", "1/N dN/d#it{#eta}", false, -1.6, 1.6,
      {Form("pp 5.02 TeV, %s", kt.Data()),
       Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", winLo[w], winHi[w])},
      Form("%sppCaloJetEta_pt%.0fto%.0f_dataVsMC.pdf", outDir, winLo[w], winHi[w]),
      "data, Jet100", "PYTHIA, forest JEC", "data / MC", 0.6, 1.4);
    printf("  %3.0f-%-5.0f chi2/ndf = %.2f\n", winLo[w], winHi[w], chi2);
  }
}
