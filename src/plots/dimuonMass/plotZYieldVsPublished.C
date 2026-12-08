// AN-23-055 Fig. zVsPublished: centrality dependence of the T_AA-normalized Z
// yield, this analysis against CMS PRL 127 (2021) 102002, in the PUBLISHED bins.
//
//   Y(bin) = N_Z / (Delta_c * <T_AA>)
//
// each curve normalized to its own T_AA-weighted 0-70% average,
//   <Y> = sum N_Z / sum (Delta_c * <T_AA>)     over 0-5 ... 50-70%,
// so only the SHAPE is compared (our N_Z is fiducial, not acceptance-corrected).
// 0-70% is the range where our bins and the published ones coincide exactly.
//
// Ours: the ultraFine (5%) SingleMuon scan, slices summed into the published
// bins 0-5, 5-10, 10-20, 20-30, 30-40, 40-50, 50-70. The slices stop at 80%, so
// the last point is 70-80% against the published 70-90%: drawn, not in the
// printed ratio, not in the normalization. Same inputs as
// src/plots/glauber/plotZYieldOverTAA_vsHEPData.C:
//   window   60 < m_mumu < 120 GeV (the published window), opposite sign,
//            no background subtraction
//   eff      muon reco+ID efficiency squared, per 10% class,
//            headers/fitParameters/muonRecoEff_10pctBins.h
//   T_AA     Glauber <Ncoll> / 67.6 mb (the sigma_NN the paper's Table A.1
//            implies). Not the AN's tab:taa, whose values match no source.
// Published: HEPData ins1915909 v3 Table 4 values, weights Delta_c * T_AA from
// the paper's Table A.1.
//
// Errors: statistical only. Ours: weighted histogram error of the bin; the
// correlation with the 0-70% average is not propagated. Printed ratio errors
// are ours only -- both measurements use the 2018 PbPb data, so they overlap.
//
// Usage: root -l -b -q plotZYieldVsPublished.C

#include "TFile.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TLegend.h"
#include <cmath>
#include <cstdio>

#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/fitParameters/muonRecoEff_10pctBins.h"

const char *fPbPb = "../../../rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
const char *fHEP  = "../../../rootFiles/HEPData/HEPData-ins1915909-v3-Table_4.root";
const char *fOut  = "/home/clayton/Analysis/AN-23-055/figures_updated/dimuonMass/zYield_vs_published.pdf";

const double sigmaNN = 67.6;   // mb
const double mLo = 60., mHi = 120.;

// published bins as ranges of our 5% slices [first, last]; the last is 70-80%
const int    NB = 8, NNorm = 7;                     // first NNorm bins match exactly
const int    bLo[NB] = {0, 1, 2, 4, 6, 8, 10, 14};
const int    bHi[NB] = {0, 1, 3, 5, 7, 9, 13, 15};
const double bNc[NB] = {1737., 1379., 973.1, 594.7, 346.4, 187.7, 67.31, 16.51};

// published: Table A.1 T_AA and bin widths, HEPData Table 4 stat errors. The
// error TH1s in the HEPData ROOT file have the 0-90% entry summed into 40-50%;
// these are the YAML values, which reproduce Graph1D_y1's total errors.
const double pDc[NB]     = {5, 5, 10, 10, 10, 10, 20, 20};
const double pTaa[NB]    = {25.70, 20.40, 14.39, 8.80, 5.12, 2.78, 0.996, 0.1650};
const double pubStat[NB] = {0.007, 0.008, 0.006, 0.008, 0.010, 0.012, 0.014, 0.033};

void plotZYieldVsPublished()
{
  initPlotStyle();
  TFile *fa = TFile::Open(fPbPb), *fh = TFile::Open(fHEP);
  if(!fa || fa->IsZombie() || !fh || fh->IsZombie()){ printf("cannot open input\n"); return; }
  TGraph *gPubAll = (TGraph*) fh->Get("Table 4/Graph1D_y1");

  // ---- ours
  double y[NB], ey[NB], x[NB], ex[NB], sumN = 0, sumW = 0;
  for(int b = 0; b < NB; b++){
    double nz = 0, var = 0;
    for(int s = bLo[b]; s <= bHi[b]; s++){
      TH1D *h = (TH1D*) fa->Get(Form("h_dimuonMass_C%d", s+1));
      double e, n = h->IntegralAndError(h->FindBin(mLo), h->FindBin(mHi - 1e-6), e);
      double eff2 = muonRecoEff10[s/2]*muonRecoEff10[s/2];
      nz += n/eff2; var += e*e/(eff2*eff2);
    }
    double w = 5.*(bHi[b] - bLo[b] + 1)*bNc[b]/sigmaNN;   // Delta_c * T_AA
    y[b] = nz/w; ey[b] = y[b]*sqrt(var)/nz;
    if(b < NNorm){ sumN += nz; sumW += w; }
    x[b] = 5.*(bLo[b] + bHi[b] + 1)/2.; ex[b] = 2.5*(bHi[b] - bLo[b] + 1);
  }
  for(int b = 0; b < NB; b++){ y[b] /= sumN/sumW; ey[b] /= sumN/sumW; }

  // ---- published
  double pAvgN = 0, pAvgW = 0;
  for(int i = 0; i < NNorm; i++){
    double w = pDc[i]*pTaa[i];
    pAvgN += w*gPubAll->GetY()[i]; pAvgW += w;
  }
  const double pAvg = pAvgN/pAvgW;
  double px[NB], pex[NB], py[NB], pey[NB];
  for(int i = 0; i < NB; i++){
    px[i] = gPubAll->GetX()[i]; pex[i] = 0.5*pDc[i];
    py[i] = gPubAll->GetY()[i]/pAvg; pey[i] = pubStat[i]/pAvg;
  }

  // ---- printout; ratio over matching bins
  printf("bin       published        this analysis    ratio\n");
  for(int b = 0; b < NB; b++){
    printf("%2.0f-%2.0f%%  %.3f +- %.3f    %.3f +- %.3f    ", x[b]-ex[b], x[b]+ex[b], py[b], pey[b], y[b], ey[b]);
    if(b < NNorm){
      printf("%.3f +- %.3f\n", y[b]/py[b], ey[b]/py[b]);
    } else printf("(70-80 vs 70-90, not compared)\n");
  }

  // ---- draw, in the AN figure's single-pad layout
  TCanvas *cv = new TCanvas("cvZPub", "", 800, 650);
  cv->SetLeftMargin(0.14); cv->SetRightMargin(0.05); cv->SetBottomMargin(0.13);
  TH1D *fr = new TH1D("fr", "", 1, 0, 90);
  fr->SetMinimum(0.55); fr->SetMaximum(1.30);
  fr->GetXaxis()->SetTitle("Centrality (%)");
  fr->GetYaxis()->SetTitle("N_{Z} / (N_{evt} #LTT_{AA}#GT), normalized to 0-70%");
  fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.045);
  fr->GetYaxis()->SetTitleOffset(1.35);
  fr->Draw("AXIS");
  TLine *l1 = new TLine(0, 1, 90, 1); l1->SetLineStyle(2); l1->Draw();

  // both sets at the bin midpoints; the open squares enclose the filled circles
  TGraphErrors *gPub  = new TGraphErrors(NB, px, py, pex, pey);
  gPub->SetMarkerStyle(markOpenSquare); gPub->SetMarkerSize(1.6);
  gPub->SetMarkerColor(kGray+3); gPub->SetLineColor(kGray+3);
  TGraphErrors *gOurs = new TGraphErrors(NB, x, y, ex, ey);
  int cO = TColor::GetColor(hexCorrected);
  gOurs->SetMarkerStyle(markFilledCircle); gOurs->SetMarkerSize(1.5);
  gOurs->SetMarkerColor(cO); gOurs->SetLineColor(cO); gOurs->SetLineWidth(2);
  gPub->Draw("P same"); gOurs->Draw("P same");

  TLegend *lg = makeLegend(0.42, 0.74, 0.92, 0.88, 0.038);
  lg->AddEntry(gOurs, "This analysis (#mu#mu, p_{T}^{#mu} > 15 GeV)", "p");
  lg->AddEntry(gPub,  "CMS PRL 127 (2021) 102002", "p");
  lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextSize(0.042);
  la.DrawLatex(0.18, 0.24, "PbPb 5.02 TeV, Z #rightarrow #mu^{+}#mu^{-}");
  la.DrawLatex(0.18, 0.18, "Statistical uncertainties only");

  cv->SaveAs(fOut);
}
