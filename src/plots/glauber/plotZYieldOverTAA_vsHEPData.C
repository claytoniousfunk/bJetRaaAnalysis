// T_AA-normalized Z yield vs centrality, ours against CMS published.
//
//   Y = N_Z / (N_evt * T_AA)   [nb]
//
// Published: HEPData ins1915909 v3, Table 4 (CMS, PRL 127 (2021) 102002,
// arXiv:2103.14089, "High precision measurements
// of Z boson production in PbPb collisions at 5.02 TeV"). Z -> l+l-,
// 60 < m_ll < 120 GeV, |y_Z| < 2.1, FULLY CORRECTED (acceptance x efficiency).
// The TH1 in that file is unusable: the 0-90% inclusive point sits at x = 45 and
// is summed into the 40-50% bin (0.909); the e1/e2 error hists likewise. Use
// Graph1D_y1 for values and the pubStat/pubSyst arrays below for errors.
//
// Ours: opposite-sign dimuons, 60-120 GeV (same mass window), both muons
// pT > 15 GeV, |eta| < 2.4, tight ID, weighted per pair by 1/eps_HLT in the scan,
// divided here by the muon reco efficiency squared, per 10% class from
// headers/fitParameters/muonRecoEff_10pctBins.h. NOT acceptance-corrected,
// so ours sits below the published values by the (roughly centrality-flat)
// fiducial acceptance. The ratio panel is therefore read for its SHAPE, not its
// level. No same-sign subtraction.
//
//   N_evt = L_PbPb * sigma_PbPb * f_cent      (f_cent = class width / 100%)
//   T_AA  = <Ncoll> / sigma_NN                 (Glauber <Ncoll>, user's table)
//
// 70-90% is published but our ultraFine slices stop at 80%: we show 70-80% and
// leave it out of the ratio. The 0-90% inclusive point is likewise not drawn.
//
// sigma_NN = 68.6 mb is the value used for sigma_inel,pp in plotNcollFromNZ.C,
// NOT confirmed to be the sigma_NN behind the Glauber table. It scales every
// point of ours.
//
// Errors on ours: statistical (weighted histogram error), as bars; Glauber
// <Ncoll> uncertainty as boxes. Published: stat bars, syst boxes. Ratio errors
// are ours only -- both use the 2018 PbPb data, so the samples overlap.
//
// Usage: root -l -b -q plotZYieldOverTAA_vsHEPData.C

#include "TFile.h"
#include "TH1D.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TBox.h"
#include "TLine.h"
#include "TLegend.h"
#include "TSystem.h"
#include <vector>
#include <cmath>
#include <cstdio>

#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"

// ----------------------------------------------------------------- inputs ---
const char *fPbPb = "../../../rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
const char *fHEP  = "../../../rootFiles/HEPData/HEPData-ins1915909-v3-Table_4.root";

const double lumiPbPb  = 1689e6;    // b^-1  (1689 ub^-1)
const double sigmaPbPb = 7.644;     // b
const double sigmaNN   = 68.6e6;    // nb

const double mLo = 60., mHi = 120.;

// muon reco+ID efficiency per 10% class (muonRecoEff10[0..8]); 5% slice s
// takes class s/2.
#include "../../../headers/fitParameters/muonRecoEff_10pctBins.h"
#include "../../../headers/fitParameters/muonRecoEff_tagAndProbe.h"
// true: data tag-and-probe efficiencies per coarse class instead of the
// simulation 10% values; output gets _tnpMuEff. 2026-10-04.
const bool useTagAndProbeMuonEff = false;   // see calculateJetsPerZ.cc: the T&P values break the published shape

// published bins, as ranges of our 5% slices [first, last], and Glauber <Ncoll>
const int    NB = 8;
const int    bLo[NB] = {0, 1, 2, 4, 6, 8, 10, 14};
const int    bHi[NB] = {0, 1, 3, 5, 7, 9, 13, 15};      // last bin: 70-80, not 70-90
const double bNc[NB]  = {1737., 1379., 973.1, 594.7, 346.4, 187.7, 67.31, 16.51};
const double bNcE[NB] = {32.,   27.,   20.6,  14.8,  10.8,  7.2,   3.38,  0.82};
const int    NMatch = 7;                                 // bins with matching edges

// Published stat and syst, from the HEPData YAML of Table 4. The error TH1s in
// the ROOT file (Hist1D_y1_e1/_e2) are NOT usable: like Hist1D_y1, they have the
// 0-90% entry (x = 45) summed into the 40-50% bin (stat 0.015, syst 0.040 there
// instead of 0.012, 0.022). These values reproduce Graph1D_y1's total errors.
const double pubStat[8] = {0.007, 0.008, 0.006, 0.008, 0.010, 0.012, 0.014, 0.033};
const double pubSyst[8] = {0.016, 0.017, 0.017, 0.018, 0.020, 0.022, 0.028, 0.036};

void plotZYieldOverTAA_vsHEPData()
{
  initPlotStyle();
  gSystem->mkdir("../../../figures/glauber", true);

  TFile *fa = TFile::Open(fPbPb), *fh = TFile::Open(fHEP);
  if(!fa || fa->IsZombie() || !fh || fh->IsZombie()){ printf("cannot open input\n"); return; }
  TGraphAsymmErrors *gPubAll = (TGraphAsymmErrors*) fh->Get("Table 4/Graph1D_y1");

  // ---- ours, per published bin
  std::vector<double> x, ex, y, ey, gl;
  for(int b = 0; b < NB; b++){
    double nzc = 0, var = 0;
    for(int s = bLo[b]; s <= bHi[b]; s++){
      TH1D *h = (TH1D*) fa->Get(Form("h_dimuonMass_C%d", s+1));
      double e, n = h->IntegralAndError(h->FindBin(mLo), h->FindBin(mHi - 1e-6), e);
      double effS = useTagAndProbeMuonEff ? muonRecoEffTnP[s < 2 ? 0 : (s < 6 ? 1 : (s < 10 ? 2 : 3))] : muonRecoEff10[s/2];
      double eff2 = effS*effS;
      nzc += n/eff2; var += e*e/(eff2*eff2);
    }
    double frac = 0.05*(bHi[b] - bLo[b] + 1);
    double nEvt = lumiPbPb*sigmaPbPb*frac;
    double taa  = bNc[b]/sigmaNN;                          // nb^-1
    double v = nzc/(nEvt*taa);
    x.push_back(5.*(bLo[b] + bHi[b] + 1)/2.); ex.push_back(2.5*(bHi[b] - bLo[b] + 1));
    y.push_back(v); ey.push_back(v*sqrt(var)/nzc); gl.push_back(v*bNcE[b]/bNc[b]);
  }

  // ---- published (first 8 graph points; the 9th is 0-90%)
  std::vector<double> px, pex, py, pst, psy;
  for(int i = 0; i < NB; i++){
    px.push_back(gPubAll->GetX()[i]); pex.push_back(gPubAll->GetErrorXlow(i));
    py.push_back(gPubAll->GetY()[i]);
    pst.push_back(pubStat[i]); psy.push_back(pubSyst[i]);
  }

  // ---- ratio, matching bins only
  std::vector<double> rx, rex, ry, rey;
  double sw = 0, swr = 0;
  for(int i = 0; i < NMatch; i++){
    double r = y[i]/py[i], er = ey[i]/py[i];
    rx.push_back(x[i]); rex.push_back(ex[i]); ry.push_back(r); rey.push_back(er);
    sw += 1/(er*er); swr += r/(er*er);
  }
  const double rMean = swr/sw;

  printf("cent       ours (nb)          published (nb)            ours/pub\n");
  for(int i = 0; i < NB; i++)
    printf("%2.0f-%2.0f%%  %.4f +- %.4f   %.3f +- %.3f +- %.3f   %s\n",
           x[i]-ex[i], x[i]+ex[i], y[i], ey[i], py[i], pst[i], psy[i],
           i < NMatch ? Form("%.3f +- %.3f", y[i]/py[i], ey[i]/py[i]) : "(70-80 vs 70-90, not compared)");
  printf("weighted mean ours/pub over matched bins: %.3f\n", rMean);

  TCanvas *cv = new TCanvas("cvZTAA", "", 800, 900);
  TPad *top, *bot; splitPads(top, bot, 0.40, 0.15);

  // ---- top
  top->cd();
  TH1D *fr = new TH1D("frTop", "", 1, 0, 90);
  fr->SetMinimum(0); fr->SetMaximum(0.85);
  fr->GetYaxis()->SetTitle("N_{Z} / (N_{evt} T_{AA})  [nb]");
  fr->GetYaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleOffset(1.25);
  fr->GetYaxis()->SetLabelSize(0.045); fr->GetXaxis()->SetLabelSize(0);
  fr->Draw("AXIS");

  int cPub = TColor::GetColor(hexMC), cOurs = TColor::GetColor(hexData);
  for(int i = 0; i < NB; i++){
    TBox *b = new TBox(px[i]-pex[i]+0.6, py[i]-psy[i], px[i]+pex[i]-0.6, py[i]+psy[i]);
    b->SetFillColorAlpha(cPub, 0.30); b->SetLineColor(cPub); b->Draw();
    TBox *o = new TBox(x[i]-ex[i]+0.6, y[i]-gl[i], x[i]+ex[i]-0.6, y[i]+gl[i]);
    o->SetFillColorAlpha(TColor::GetColor("#999999"), 0.35); o->SetLineColor(kGray+1); o->Draw();
  }
  std::vector<double> zero(NB, 0.);
  TGraphErrors *gPub  = new TGraphErrors(NB, px.data(), py.data(), zero.data(), pst.data());
  TGraphErrors *gOurs = new TGraphErrors(NB, x.data(),  y.data(),  zero.data(), ey.data());
  gPub->SetMarkerStyle(markFilledSquare); gPub->SetMarkerColor(cPub); gPub->SetLineColor(cPub);
  gPub->SetLineWidth(2); gPub->SetMarkerSize(1.3);
  gOurs->SetMarkerStyle(markFilledCircle); gOurs->SetMarkerColor(cOurs); gOurs->SetLineColor(cOurs);
  gOurs->SetLineWidth(2); gOurs->SetMarkerSize(1.2);
  gPub->Draw("PZ same"); gOurs->Draw("PZ same");

  TH1D *lbP = new TH1D("lbP","",1,0,1); lbP->SetFillColorAlpha(cPub,0.30); lbP->SetLineColor(cPub);
  lbP->SetMarkerStyle(markFilledSquare); lbP->SetMarkerColor(cPub);
  TH1D *lbO = new TH1D("lbO","",1,0,1); lbO->SetFillColorAlpha(TColor::GetColor("#999999"),0.35);
  lbO->SetLineColor(kGray+1);
  TLegend *lg = makeLegend(0.20, 0.66, 0.92, 0.88, 0.038);
  lg->AddEntry(lbP, "CMS PRL 127 (2021) 102002, corrected (|y_{Z}| < 2.1)", "pf");
  lg->AddEntry(gOurs, "This analysis, p_{T}^{#mu} > 15 GeV, |#eta^{#mu}| < 2.4", "pe");
  lg->AddEntry(lbO, "This analysis, T_{AA} uncertainty", "f");
  lg->Draw();

  TLatex la; la.SetNDC(); la.SetTextSize(0.05);
  la.DrawLatex(0.17, 0.935, "#font[62]{CMS}#scale[0.8]{#font[52]{ Preliminary}}");
  la.SetTextSize(0.038); la.SetTextAlign(31);
  la.DrawLatex(0.92, 0.935, "PbPb 1.689 nb^{-1} (5.02 TeV)");
  la.SetTextAlign(11); la.SetTextSize(0.034);
  la.DrawLatex(0.20, 0.17, "60 < m_{#mu#mu} < 120 GeV. Ours not acceptance-corrected.");
  la.DrawLatex(0.20, 0.11, "Our last point is 70-80% (published 70-90%).");

  // ---- bottom: ours / published
  bot->cd();
  TH1D *fb = new TH1D("frBot", "", 1, 0, 90);
  fb->SetMinimum(0.35); fb->SetMaximum(0.85);
  styleRatioAxes(fb, "Centrality (%)", "Ours / published");
  fb->Draw("AXIS");
  TLine *lm = new TLine(0, rMean, 90, rMean); lm->SetLineStyle(2); lm->SetLineColor(kGray+2); lm->Draw();
  TGraphErrors *gR = new TGraphErrors(NMatch, rx.data(), ry.data(), rex.data(), rey.data());
  gR->SetMarkerStyle(markFilledCircle); gR->SetMarkerColor(cOurs); gR->SetLineColor(cOurs);
  gR->SetLineWidth(2); gR->SetMarkerSize(1.2);
  gR->Draw("PZ same");
  TLatex lr; lr.SetNDC(); lr.SetTextSize(0.07); lr.SetTextAlign(11);
  lr.DrawLatex(0.19, 0.40, Form("dashed: weighted mean %.3f", rMean));

  cv->SaveAs(useTagAndProbeMuonEff ? "../../../figures/glauber/ZYieldOverTAA_vsHEPData_tnpMuEff.pdf"
                                   : "../../../figures/glauber/ZYieldOverTAA_vsHEPData.pdf");
}
