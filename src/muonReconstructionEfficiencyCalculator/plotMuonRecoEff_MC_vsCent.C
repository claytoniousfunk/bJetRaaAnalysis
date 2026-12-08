// Muon reco + tight-ID efficiency from SIMULATION per centrality class: the
// values calculateJetsPerZ.cc divides N_Z by (eff^2) in its default setting
// (useCoarseMuonEff = true, useTagAndProbeMuonEff = false):
//   muEffCoarse = 0.8627 / 0.9069 / 0.9856 / 0.9778   (0-10, 10-30, 30-50, 50-80)
//   muEffPP     = 0.9708
//
// Those numbers are hard-coded literals. This macro also recomputes them from
// the golden muonReco scans, tight reco / inclusive gen, pT > 15 GeV, weighted,
//   PbPb  PYTHIAHYDJET_DiJet_scan_muonReco_mu12_tight.root  (h_*_C1..C4)
//   pp    PYTHIA_scan_muonReco_mu12_tight.root
// and prints the recomputed value so any drift is visible; only the in-use
// value is drawn.
// Error bars: Clopper-Pearson on effective counts (sum w)^2 / sum w^2.
//
// Output: figures/muonReconstructionEfficiency/muonRecoEff_MC_vsCent.pdf
// Usage: root -l -b -q plotMuonRecoEff_MC_vsCent.C  (from this directory)
#include "TFile.h"
#include "TH1D.h"
#include "TEfficiency.h"
#include "TGraphAsymmErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TLegend.h"
#include <cmath>
#include <cstdio>
#include "../../headers/plotting/plotStyle.h"

namespace mrmc {
const char *fPbPb = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/final/PYTHIAHYDJET_DiJet_scan_muonReco_mu12_tight.root";
const char *fPP   = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIA/final/PYTHIA_scan_muonReco_mu12_tight.root";
const double muPtMin = 15.;

// eff, CP errors on effective counts; numerator and denominator integrated above muPtMin
bool effOf(TFile *f, const char *num, const char *den, double &e, double &lo, double &hi, double &nEff)
{
  TH1D *n = (TH1D*) f->Get(num), *d = (TH1D*) f->Get(den);
  if(!n || !d){ printf("missing %s or %s\n", num, den); return false; }
  const int i1 = d->FindBin(muPtMin + 1e-6), i2 = d->GetNbinsX();
  double eN, eD;
  const double K = n->IntegralAndError(i1, i2, eN), D = d->IntegralAndError(i1, i2, eD);
  if(D <= 0. || eD <= 0.) return false;
  e = K/D;
  const double s = D/(eD*eD);               // weight -> effective-count scale
  nEff = D*s;
  const double kEff = std::min(K*s, nEff);
  lo = e - TEfficiency::ClopperPearson(nEff, kEff, 0.682689, false);
  hi = TEfficiency::ClopperPearson(nEff, kEff, 0.682689, true) - e;
  return true;
}
} // namespace mrmc

void plotMuonRecoEff_MC_vsCent()
{
  using namespace mrmc;
  initPlotStyle();

  // order 0-10, 10-30, 30-50, 50-80, pp drawn at 95 +- 4
  const int N = 5;
  const double x[N]     = {5., 20., 40., 65., 95.};
  const double ex[N]    = {5., 10., 10., 15., 4.};
  const double inUse[N] = {0.8627, 0.9069, 0.9856, 0.9778, 0.9708};   // calculateJetsPerZ.cc
  const char  *lab[N]   = {"0-10%", "10-30%", "30-50%", "50-80%", "pp"};

  TFile *fA = TFile::Open(fPbPb), *fB = TFile::Open(fPP);
  if(!fA || fA->IsZombie() || !fB || fB->IsZombie()){ printf("cannot open inputs\n"); return; }

  double rec[N], lo[N], hi[N], nEff[N];
  for(int i = 0; i < N; i++){
    bool ok = (i < 4) ? effOf(fA, Form("h_tightRecoMuonPt_C%d", i+1), Form("h_inclGenMuonPt_C%d", i+1), rec[i], lo[i], hi[i], nEff[i])
                      : effOf(fB, "h_tightRecoMuonPt", "h_inclGenMuonPt", rec[i], lo[i], hi[i], nEff[i]);
    if(!ok) return;
  }

  printf("\n  muon reco + tight ID efficiency, simulation, pT > %.0f GeV\n", muPtMin);
  printf("    class     in use   recomputed   -err    +err    N_eff   (in use - recomputed)/err\n");
  for(int i = 0; i < N; i++)
    printf("    %-7s  %.4f    %.4f    %.4f  %.4f  %6.0f   %+.2f\n", lab[i], inUse[i], rec[i], lo[i], hi[i], nEff[i],
           (inUse[i]-rec[i])/(inUse[i] > rec[i] ? hi[i] : lo[i]));
  printf("    N_Z correction 1/eff^2 (in use): ");
  for(int i = 0; i < N; i++) printf("%s %.3f  ", lab[i], 1./(inUse[i]*inUse[i]));
  printf("\n");

  TCanvas *c = new TCanvas("cEffMC", "", 700, 650);
  c->SetLeftMargin(0.15); c->SetBottomMargin(0.14); c->SetTopMargin(0.06); c->SetRightMargin(0.04);
  TH1F *fr = new TH1F("frMC", "", 1, 0., 100.);
  fr->SetStats(0);
  fr->GetYaxis()->SetRangeUser(0.80, 1.03);
  fr->GetXaxis()->SetTitle("centrality [%]"); fr->GetYaxis()->SetTitle("muon reco + tight ID efficiency");
  fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.048);
  fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042);
  fr->GetYaxis()->SetTitleOffset(1.45);
  fr->GetXaxis()->SetNdivisions(510);
  fr->Draw("axis");
  TLine *one = new TLine(0., 1., 100., 1.); one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();
  TLine *sep = new TLine(88., 0.80, 88., 1.03); sep->SetLineStyle(3); sep->SetLineColor(kGray+2); sep->Draw();

  // in-use values, with the statistical error recomputed from the scans
  TGraphAsymmErrors *gU = new TGraphAsymmErrors(N);
  for(int i = 0; i < N; i++){
    gU->SetPoint(i, x[i], inUse[i]); gU->SetPointError(i, ex[i], ex[i], lo[i], hi[i]);
  }
  const int col = TColor::GetColor(okabeHex[5]);
  gU->SetMarkerStyle(markFilledSquare); gU->SetMarkerSize(1.3); gU->SetMarkerColor(col); gU->SetLineColor(col); gU->SetLineWidth(2);
  gU->Draw("pz same");

  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034);
  t.SetTextAlign(21); t.DrawLatex(0.15 + 0.81*x[N-1]/100., 0.175, "pp");
  t.SetTextAlign(11);
  t.SetTextSize(0.036); t.DrawLatex(0.18, 0.955, "tight reco / gen #mu, #it{p}_{T} > 15 GeV, PYTHIA+HYDJET / PYTHIA");
  savePdfTight(c, "../../figures/muonReconstructionEfficiency/muonRecoEff_MC_vsCent.pdf");
}
