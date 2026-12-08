// Data/simulation scale factor of the muon ID step, built bin by bin in muon pT
// (2026-10-21, user: step 1 after studyMuonEffIDStep_vsPtEta.C). The simulation
// muonReco sample is weighted in generator pT-hat and its class-integrated
// efficiencies are dominated by a few heavily weighted events (per-bin N_eff
// 3-55 in 0-10% above 20 GeV), so the integrated SF_ID of studyMuonEffSteps_MCvsTnP.C
// is not used. Instead, per system and per probe-pT bin (tag-and-probe binning):
//   SF_b = eps_data,b / eps_sim,b,   eps_sim = tight | matched reco muon (ID step),
//          eps_data = tag and probe "all" step (same definition, Z probes),
//   sigma_b from the data statistical error (same-sign subtraction propagated) and
//          per-bin sideband systematic, and the simulation Clopper-Pearson error on
//          N_eff (symmetrized),
// combined with inverse-variance weights -> SF and its error; if chi2/ndf > 1 the error
// is scaled by sqrt(chi2/ndf) (PDG). Poorly populated simulation bins carry large errors
// and so little weight.
// Proposed relative uncertainty of the muon efficiency per system:
//   u = |SF - 1| (+) sigma_SF (+) data background systematic (integrated, relative)
// and 2u on N_Z (dimuon), u on b per Z and b / inclusive.
//
// Data tables: muonTagAndProbeEfficiency.C, 2026-10-21 (pp HighEGJet; PbPb SingleMuon
// hiBin 100-160 / 60-100 / 20-60 / 0-20), "all" step vs probe pT, |eta| < 2.0.
// Not like-for-like (simulation: all gen muons of the dijet sample, mostly in jets;
// data: isolated Z muons); the PbPb data are muon triggered (bias <= 0.002-0.004).
//
// Output: figures/muonReconstructionEfficiency/muonEffSF_binned.pdf
// Usage:  root -l -b -q studyMuonEffSF_binned.C   (from this directory)
#include "TFile.h"
#include "TH1D.h"
#include "TEfficiency.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TLegend.h"
#include <cmath>
#include <cstdio>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

namespace msf {
const char *fPbPb = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/final/PYTHIAHYDJET_DiJet_scan_muonReco_mu12_tight.root";
const char *fPP   = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIA/final/PYTHIA_scan_muonReco_mu12_tight.root";
const int NB = 7;
const double ptE[NB+1] = {15, 20, 25, 30, 40, 50, 70, 100};
// peripheral to central
const int N = 5;
const char *lab[N] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const int   cls[N] = {0, 4, 3, 2, 1};
// data "all" step per pT bin: value, statistical error with the same-sign subtraction
// propagated, sideband systematic (muonTagAndProbeEfficiency.C, 2026-10-21 "statSub" table).
// Both enter the bin's weight: background-dominated bins (0-10%, 15-20 GeV: syst 0.142)
// then carry little weight. The integrated background systematic below is kept in u as
// the bin-coherent part (slightly double counted, conservative).
const double dat[N][NB][3] = {
  {{0.964,0.010,0.010},{0.970,0.005,0.004},{0.965,0.004,0.004},{0.962,0.002,0.001},{0.958,0.002,0.001},{0.973,0.002,0.000},{0.972,0.004,0.001}},   // pp
  {{0.938,0.060,0.013},{1.000,0.018,0.000},{0.970,0.018,0.013},{0.976,0.008,0.001},{0.983,0.006,0.001},{0.966,0.017,0.004},{0.960,0.039,0.003}},   // 50-80
  {{0.937,0.033,0.017},{0.962,0.016,0.038},{0.971,0.010,0.006},{0.972,0.004,0.008},{0.974,0.004,0.001},{0.976,0.008,0.002},{0.935,0.029,0.002}},   // 30-50
  {{0.964,0.029,0.036},{0.969,0.012,0.021},{0.973,0.007,0.012},{0.963,0.003,0.001},{0.971,0.003,0.001},{0.975,0.006,0.000},{0.935,0.024,0.007}},   // 10-30
  {{0.858,0.050,0.142},{0.986,0.024,0.014},{0.937,0.013,0.033},{0.957,0.005,0.006},{0.966,0.004,0.001},{0.944,0.011,0.007},{0.957,0.046,0.036}}};  // 0-10
// data integrated value and its background systematic (same order)
const double datInt[N] = {0.9638, 0.9776, 0.9709, 0.9673, 0.9573};
const double datSys[N] = {0.0011, 0.0025, 0.0046, 0.0044, 0.0151};
// in use (simulation tight | gen) and its current error, for the comparison
const double inUse[N]    = {0.9708, 0.9778, 0.9856, 0.9069, 0.8627};
const double inUseErr[N] = {0.0103, 0.0127, 0.0114, 0.0205, 0.0264};

struct E { double e, err, nEff; };
// simulation ID step in [a, b) of reco pT, the top bin with the overflow
E simBin(TH1D *num, TH1D *den, double a, double b){
  E r{0, 0, 0};
  const int i1 = den->FindBin(a + 1e-6), i2 = b >= 100. - 1e-6 ? den->GetNbinsX() + 1 : den->FindBin(b - 1e-6);
  double eK, eD; const double K = num->IntegralAndError(i1, i2, eK), D = den->IntegralAndError(i1, i2, eD);
  if(D <= 0. || eD <= 0.) return r;
  r.e = K/D; r.nEff = D*D/(eD*eD);
  const double s = D/(eD*eD), k = std::min(K*s, r.nEff);
  const double lo = r.e - TEfficiency::ClopperPearson(r.nEff, k, 0.682689, false), hi = TEfficiency::ClopperPearson(r.nEff, k, 0.682689, true) - r.e;
  r.err = 0.5*(lo + hi);
  return r;
}
} // namespace msf

void studyMuonEffSF_binned(){
  using namespace msf;
  TFile *fA = TFile::Open(fPbPb), *fB = TFile::Open(fPP);
  if(!fA || fA->IsZombie() || !fB || fB->IsZombie()){ printf("cannot open inputs\n"); return; }

  double sf[N][NB], sfE[N][NB], SF[N], SFe[N], chi2n[N], u[N];
  for(int i = 0; i < N; i++){
    TFile *f = cls[i] == 0 ? fB : fA;
    TString c = cls[i] == 0 ? "" : Form("_C%d", cls[i]);
    TH1D *num = (TH1D*) f->Get("h_tightRecoMuonPt" + c), *den = (TH1D*) f->Get("h_matchedRecoMuonPt" + c);
    if(!num || !den){ printf("missing simulation histograms for %s\n", lab[i]); return; }
    printf("\n  %s: per pT bin  sim (N_eff)  data  SF\n", lab[i]);
    double sw = 0., swx = 0.;
    for(int b = 0; b < NB; b++){
      E m = simBin(num, den, ptE[b], ptE[b+1]);
      const double d = dat[i][b][0], dE = hypot(dat[i][b][1], dat[i][b][2]);
      sf[i][b] = m.e > 0. ? d/m.e : 0.;
      sfE[i][b] = m.e > 0. ? sf[i][b]*hypot(dE/d, m.err/m.e) : 0.;
      printf("    %3.0f-%-3.0f  %.3f +- %.3f (%5.0f)   %.3f +- %.3f   %.3f +- %.3f\n", ptE[b], ptE[b+1], m.e, m.err, m.nEff, d, dE, sf[i][b], sfE[i][b]);
      if(sfE[i][b] > 0.){ sw += 1./pow(sfE[i][b], 2); swx += sf[i][b]/pow(sfE[i][b], 2); }
    }
    SF[i] = swx/sw; SFe[i] = 1./sqrt(sw);
    double chi2 = 0.; int nd = -1;
    for(int b = 0; b < NB; b++) if(sfE[i][b] > 0.){ chi2 += pow((sf[i][b] - SF[i])/sfE[i][b], 2); nd++; }
    chi2n[i] = nd > 0 ? chi2/nd : 0.;
    if(chi2n[i] > 1.) SFe[i] *= sqrt(chi2n[i]);
    u[i] = sqrt(pow(SF[i] - 1., 2) + pow(SFe[i], 2) + pow(datSys[i]/datInt[i], 2));
    printf("    combined SF = %.4f +- %.4f  (chi2/ndf %.2f%s)\n", SF[i], SFe[i], chi2n[i], chi2n[i] > 1. ? ", error scaled" : "");
  }

  printf("\n  proposed muon-efficiency uncertainty u = |SF-1| (+) sigma_SF (+) data bkg syst\n");
  printf("    %-12s  %8s %8s %8s | %7s | N_Z (2u): now -> new | b per Z (u): now -> new\n", "system", "SF", "sigma", "chi2/ndf", "u");
  for(int i = 0; i < N; i++)
    printf("    %-12s  %8.4f %8.4f %8.2f | %6.2f%% | %5.2f%% -> %5.2f%% | %5.2f%% -> %5.2f%%\n", lab[i], SF[i], SFe[i], chi2n[i], 100.*u[i],
           200.*inUseErr[i]/inUse[i], 200.*u[i], 100.*inUseErr[i]/inUse[i], 100.*u[i]);

  // the efficiency in use: its simulation statistics (Clopper-Pearson on N_eff, item 1)
  // in quadrature with u -> the muEffErr of the systematics macros (absolute, x eps)
  printf("\n  final delta eps / eps = u (+) simulation statistics of tight | gen (N_eff)\n");
  double fin[N];
  for(int i = 0; i < N; i++){
    TFile *f = cls[i] == 0 ? fB : fA;
    TString c = cls[i] == 0 ? "" : Form("_C%d", cls[i]);
    TH1D *num = (TH1D*) f->Get("h_tightRecoMuonPt" + c), *den = (TH1D*) f->Get("h_inclGenMuonPt" + c);
    E t = simBin(num, den, 15., 100.);
    fin[i] = hypot(u[i], t.err/t.e);
    printf("    %-12s  stat %.2f%% (N_eff %.0f)  -> %.2f%%   muEffErr = %.4f\n", lab[i], 100.*t.err/t.e, t.nEff, 100.*fin[i], fin[i]*inUse[i]);
  }
  // systematics-macro order: pp, 0-10, 10-30, 30-50, 50-80
  printf("    const double muEffErr[NS] = {%.4f, %.4f, %.4f, %.4f, %.4f};\n", fin[0]*inUse[0], fin[4]*inUse[4], fin[3]*inUse[3], fin[2]*inUse[2], fin[1]*inUse[1]);

  // ---- figure: SF vs pT per system, the combined value as a band ------------------
  initPlotStyle();
  TCanvas *cv = new TCanvas("cSF", "", 1500, 1000);
  GridPads g = makeGridPads(cv, 3, 2, 0.085, 0.015, 0.095, 0.06);
  const double yLo = 0.75, yHi = 1.45;
  const int colB = TColor::GetColor(okabeHex[5]);
  TGraphErrors *legG = nullptr; TBox *legB = nullptr;
  for(int p = 0; p < 6; p++){
    const int ix = p % 3, iy = p / 3;
    g.at(ix, iy)->cd();
    TH1F *fr = gPad->DrawFrame(ptE[0], yLo, ptE[NB], yHi); g.styleFrame(fr, ix, iy, 0.060);
    fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
    if(p == 5){
      TLegend *leg = makeLegend(g.frameLeft(ix) + 0.05, 0.66, 0.95, 0.88, 0.056*g.sizeScale());
      leg->AddEntry(legG, "SF per #it{p}_{T} bin", "pe");
      leg->AddEntry(legB, "inverse-variance mean #pm #sigma", "f");
      leg->Draw();
      g.text(ix, iy, 0.56, "SF = #varepsilon_{data}^{T&P} / #varepsilon_{sim}", 0.050);
      g.text(ix, iy, 0.64, "ID step: tight | reco #mu, |#it{#eta}^{#mu}| < 2.0", 0.050);
      gPad->RedrawAxis();
      continue;
    }
    const int i = p;
    TLine *one = new TLine(ptE[0], 1., ptE[NB], 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
    TBox *bx = new TBox(ptE[0], SF[i] - SFe[i], ptE[NB], SF[i] + SFe[i]); bx->SetFillColorAlpha(colB, 0.25); bx->SetLineWidth(0); bx->Draw();
    TLine *m = new TLine(ptE[0], SF[i], ptE[NB], SF[i]); m->SetLineColor(colB); m->SetLineWidth(2); m->Draw();
    TGraphErrors *gr = new TGraphErrors();
    for(int b = 0; b < NB; b++){
      if(sfE[i][b] <= 0.) continue;
      const int k = gr->GetN();
      gr->SetPoint(k, 0.5*(ptE[b] + ptE[b+1]), sf[i][b]); gr->SetPointError(k, 0.5*(ptE[b+1] - ptE[b]), sfE[i][b]);
    }
    gr->SetMarkerStyle(markFilledCircle); gr->SetMarkerSize(1.3); gr->SetMarkerColor(kBlack); gr->SetLineColor(kBlack); gr->SetLineWidth(2);
    gr->Draw("pz same");
    if(p == 0){ legG = gr; legB = bx; }
    g.text(ix, iy, 0.10, lab[i], 0.066);
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextAlign(31); t.SetTextSize(0.050*g.sizeScale());
    const double xr = 1. - gPad->GetRightMargin() - 0.04, y0 = g.frameTop(iy);
    t.DrawLatex(xr, y0 - 0.09, Form("SF = %.3f #pm %.3f", SF[i], SFe[i]));
    gPad->RedrawAxis();
  }
  g.titles(cv, "#it{p}_{T}^{#mu} (GeV)", "data / simulation, muon ID step", 0.036, 0.022, 0.025);
  g.cmsLabel(cv, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  savePdfTight(cv, "../../figures/muonReconstructionEfficiency/muonEffSF_binned.pdf");
}
