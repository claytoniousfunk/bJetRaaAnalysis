// Follow-up of studyMuonEffSteps_MCvsTnP.C (2026-10-21, user, option b): the
// simulation ID step (tight | matched reco muon) of 10-30% is 0.898, below 0-10%
// (0.932) and 8% below the data tag and probe (0.967). Is the dip statistical?
//
// Per probe-pT and |eta| bin (the tag-and-probe binning), for PYTHIA+HYDJET 0-10,
// 10-30, 30-50%: the ID-step efficiency with Clopper-Pearson errors on the effective
// count, and the effective number of FAILING muons,
//   N_eff,fail = (sum w_fail)^2 / sum w_fail^2,
// from the disjoint fail set (matched - tight; its sum w^2 = err^2(matched) - err^2(tight)).
// N_eff,fail ~ 1-2 means one or two heavily weighted events carry the inefficiency.
// The data 10-30% tag-and-probe values ("all" step, hiBin 20-60) are those printed
// by muonTagAndProbeEfficiency.C on 2026-10-21, copied below.
//
// Inputs: PYTHIAHYDJET_DiJet_scan_muonReco_mu12_tight.root (sibling repo, read only)
// Output: figures/muonReconstructionEfficiency/muonEffIDStep_vsPtEta.pdf
// Usage:  root -l -b -q studyMuonEffIDStep_vsPtEta.C   (from this directory)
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
#include <vector>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

namespace mid {
const char *fPbPb = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/final/PYTHIAHYDJET_DiJet_scan_muonReco_mu12_tight.root";
const std::vector<double> ptE  = {15, 20, 25, 30, 40, 50, 70, 100};
const std::vector<double> etaE = {0., 0.4, 0.8, 1.2, 1.6, 2.0};
// order peripheral -> central
const int NC = 3;
const int   cls[NC]   = {3, 2, 1};
const char *clsL[NC]  = {"30-50%", "10-30%", "0-10%"};
const char *colH[NC]  = {"#009E73", "#D55E00", "#0072B2"};
const int   mk[NC]    = {25, 20, 27};   // open square, filled circle, open diamond
// data tag and probe 10-30%, all step: value, +err, -err
const double dPt[7][3]  = {{0.964,0.018,0.021},{0.969,0.009,0.011},{0.973,0.006,0.007},{0.963,0.003,0.003},{0.971,0.002,0.003},{0.975,0.005,0.006},{0.935,0.020,0.024}};
const double dEta[5][3] = {{0.950,0.004,0.004},{0.975,0.003,0.003},{0.958,0.004,0.005},{0.980,0.003,0.004},{0.982,0.004,0.005}};

struct Bin { double e, lo, hi, nEff, nEffFail; };
// sum of weights and sum of w^2 of h over [a, b) in x, |x| when fold
void sums(TH1D *h, double a, double b, bool fold, double &s, double &s2){
  s = s2 = 0.;
  for(int i = 1; i <= h->GetNbinsX() + (fold ? 0 : 1); i++){
    const double x = h->GetXaxis()->GetBinCenter(i), ax = fold ? fabs(x) : x;
    const bool last = !fold && b >= 100. - 1e-6;          // top pT bin takes the overflow
    if(ax < a || (ax >= b && !(last && i == h->GetNbinsX() + 1))) continue;
    s += h->GetBinContent(i); s2 += pow(h->GetBinError(i), 2);
  }
}
Bin idStep(TH1D *num, TH1D *den, double a, double b, bool fold){
  Bin r{0, 0, 0, 0, 0};
  double K, K2, D, D2; sums(num, a, b, fold, K, K2); sums(den, a, b, fold, D, D2);
  if(D <= 0. || D2 <= 0.) return r;
  r.e = K/D;
  r.nEff = D*D/D2;
  const double s = D/D2, k = std::min(K*s, r.nEff);
  r.lo = r.e - TEfficiency::ClopperPearson(r.nEff, k, 0.682689, false);
  r.hi = TEfficiency::ClopperPearson(r.nEff, k, 0.682689, true) - r.e;
  const double F = D - K, F2 = D2 - K2;
  r.nEffFail = (F > 0. && F2 > 0.) ? F*F/F2 : 0.;
  return r;
}
} // namespace mid

void studyMuonEffIDStep_vsPtEta(){
  using namespace mid;
  TFile *f = TFile::Open(fPbPb);
  if(!f || f->IsZombie()){ printf("cannot open %s\n", fPbPb); return; }

  initPlotStyle();
  TCanvas *cv = new TCanvas("cID", "", 1400, 800);
  GridPads g = makeGridPads(cv, 2, 1, 0.08, 0.015, 0.16, 0.08);
  TLegend *leg = nullptr;
  for(int v = 0; v < 2; v++){
    const bool eta = v == 1;
    const std::vector<double> &E = eta ? etaE : ptE;
    const int nb = E.size() - 1;
    g.at(v, 0)->cd();
    TH1F *fr = gPad->DrawFrame(E.front(), 0.62, E.back(), 1.06); g.styleFrame(fr, v, 0, 0.050);
    fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    if(v == 1) fr->GetYaxis()->SetLabelSize(0.);
    TLine *one = new TLine(E.front(), 1., E.back(), 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();

    printf("\n  ID step (tight | matched reco muon) vs %s\n    %-9s", eta ? "|eta|, pT > 15" : "reco pT, |eta| < 2.0", "bin");
    for(int c = 0; c < NC; c++) printf("  %-30s", Form("sim %s  (N_eff, N_eff,fail)", clsL[c]));
    printf("  data 10-30%%\n");
    std::vector<std::vector<Bin>> B(NC, std::vector<Bin>(nb));
    for(int c = 0; c < NC; c++){
      TH1D *n = (TH1D*) f->Get(Form(eta ? "h_tightRecoMuonEta_C%d" : "h_tightRecoMuonPt_C%d", cls[c]));
      TH1D *d = (TH1D*) f->Get(Form(eta ? "h_matchedRecoMuonEta_C%d" : "h_matchedRecoMuonPt_C%d", cls[c]));
      if(!n || !d){ printf("missing histograms for C%d\n", cls[c]); return; }
      TGraphAsymmErrors *gr = new TGraphAsymmErrors();
      for(int b = 0; b < nb; b++){
        B[c][b] = idStep(n, d, E[b], E[b+1], eta);
        if(B[c][b].nEff <= 0.) continue;
        const int k = gr->GetN();
        gr->SetPoint(k, 0.5*(E[b] + E[b+1]), B[c][b].e);
        gr->SetPointError(k, 0.5*(E[b+1] - E[b]), 0.5*(E[b+1] - E[b]), B[c][b].lo, B[c][b].hi);
      }
      const int col = TColor::GetColor(colH[c]);
      gr->SetMarkerStyle(mk[c]); gr->SetMarkerSize(c == 2 ? 2.0 : 1.5); gr->SetMarkerColor(col); gr->SetLineColor(col); gr->SetLineWidth(2);
      gr->Draw("pz same");
      if(v == 0){ if(!leg) leg = makeLegend(0.30, 0.20, 0.95, 0.44, 0.044); leg->AddEntry(gr, Form("PYTHIA+HYDJET %s", clsL[c]), "pe"); }
    }
    TGraphAsymmErrors *gd = new TGraphAsymmErrors(nb);
    for(int b = 0; b < nb; b++){
      const double *dv = eta ? dEta[b] : dPt[b];
      gd->SetPoint(b, 0.5*(E[b] + E[b+1]), dv[0]); gd->SetPointError(b, 0.5*(E[b+1] - E[b]), 0.5*(E[b+1] - E[b]), dv[2], dv[1]);
      printf("    %4.1f-%-5.1f", E[b], E[b+1]);
      for(int c = 0; c < NC; c++) printf("  %.3f +%.3f -%.3f (%5.0f, %5.1f)", B[c][b].e, B[c][b].hi, B[c][b].lo, B[c][b].nEff, B[c][b].nEffFail);
      printf("  %.3f\n", dv[0]);
    }
    gd->SetMarkerStyle(markFilledSquare); gd->SetMarkerSize(1.3); gd->SetMarkerColor(kBlack); gd->SetLineColor(kBlack); gd->SetLineWidth(2);
    gd->Draw("pz same");
    if(v == 0) leg->AddEntry(gd, "data tag and probe 10-30%", "pe");
    gPad->RedrawAxis();
  }
  g.at(1, 0)->cd(); leg->Draw();
  g.at(0, 0)->cd();
  g.text(0, 0, 0.07, "ID step: tight | reco #mu,  |#it{#eta}^{#mu}| < 2.0", 0.042);
  g.at(1, 0)->cd();
  g.text(1, 0, 0.07, "#it{p}_{T}^{#mu} > 15 GeV", 0.042);
  // x titles per panel
  cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040); t.SetTextAlign(21);
  t.DrawLatex(g.lm + 0.25*(1. - g.lm - g.rm), 0.02, "#it{p}_{T}^{#mu} (GeV)");
  t.DrawLatex(g.lm + 0.75*(1. - g.lm - g.rm), 0.02, "|#it{#eta}^{#mu}|");
  t.SetTextAngle(90); t.DrawLatex(0.025, g.bm + 0.5*(1. - g.bm - g.tm), "efficiency");
  g.cmsLabel(cv, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.1);
  savePdfTight(cv, "../../figures/muonReconstructionEfficiency/muonEffIDStep_vsPtEta.pdf");
}
