// pp PF jet-axis smearing sigma per jet-pT window from the muon-jet DeltaR
// (2026-10-09; pp counterpart of tuneAxisSmear_dR_PF_PbPb.C, and the finer,
// self-consistent redo of the 2026-10-07 scratch tune that set 0.0062).
// For each window and grid sigma: the PYTHIA b (+ g->bb) and light+c DeltaR are
// smeared by sigma (isotropic Gaussian axis offset, toy, DeltaR < 0.4 kept),
// mixed at the b purity FITTED AT THAT SIGMA (ptRel templates toy-smeared by the
// same sigma, nominal fit: 0-3 GeV, natural g->bb), and compared in shape with
// the pp data over DeltaR < 0.4 (Gaussian chi2, data errors). sigma = minimum of
// a parabola through the grid minimum and its neighbours, error = Delta chi2 = 1.
// Prints the per-window table to paste into axisSigmaPPPFWin (caloJetBPurityFit_pp.h).
// Usage, from src/plots/bPurity/:  root -l -b -q tuneAxisSmear_dR_PF_pp.C
#include "RooMsgService.h"
#include "TRandom3.h"
#include "../../../headers/functions/caloJetBPurityFit_pp.h"

namespace tpp {
TH1D* pj(TH2 *h, double lo, double hi, const char *n){ TH1D *p = h->ProjectionX(n, h->GetYaxis()->FindBin(lo + 1e-3), h->GetYaxis()->FindBin(hi - 1e-3)); p->SetDirectory(nullptr); return p; }
TH1D* smearDR(TH1D *dr, double sig, const char *n){
  TH1D *o = (TH1D*) dr->Clone(n); o->SetDirectory(nullptr); o->Reset(); if(sig <= 0){ o->Add(dr); return o; }
  TRandom3 r(777); const int N = 400000;
  for(int i = 0; i < N; i++){ double d = dr->GetRandom(&r), a = r.Uniform(0, 2*TMath::Pi()); double x = d*cos(a) + r.Gaus(0, sig), y = d*sin(a) + r.Gaus(0, sig); double dd = sqrt(x*x + y*y); if(dd < 0.4) o->Fill(dd); }
  o->Scale(dr->Integral()/o->Integral()); return o;
}
} // namespace tpp
using namespace tpp;

void tuneAxisSmear_dR_PF_pp(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  TH2 *D = (TH2*) fD->Get("h_muJetDr_recoJetPt");
  const int NS = 13; double sig[NS]; for(int k = 0; k < NS; k++) sig[k] = 0.001*k;   // 0 .. 0.012
  const double win[][2] = {{80,100},{100,120},{120,150},{150,200},{200,300}};
  printf("chi2 of the data DeltaR shape vs MC mixed at the purity fitted at each sigma\nwindow  ");
  for(int k = 0; k < NS; k++) printf("  %5.3f", sig[k]); printf(" | sigma +- err   purity there\n");
  for(auto &w : win){
    TH1D *d = pj(D, w[0], w[1], "d"), *b = nullptr, *l = nullptr;
    for(const char *f : {"b", "bGS"}){ TH1D *x = pj((TH2*) fM->Get(Form("h_muJetDr_recoJetPt_%sJets_T0", f)), w[0], w[1], Form("b%s", f)); if(!b) b = x; else { b->Add(x); delete x; } }
    for(const char *f : {"c", "u", "d", "s", "g"}){ TH1D *x = pj((TH2*) fM->Get(Form("h_muJetDr_recoJetPt_%sJets_T0", f)), w[0], w[1], Form("l%s", f)); if(!l) l = x; else { l->Add(x); delete x; } }
    TH1D *d05 = range05(projWin(fD, hName, w[0], w[1]), "d05");
    const int i1 = d->FindBin(1e-6), i2 = d->FindBin(0.4 - 1e-6); const double nd = d->Integral(i1, i2);
    double c2[NS], pur[NS];
    printf("%3.0f-%-3.0f ", w[0], w[1]);
    for(int k = 0; k < NS; k++){
      Tpl t = buildTemplates(fM, w[0], w[1], 1.0, 0, sig[k] > 0 ? sig[k] : -1.);
      TH1D *bt = bWithGS(t, t.fGSnat); const double e = lightTailEdge(t);
      std::vector<TH1D*> v; FitRes r = fitNominal(d05, bt, t, fitLo, e, &v); pur[k] = purityFull(r, v, 1, d05, fitLo, e); delete bt;
      TH1D *bs = smearDR(b, sig[k], "bs"), *ls = smearDR(l, sig[k], "ls"); bs->Scale(pur[k]/bs->Integral(i1, i2)); ls->Scale((1 - pur[k])/ls->Integral(i1, i2)); bs->Add(ls);
      c2[k] = 0; for(int i = i1; i <= i2; i++){ double er = d->GetBinError(i)/nd; if(er <= 0) continue; c2[k] += pow(d->GetBinContent(i)/nd - bs->GetBinContent(i), 2)/(er*er); }
      printf("  %5.0f", c2[k]); delete bs; delete ls;
    }
    int m = 0; for(int k = 1; k < NS; k++) if(c2[k] < c2[m]) m = k;
    double sm = sig[m], er = 0.;
    if(m > 0 && m < NS - 1){ const double h = sig[1] - sig[0], A = (c2[m+1] - 2*c2[m] + c2[m-1])/(2*h*h); sm = sig[m] - (c2[m+1] - c2[m-1])/(4*A*h); er = A > 0 ? 1./sqrt(A) : 0.; }
    printf(" | %.4f +- %.4f  %.3f\n", sm, er, pur[m]);
    delete d; delete b; delete l; delete d05;
  }
}
