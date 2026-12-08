// scratch diagnostic (2026-10-08): pp PF b-purity fit per window, template
// statistics, MC truth, and the light/axis-smearing alternatives
#include "RooMsgService.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/caloJetBPurityFit_pp.h"
double meanIn(TH1D *h, double hi){ double s = 0, w = 0; for(int i = 1; i <= h->GetNbinsX(); i++){ double x = h->GetBinCenter(i); if(x > hi) break; s += x*h->GetBinContent(i); w += h->GetBinContent(i); } return w > 0 ? s/w : 0; }
double neffOf(TH1D *h){ double a = 0, b = 0; for(int i = 1; i <= h->GetNbinsX(); i++){ a += h->GetBinContent(i); b += pow(h->GetBinError(i), 2); } return b > 0 ? a*a/b : 0; }
void scanSigma(TFile *fD, TFile *fM){
  const double W[5][2] = {{80,100},{120,150},{150,200},{200,300},{300,500}};
  printf("\nsigma scan (fit edge from the nominal templates):\nwindow   ");
  for(int k = 0; k <= 10; k++) printf("  %.3f        ", 0.001*k); printf("\n");
  for(auto &w : W){
    TH1D *d = range05(projWin(fD, hName, w[0], w[1]), Form("ds_%.0f", w[0]));
    const double hE = lightTailEdge(buildTemplates(fM, w[0], w[1]));
    printf("%3.0f-%3.0f ", w[0], w[1]);
    for(int k = 0; k <= 10; k++){ const double sg = 0.001*k;
      Tpl t = buildTemplates(fM, w[0], w[1], 1.0, 0, k == 0 ? -1. : sg);
      TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + bGSShiftNominal()));
      std::vector<TH1D*> v; FitRes r = fitNominal(d, b, t, fitLo, hE, &v); double p = purityFull(r, v, 1, d, fitLo, hE);
      printf("  %.3f (%5.1f)", p, r.chi2); }
    printf("\n");
  }
}
void diagLightSource_PF_pp(bool doScan = false){
  setJetCollection("PFJets");
  RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  printf("data %s\nMC   %s\naxis sigma nominal %.4f\n", gSystem->BaseName(dataPath), gSystem->BaseName(mcPath), axisSigmaNominal);
  const double W[5][2] = {{80,100},{120,150},{150,200},{200,300},{300,500}};
  const double sig[3] = {axisSigmaNominal, -1., 0.010};
  if(doScan){ scanSigma(fD, fM); return; }
  printf("window   Ndata  MCtruthB  NeffB   NeffL | sigma   hiEdge  purity        chi2/ndf  <l>   <b>  | <data>\n");
  for(auto &w : W){
    const double lo = w[0], hi = w[1];
    TH1D *d = range05(projWin(fD, hName, lo, hi), Form("d_%.0f", lo));
    double nB, nL; { TH1D *b = projWin(fM, Form("%s_bJets_T0", hName), lo, hi); TH1D *l = projWin(fM, Form("%s_uJets_T0", hName), lo, hi);
      for(const char *f : {"d","s","g"}){ TH1D *x = projWin(fM, Form("%s_%sJets_T0", hName, f), lo, hi); l->Add(x); delete x; } nB = neffOf(b); nL = neffOf(l); delete b; delete l; }
    for(int k = 0; k < 3; k++){
      Tpl t = buildTemplates(fM, lo, hi, 1.0, 0, sig[k]);
      double hE = k == 0 ? lightTailEdge(t) : lightTailEdge(buildTemplates(fM, lo, hi));   // edge from the nominal templates, as the systematics
      TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + bGSShiftNominal()));
      std::vector<TH1D*> v; FitRes r = fitNominal(d, b, t, fitLo, hE, &v); double e, p = purityFull(r, v, 1, d, fitLo, hE, &e);
      if(k == 0) printf("%3.0f-%3.0f  %6.0f   %.3f   %6.0f  %6.0f |", lo, hi, d->Integral(), t.truthB, nB, nL);
      else printf("%42s|", "");
      printf(" %s   %.1f   %.3f+-%.3f   %5.1f/%-3d  %.2f  %.2f | %.2f\n", sig[k] < 0 ? "none  " : Form("%.4f", sig[k]), hE, p, e, r.chi2, r.ndf, meanIn(t.l, hE), meanIn(b, hE), meanIn(d, hE));
    }
  }
}
