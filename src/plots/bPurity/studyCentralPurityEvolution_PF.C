// Why does the central b purity fall so fast with jet pT? (2026-10-09 study)
// Nominal PF PbPb fit (caloJetBPurityFit_PbPb.h) varied one ingredient at a time,
// in fine jet-pT windows, for 0-10%, 10-30% and 50-80%; pp for reference
// (studyCentralPurityEvolution_PF_pp is not needed: pp is flat).
//   nominal        as the chain (fake-ptRel fixed component, smeared-pp light with
//                  sigma fitted per window, light+c 0.98 edge)
//   edge4          fit edge fixed at 4.0 GeV in every window
//   noFake         fake-ptRel component off
//   sigFreeze      light-template axis sigma frozen at the 0-10% 100-120 GeV value
//                  in every window (sigmaShift), instead of refitted per window
//   moment         a fit-free estimate: (<data> - <l+c>) / (<b> - <l+c>), means over
//                  0-edge, data with the fake component subtracted by its fixed share
// Also printed: the means themselves and the fitted sigma.
// Usage, from src/plots/bPurity/:  root -l -b -q studyCentralPurityEvolution_PF.C
#include "RooMsgService.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

namespace scp {
double meanTo(TH1D *h, double hi){ double s = 0, w = 0; for(int i = 1; i <= h->GetNbinsX(); i++){ double x = h->GetBinCenter(i); if(x > hi) break; s += x*h->GetBinContent(i); w += h->GetBinContent(i); } return w > 0 ? s/w : 0; }
double purity(TH1D *d, const Tpl &t, double edge){
  TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + bGSShiftNominal()));
  std::vector<TH1D*> v; FitRes r = fitNominal(d, b, t, fitLo, edge, &v);
  double p = purityFull(r, v, 1, d, fitLo, edge) * fakeKeepFrac();
  delete b; return p;
}
} // namespace scp
using namespace scp;

void studyCentralPurityEvolution_PF(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  TFile *fD = TFile::Open(dataPathPbPb); PHFiles ph; if(!fD || !openPH(ph)){ printf("ERROR: inputs\n"); return; }
  const std::vector<std::pair<double,double>> W = {{80,90},{90,100},{100,110},{110,120},{120,135},{135,150},{150,175},{175,200},{200,250},{250,300}};
  const double sigFreezeVal = fitAxisSigma(ph, 0, 100., 120.);
  printf("sigma frozen at %.4f (0-10%%, 100-120 GeV)\n", sigFreezeVal);
  for(int c : {0, 1, 3}){
    printf("\n===== PbPb %s =====\n  window   Ndata  sigma  edge | nominal  edge4  noFake  sigFreeze | moment | <data>  <b>   <l+c>\n", clsName[c]);
    for(auto &w : W){
      const double lo = w.first, hi = w.second;
      TH1D *d = dataWin(fD, c, lo, hi); if(!d || !fittable(d)){ printf("  %3.0f-%3.0f not fittable\n", lo, hi); continue; }
      Tpl t = buildTemplatesPbPb(ph, c, lo, hi); const double edge = lightTailEdge(t);
      const double sig = fitAxisSigma(ph, c, lo, hi);
      const double pN = purity(d, t, edge), pE = purity(d, t, 4.0);
      // fake component off
      fakePtRelSubMode = 0; TH1D *d0 = dataWin(fD, c, lo, hi); const double pF = purity(d0, t, edge); fakePtRelSubMode = 1; delete d0;
      d = dataWin(fD, c, lo, hi);   // restore the window's fake template
      // light sigma frozen
      Tpl tf = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 0, lightNeffMinNominal, nullptr, nullptr, sigFreezeVal - sig);
      const double pS = purity(d, tf, edge);
      // moment estimate, fake subtracted by its fixed share
      TH1D *dm = (TH1D*) d->Clone("dm"); dm->SetDirectory(nullptr);
      if(activeFakeTpl) dm->Add(activeFakeTpl, -1.);
      TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + bGSShiftNominal()));
      const double mD = meanTo(dm, edge), mB = meanTo(b, edge), mL = meanTo(t.lc, edge);
      const double pM = (mB - mL) != 0. ? (mD - mL)/(mB - mL) : 0.;
      printf("  %3.0f-%3.0f %6.0f  %.4f  %.1f | %.3f   %.3f  %.3f   %.3f     | %.3f  | %.3f  %.3f  %.3f\n", lo, hi, d->Integral(), sig, edge, pN, pE, pF, pS, pM, mD, mB, mL);
      delete dm; delete b;
    }
  }
}
