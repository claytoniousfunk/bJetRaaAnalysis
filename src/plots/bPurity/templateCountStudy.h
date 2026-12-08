#pragma once
// Shared row of the 2-vs-3-template study (2026-10-08): include AFTER
// caloJetBPurityFit_pp.h or caloJetBPurityFit_PbPb.h. For one window: the c-vs-light
// shape test, the 2-template fit (b, light+c; 1 parameter), the 3-template fit
// (b, c, light; 2 parameters) with the c share free and with the c multiplier
// Gaussian-constrained (sigma tcCMultSigma), and the adaptive choice.
#include <cstdio>
const double tcPCut = 0.05, tcCMultSigma = 0.5;
struct TCRow { double p2 = 0, e2 = 0, p3f = 0, e3f = 0, p3c = 0, e3c = 0, pAd = 0, eAd = 0; bool three = false; CLShape sh; };
inline TCRow templateCountRow(const char *tag, double lo, double hi, TH1D *d, const Tpl &t, double gsShift, double edge)
{
  TCRow R;
  TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + gsShift));
  FitRes r2 = doFit(d, {b, t.lc}, fitLo, edge);
  R.p2 = purityFull(r2, {b, t.lc}, 1, d, fitLo, edge, &R.e2);
  const int b1 = d->FindBin(fitLo + 1e-6), b2 = d->FindBin(edge - 1e-6);
  R.sh = clShapeTest(t, fitLo, edge, d->Integral(b1, b2)*(1. - r2.fb), b);
  CLExtra xf, xc;
  FitRes r3f = doFitCL(d, b, t.c, t.l, cShareOfLC(t), fitLo, edge, &xf);
  R.p3f = purityFull(r3f, {b, t.c, t.l}, 1, d, fitLo, edge, &R.e3f);
  FitRes r3c = doFitCL(d, b, t.c, t.l, cShareOfLC(t), fitLo, edge, &xc, tcCMultSigma);
  R.p3c = purityFull(r3c, {b, t.c, t.l}, 1, d, fitLo, edge, &R.e3c);
  R.three = R.sh.pMix < tcPCut;   // c distinct from every b + light mixture (see clShapeTest)
  R.pAd = R.three ? R.p3c : R.p2; R.eAd = R.three ? R.e3c : R.e2;
  printf("%-4s %3.0f-%3.0f %7.0f | %5.1f/%-2d p=%.3f | mix a=%.2f %5.1f/%-2d p=%.3f %-2s | %.3f+-%.3f %5.1f/%-2d | %.3f+-%.3f c/nonb %.2f(MC %.2f) corr %+.2f %5.1f | %.3f+-%.3f m %.2f+-%.2f %5.1f | %.3f+-%.3f\n",
         tag, lo, hi, d->Integral(), R.sh.chi2, R.sh.ndf, R.sh.p, R.sh.aMix, R.sh.chi2Mix, R.sh.ndfMix, R.sh.pMix, R.three ? "3" : "2",
         R.p2, R.e2, r2.chi2, r2.ndf, R.p3f, R.e3f, xf.rc, cShareOfLC(t), xf.corr, r3f.chi2, R.p3c, R.e3c, xc.m, xc.em, r3c.chi2, R.pAd, R.eAd);
  delete b;
  return R;
}
inline void templateCountHeader()
{
  printf("decision: c distinct from every b + light mixture (mix p-value < %.2f) -> 3 templates (c multiplier constrained, sigma %.1f), else 2\n", tcPCut, tcCMultSigma);
  printf("sys  window   Ndata | c vs light     | c vs a b + (1-a) light   use | 2 tpl (1 par)          | 3 tpl, c free                                    | 3 tpl, c constrained        | adaptive\n");
}
