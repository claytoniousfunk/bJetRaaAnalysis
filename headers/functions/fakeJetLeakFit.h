// Smooth combinatorial-jet subtraction for the PbPb MinBias leg (2026-10-21, user).
//
// The mixed-event fake estimate carries a flat leakage of real-jet leading fragments (about
// 3% x MinBias, makeFakeJetFile_leakSub.C) and, wherever it is mostly leakage (outside 0-10%,
// and in 0-10% above ~100 GeV), slice-to-slice statistical spikes of up to 10% from a handful of
// mixed-event entries (studyFakeFractionVsCent_PF.C). The genuine combinatorial fraction falls
// steeply and smoothly with pT and centrality. So the subtracted rate is a FIT:
//   q(pT)  = (fake - leak x MinBias) / MinBias, per event, on the bins of fitEdges (NOT floored:
//            negative fluctuations must pull the fit down where the estimate is noise)
//   f(pT)  = exp(a + b pT), chi2 fit over 60-140 GeV; a bin with no mixed-event entries gets the
//            error of one entry
//   fake_subtracted(pT) = f(pT) x MinBias(pT), on the MinBias binning; extrapolated above 140 GeV
// var = +1 / -1 returns f +- its 1 sigma band from the fit covariance (floored at 0).
//
// Shared by inclusiveJetsPerZSys_PF.C (all classes, coarse and slice modes) and
// src/plots/jetPt/pseudoJets/makeFakeJetFile_leakSubFit.C (the file calculateJetsPerZ.cc reads),
// so the two subtract the same thing.
#pragma once
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TFitResult.h"
#include "TMath.h"
#include <cmath>

namespace fakeleakfit {
const double fitEdges[] = {60, 65, 70, 75, 80, 85, 90, 95, 100, 110, 120, 140};
const int    nFitE = sizeof(fitEdges)/sizeof(fitEdges[0]) - 1;
const double fitLo = 60., fitHi = 140.;
}

// fake and mb: per event, same binning. pars (optional): a, b, chi2, ndf.
inline TH1D* fakeLeakFit(TH1D *fake, TH1D *mb, double leak, int var, const char *name, double *pars = nullptr){
  namespace fl = fakeleakfit;
  // one-entry error: the smallest nonzero bin error of the estimate in the fit range
  double eOne = 0.;
  for(int b = 1; b <= fake->GetNbinsX(); b++){
    const double x = fake->GetBinCenter(b), e = fake->GetBinError(b);
    if(x > fl::fitLo && x < fl::fitHi && e > 0. && (eOne == 0. || e < eOne)) eOne = e;
  }
  TGraphErrors g;
  for(int k = 0; k < fl::nFitE; k++){
    double f = 0., f2 = 0., m = 0., m2 = 0.;
    for(int b = 1; b <= mb->GetNbinsX(); b++){
      const double x = mb->GetBinCenter(b); if(x < fl::fitEdges[k] || x > fl::fitEdges[k+1]) continue;
      f += fake->GetBinContent(b); f2 += pow(fake->GetBinError(b), 2);
      m += mb->GetBinContent(b);   m2 += pow(mb->GetBinError(b), 2);
    }
    if(m <= 0.) continue;
    if(f2 <= 0.) f2 = eOne*eOne;
    const double q = (f - leak*m)/m;
    const double e = sqrt(f2 + leak*leak*m2)/m;
    const int n = g.GetN(); g.SetPoint(n, 0.5*(fl::fitEdges[k] + fl::fitEdges[k+1]), q); g.SetPointError(n, 0., e);
  }
  TF1 fn(Form("%s_fn", name), "exp([0] + [1]*x)", fl::fitLo, fl::fitHi);
  // start from the two lowest points (log of a positive value, else a small fraction)
  double y0 = g.GetN() > 0 ? g.GetY()[0] : 0.1, y1 = g.GetN() > 1 ? g.GetY()[g.GetN()-1] : 1e-3;
  y0 = TMath::Max(y0, 1e-4); y1 = TMath::Max(y1, 1e-6);
  const double b0 = (log(y1) - log(y0))/(fl::fitHi - fl::fitLo - 10.);
  fn.SetParameters(log(y0) - b0*(fl::fitLo + 2.5), TMath::Min(b0, -0.005));
  fn.SetParLimits(1, -1., 0.);   // falling
  TFitResultPtr r = g.Fit(&fn, "Q0NS");
  const double a = fn.GetParameter(0), bb = fn.GetParameter(1);
  double caa = 0., cab = 0., cbb = 0.;
  if(r.Get() && r->CovMatrixStatus() > 0){ caa = r->CovMatrix(0, 0); cab = r->CovMatrix(0, 1); cbb = r->CovMatrix(1, 1); }
  if(pars){ pars[0] = a; pars[1] = bb; pars[2] = fn.GetChisquare(); pars[3] = fn.GetNDF(); }
  TH1D *o = (TH1D*) mb->Clone(name); o->SetDirectory(nullptr); o->Reset();
  for(int b = 1; b <= o->GetNbinsX(); b++){
    const double x = mb->GetBinCenter(b);
    double f = exp(a + bb*x);
    if(var != 0){ const double s = f*sqrt(TMath::Max(0., caa + 2.*x*cab + x*x*cbb)); f = TMath::Max(0., f + var*s); }
    o->SetBinContent(b, f*mb->GetBinContent(b));
    o->SetBinError(b, f*mb->GetBinError(b));
  }
  return o;
}
