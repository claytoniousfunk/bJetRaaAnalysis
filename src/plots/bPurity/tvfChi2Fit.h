// GLOBAL CHI2 b-purity fit through TVirtualFitter + MIGRAD, the pattern of ROOT's tutorial fit2dHist.C (one user FCN
// summing several histograms with shared parameters), on a p2d::Win (ptRel x CSVv2 cells of all muon-tagged jets).
// Shared by compareTVirtualFitterVsHF_PF.C (4 categories) and the simple surface fit ssurf::psimple with
// BJET_SS_ENGINE=tvf (25 x 25 cells; NOMINAL engine since 2026-11-30, user: "I think we go with TVirtual fitter").
// Model per cell (k, j):  m_kj = N [ f_b B_kj / B + (1 - f_b) (C_kj + L_kj) / (C + L) ]   (c / light at the MC ratio)
// Parameters: N (free normalization) and f_b in [0, 1]. Cells with no data are skipped (sigma = 0), as in the tutorial.
//   withMC = false : sigma^2 = d                                  (the tutorial's chi2, data errors only)
//   withMC = true  : sigma^2 = d + MC variance of the model cell   (template statistics included; the nominal form)
// The f_b error is MIGRAD + HESSE (Delta chi2 = 1).
#ifndef TVF_CHI2_FIT_H
#define TVF_CHI2_FIT_H
#include "TVirtualFitter.h"

namespace tvf {
using namespace p2d;
const Win *gW = nullptr; const double (*gD)[NPR] = nullptr; bool gMC = false; int gNpts = 0;
inline void fcn(Int_t &, Double_t *, Double_t &fval, Double_t *p, Int_t){
  const Win &X = *gW;
  const double tB = X.t[0].tot, tN = X.t[1].tot + X.t[2].tot;
  double chi2 = 0.; gNpts = 0;
  for(int k = 0; k < K; k++) for(int j = 0; j < nFit; j++){
    const double d = gD[k][j];
    if(d <= 0.) continue;   // tutorial: bins with zero error skipped
    const double sB = p[0]*p[1]/tB, sN = p[0]*(1. - p[1])/tN;
    const double m = sB*X.t[0].n[k][j] + sN*(X.t[1].n[k][j] + X.t[2].n[k][j]);
    double v = d;
    if(gMC) v += sB*sB*X.t[0].e2[k][j] + sN*sN*(X.t[1].e2[k][j] + X.t[2].e2[k][j]);
    chi2 += (d - m)*(d - m)/v; gNpts++;
  }
  fval = chi2;
}
struct R { double pur = 0., epur = 0., chi2 = 0.; int ndf = 0, status = -1; };
// fit window X to data[k][j] (default X.d)
inline R fit(const Win &X, bool withMC, const double (*data)[NPR] = nullptr){
  gW = &X; gD = data ? data : X.d; gMC = withMC;
  double nD = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nFit; j++) nD += gD[k][j];
  R r;
  if(nD <= 0. || X.t[0].tot <= 0. || X.t[1].tot + X.t[2].tot <= 0.) return r;
  TVirtualFitter::SetDefaultFitter("Minuit");
  TVirtualFitter *mn = TVirtualFitter::Fitter(0, 2);
  mn->Clear();
  mn->SetParameter(0, "N", nD, 0.01*nD, 0., 0.);
  mn->SetParameter(1, "fb", X.truthB > 0.02 && X.truthB < 0.98 ? X.truthB : 0.5, 0.01, 0., 1.);
  mn->SetFCN(fcn);
  double arg[2] = {-1, 0}; mn->ExecuteCommand("SET PRINT", arg, 1); mn->ExecuteCommand("SET NOWARNINGS", arg, 0);
  arg[0] = 5000; arg[1] = 0.01;
  r.status = (int) mn->ExecuteCommand("MIGRAD", arg, 2);
  mn->ExecuteCommand("HESSE", arg, 1);
  r.pur = mn->GetParameter(1); r.epur = mn->GetParError(1);
  { double p[2] = {mn->GetParameter(0), r.pur}; int np = 2; double f; fcn(np, nullptr, f, p, 0); r.chi2 = f; }
  r.ndf = gNpts - 2;
  return r;
}
} // namespace tvf
#endif
