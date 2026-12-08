// Data-driven prior for the Bayesian b-jet unfolding (2026-10-07).
//
// The muon-tagged b spectra in data are steeper than the MC truth of the
// responses (quenching, and the central purity falling with pT): about a
// pT^-1 tilt in 0-10%. With the wide central resolution the Bayes unfolding at
// the closure-optimum N is then not converged: a realistic tilt-1.0 closure left
// 0-10% at +17% (80-100 GeV) and -8% (150-200 GeV) (src/unfoldTest, logs in
// figures/fullChain_PF_MBcaloMatched/11_unfoldingStudy). The fix: weight the
// FINE response's gen rows by w(g) = (g/100)^-k, so the prior and the
// within-bin gen shape follow the data, with k fitted iteratively -- unfold,
// fit the unfolded / truth ratio of the reweighted matrix with a power law over
// [fitLo, fitHi], add its exponent to k, repeat until it moves by < 0.005.
//
// Users: unfoldBJetSpectrum_caloJets_pp.C and bJetChain_caloJets_PbPb.C (PFJets),
// bJetsPerZSys_PF_PbPb.C (reads k from the chain file).
#pragma once
#include <vector>
#include <functional>
#include <cmath>
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"
#include "TString.h"
#include <cstdlib>
#include <cstdio>

// fine (reco x, gen y) matrix with each gen row scaled by (g/100)^-k
inline TH2D* tiltGenRows(const TH2D *fine, double k, const char *name)
{
  TH2D *o = (TH2D*) fine->Clone(name); o->SetDirectory(nullptr);
  if(k == 0.) return o;
  for(int iy = 1; iy <= o->GetNbinsY(); iy++){
    double g = o->GetYaxis()->GetBinCenter(iy); if(g <= 0.) continue;
    double w = pow(g/100., -k);
    for(int ix = 0; ix <= o->GetNbinsX()+1; ix++){ o->SetBinContent(ix, iy, o->GetBinContent(ix, iy)*w); o->SetBinError(ix, iy, o->GetBinError(ix, iy)*w); }
  }
  return o;
}

// N_opt RULE (2026-11-05, user): the first N at which one more iteration lowers the closure MSE by less
// than plateauFrac (5%) -- the end of the steep fall, not the absolute minimum, which in central PbPb sits
// far out on a nearly flat tail (0-10%: within 10% of the minimum from N = 10 to the minimum at 31).
// mse[i] = MSE at N = i + 1. A rising MSE also stops it.
inline int plateauN(const std::vector<double> &mse, double plateauFrac = 0.05)
{
  for(size_t i = 0; i + 1 < mse.size(); i++) if(mse[i+1] > (1. - plateauFrac)*mse[i]) return (int) i + 1;
  return (int) mse.size();
}

// N_opt RULE SINCE 2026-12-07 (user: "take N_opt to be the minimum of the MSE instead of the plateau idea"):
// the absolute MSE minimum over the scanned N. BJET_NOPT_RULE=plateau = the 5% plateau above (2026-11-05 to 12-07).
inline bool nOptPlateauRule(){
  static int v = -1;
  if(v < 0){ const char *e = std::getenv("BJET_NOPT_RULE"); v = (e && TString(e) == "plateau") ? 1 : 0;
             if(v) printf("N_opt RULE: 5%% MSE plateau (BJET_NOPT_RULE=plateau), not the MSE minimum\n"); }
  return v == 1;
}
inline int minimumN(const std::vector<double> &mse)
{
  int n = 1; for(size_t i = 1; i < mse.size(); i++) if(mse[i] < mse[n-1]) n = (int) i + 1;
  return mse.empty() ? 1 : n;
}
inline int optimalN(const std::vector<double> &mse){ return nOptPlateauRule() ? plateauN(mse) : minimumN(mse); }
inline const char* nOptRuleName(){ return nOptPlateauRule() ? "5% plateau" : "MSE minimum"; }

// CLOSURE TILT (2026-11-05, user): gen rows x (g_c/100)^(+alpha), g_c = g clamped to [40, 500] GeV, as
// unfoldClosureTest.C's distortionWeight: the truth is made HARDER (the data's direction) and the region
// below 40 GeV -- in central PbPb mostly low-pT generator jets pushed above the floor by the underlying
// event, which the measurement hardly constrains -- keeps the simulation's shape. The unclamped
// tiltGenRows reshaped that region and gave a closure that did not converge with N.
inline TH2D* closureTiltRows(const TH2D *fine, double alpha, const char *name)
{
  TH2D *o = (TH2D*) fine->Clone(name); o->SetDirectory(nullptr);
  for(int iy = 1; iy <= o->GetNbinsY(); iy++){
    double g = o->GetYaxis()->GetBinCenter(iy); g = g < 40. ? 40. : (g > 500. ? 500. : g);
    const double w = pow(g/100., alpha);
    for(int ix = 0; ix <= o->GetNbinsX()+1; ix++){ o->SetBinContent(ix, iy, o->GetBinContent(ix, iy)*w); o->SetBinError(ix, iy, o->GetBinError(ix, iy)*w); }
  }
  return o;
}

// DATA-FITTED closure tilt (2026-12-07, user: the closure distortion "should be based on the data/mc difference"):
// the alpha for which the FOLDED, tilted MC (closureTiltRows(R, alpha): gen rows x (g/100)^alpha, g clamped to
// [40, 500]) best reproduces the SHAPE of the measured reco spectrum over [lo, hi]. Chi2 with a free normalization
// (analytic), sigma^2 = data error^2 + (c x MC error)^2, MC reco bins summed into the data bins by their centres;
// scan alpha in [-2, 2] in 0.005 steps. Returns alpha; err = Delta chi2 = 1 half-width, chi2 / ndf at the minimum.
// Switch for the closures: closureAlphaFromData() (BJET_CLOSURE_ALPHA=data).
inline bool closureAlphaFromData(){ static int v = -1; if(v < 0){ const char *e = std::getenv("BJET_CLOSURE_ALPHA"); v = (e && TString(e) == "data") ? 1 : 0;
  if(v) printf("STUDY: closure tilt fitted to the data / MC reco shape (BJET_CLOSURE_ALPHA=data)\n"); } return v == 1; }
inline double recoTiltChi2(const TH2D *R, const TH1D *data, double alpha, double lo, double hi, int *ndf = nullptr)
{
  TH2D *P = closureTiltRows(R, alpha, "rtcP");
  TH1D *f = P->ProjectionX("rtcF", 0, P->GetNbinsY() + 1); f->SetDirectory(nullptr);
  std::vector<double> d, ed, m, em;
  for(int b = 1; b <= data->GetNbinsX(); b++){
    const double bl = data->GetBinLowEdge(b), bh = bl + data->GetBinWidth(b);
    if(bl < lo - 1e-6 || bh > hi + 1e-6 || data->GetBinContent(b) <= 0. || data->GetBinError(b) <= 0.) continue;
    double s = 0., e2 = 0.;
    for(int j = 1; j <= f->GetNbinsX(); j++){ const double c = f->GetBinCenter(j); if(c > bl && c < bh){ s += f->GetBinContent(j); e2 += pow(f->GetBinError(j), 2); } }
    if(s <= 0.) continue;
    d.push_back(data->GetBinContent(b)); ed.push_back(data->GetBinError(b)); m.push_back(s); em.push_back(sqrt(e2));
  }
  delete P; delete f;
  double c = 0., chi2 = 0.;
  for(int it = 0; it < 5; it++){   // normalization: weighted least squares, weights refreshed with the MC error at c
    double num = 0., den = 0.;
    for(size_t i = 0; i < d.size(); i++){ const double w = 1./(ed[i]*ed[i] + c*c*em[i]*em[i]); num += w*d[i]*m[i]; den += w*m[i]*m[i]; }
    c = num/den;
  }
  for(size_t i = 0; i < d.size(); i++) chi2 += pow(d[i] - c*m[i], 2)/(ed[i]*ed[i] + c*c*em[i]*em[i]);
  if(ndf) *ndf = (int) d.size() - 2;
  return chi2;
}
inline double fitRecoTilt(const TH2D *R, const TH1D *data, double lo, double hi, double *err = nullptr, double *chi2ndf = nullptr, bool verbose = true, const char *tag = "")
{
  double best = 0., cMin = 1e30; std::vector<std::pair<double,double>> sc;
  for(double a = -2.; a <= 2. + 1e-9; a += 0.005){ const double c = recoTiltChi2(R, data, a, lo, hi); sc.push_back({a, c}); if(c < cMin){ cMin = c; best = a; } }
  double aLo = best, aHi = best;
  for(auto &p : sc){ if(p.second <= cMin + 1.){ aLo = std::min(aLo, p.first); aHi = std::max(aHi, p.first); } }
  int ndf = 0; recoTiltChi2(R, data, best, lo, hi, &ndf);
  if(err) *err = 0.5*(aHi - aLo);
  if(chi2ndf) *chi2ndf = ndf > 0 ? cMin/ndf : 0.;
  if(verbose) printf("  %s data-fitted closure tilt over reco %.0f-%.0f GeV: alpha = %+.3f +- %.3f, chi2 / ndf %.1f / %d (alpha 0: %.1f, alpha 0.3: %.1f)\n",
                     tag, lo, hi, best, 0.5*(aHi - aLo), cMin, ndf, recoTiltChi2(R, data, 0., lo, hi), recoTiltChi2(R, data, 0.3, lo, hi));
  return best;
}

// unfoldFn(fineReweighted, truthOut) returns the unfolded counts on the analysis
// axis and sets truthOut to the (untruncated) truth of the same matrix, same axis.
// Returns the fitted k; the power-law fit is weighted by the unfolded relative
// errors, over bins with low edge >= fitLo and high edge <= fitHi that are filled.
inline double fitPriorTilt(const TH2D *fine, std::function<TH1D*(TH2D*, TH1D*&)> unfoldFn,
                           double fitLo = 80., double fitHi = 300., int maxIt = 8, bool verbose = false)
{
  double k = 0.;
  for(int it = 0; it < maxIt; it++){
    TH2D *rw = tiltGenRows(fine, k, "priorTiltTmp");
    TH1D *truth = nullptr;
    TH1D *U = unfoldFn(rw, truth);
    double sw = 0., sx = 0., sy = 0., sxx = 0., sxy = 0.;
    for(int b = 1; b <= U->GetNbinsX(); b++){
      double lo = U->GetBinLowEdge(b), hi = lo + U->GetBinWidth(b);
      if(lo < fitLo - 1e-6 || hi > fitHi + 1e-6) continue;
      double u = U->GetBinContent(b), t = truth->GetBinContent(b), e = U->GetBinError(b);
      if(u <= 0. || t <= 0. || e <= 0.) continue;
      double x = log(0.5*(lo + hi)/100.), y = log(u/t), w = pow(u/e, 2);
      sw += w; sx += w*x; sy += w*y; sxx += w*x*x; sxy += w*x*y;
    }
    delete U; delete truth; delete rw;
    double den = sw*sxx - sx*sx;
    if(sw <= 0. || den <= 0.) break;
    double slope = (sw*sxy - sx*sy)/den;   // ratio ~ g^slope -> extra weight g^slope -> k -= slope
    if(verbose) printf("    prior tilt iteration %d: k = %.3f, residual slope %.3f\n", it, k, slope);
    k -= slope;
    if(fabs(slope) < 0.005) break;
  }
  return k;
}
