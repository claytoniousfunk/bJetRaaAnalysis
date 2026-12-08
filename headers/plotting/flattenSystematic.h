// Replace a per-source relative systematic with its mean over the populated
// bins when it shows no trend with jet pT: a line in log(pT) must beat a
// constant in an F-test at 5% to be kept bin by bin. A source that only jumps
// up and down from bin to bin is template or data statistics riding on the
// variation, not a pT dependence, and binning it keeps every upward
// fluctuation (conservative) and every downward one (optimistic) at random.
//
// Bins with content <= 0 are left alone and do not enter the fit; at least
// three populated bins are needed. Returns true if the histogram was
// flattened; mean and F are reported either way.
#ifndef FLATTEN_SYSTEMATIC_H
#define FLATTEN_SYSTEMATIC_H

#include "TH1D.h"
#include "TMath.h"
#include <vector>
#include <cmath>

// F(1, n-2) critical values at 5%, n-2 = 1..10
inline double fCrit5pct(int dof)
{
  static const double f[10] = {161.4, 18.51, 10.13, 7.71, 6.61, 5.99, 5.59, 5.32, 5.12, 4.96};
  if(dof < 1) return 1e9;
  if(dof > 10) return 4.5;
  return f[dof-1];
}

inline bool flattenIfNoTrend(TH1D *h, double &mean, double &F, int bLo = 1, int bHi = -1)
{
  if(bHi < 0) bHi = h->GetNbinsX();
  std::vector<double> x, y;
  for(int b = bLo; b <= bHi; b++){
    double v = h->GetBinContent(b);
    if(v <= 0.) continue;
    x.push_back(std::log(h->GetBinCenter(b))); y.push_back(v);
  }
  const int n = x.size();
  mean = 0.; F = 0.;
  if(n < 3) return false;
  double sx = 0., sy = 0., sxx = 0., sxy = 0.;
  for(int i = 0; i < n; i++){ sx += x[i]; sy += y[i]; sxx += x[i]*x[i]; sxy += x[i]*y[i]; }
  mean = sy/n;
  double den = n*sxx - sx*sx;
  double slope = den > 0. ? (n*sxy - sx*sy)/den : 0., icpt = mean - slope*sx/n;
  double ssFlat = 0., ssLin = 0.;
  for(int i = 0; i < n; i++){ ssFlat += (y[i] - mean)*(y[i] - mean); double r = y[i] - icpt - slope*x[i]; ssLin += r*r; }
  if(ssLin <= 0.) return false;                 // a perfect line: a trend
  F = TMath::Max(0., (ssFlat - ssLin)/(ssLin/(n - 2)));   // roundoff on an already-flat series
  if(F > fCrit5pct(n - 2)) return false;        // the line is significantly better: keep the trend
  for(int b = bLo; b <= bHi; b++) if(h->GetBinContent(b) > 0.) h->SetBinContent(b, mean);
  return true;
}

#endif
