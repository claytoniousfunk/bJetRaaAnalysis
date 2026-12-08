// Remove single-event weight outliers from a weighted 1D distribution before
// taking its moments (2026-11-03).
//
// WHY. The pp PYTHIA DiJet response scans (pThat > 15, cross-section weights)
// hold a handful of low-pThat events with a 115-215 GeV gen jet whose matched
// reco jet carries only 15-35% of it. Each carries a weight 250 to 47 000 times
// the median per-entry weight of its gen-pT bin, so one event owns 50-95% of
// the bin's sum of w^2 and moves its mean and standard deviation: the pp
// JES / JER jumps at 160-170, 200-210 and 210-220 GeV. The scan's pThat
// correlation filter cuts on the leading RECO jet / pThat and so cannot see a
// gen jet that reconstructs low. Clean fix: a gen-jet / pThat filter in the
// scan, which needs a rescan.
//
// RULE. In each bin, w_eff = err^2 / content is the mean weight of its entries
// and content^2 / err^2 its effective number of entries. A bin with fewer than
// maxNeff effective entries and w_eff above kMax times the median w_eff over the
// populated bins is emptied. On the 2026-09-21 response scans genuine tail bins
// stay below 103 x the median and the outliers start at 250 x; PYTHIA+HYDJET
// has no bin above 30 x, so kMax = 200 changes nothing there.
//
// Returns the number of bins emptied; their fraction of the sum of weights is
// added to *removedFrac if given.
#pragma once
#include "TH1D.h"
#include <vector>
#include <algorithm>
#include <cmath>

inline int removeWeightOutliers(TH1D *h, double kMax = 200., double maxNeff = 3., double *removedFrac = nullptr)
{
  std::vector<double> w;
  double sw = 0.;
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const double c = h->GetBinContent(i), e = h->GetBinError(i);
    if(c > 0. && e > 0.){ w.push_back(e*e/c); sw += c; }
  }
  if(w.size() < 3) return 0;
  std::nth_element(w.begin(), w.begin() + w.size()/2, w.end());
  const double med = w[w.size()/2];
  int n = 0; double cut = 0.;
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const double c = h->GetBinContent(i), e = h->GetBinError(i);
    if(!(c > 0. && e > 0.)) continue;
    if(c*c/(e*e) < maxNeff && e*e/c > kMax*med){ cut += c; h->SetBinContent(i, 0.); h->SetBinError(i, 0.); n++; }
  }
  if(n > 0){
    // recompute the stored statistics from the remaining bins, or GetMean / GetStdDev keep the old ones
    h->ResetStats();
    if(removedFrac) *removedFrac += cut/sw;
  }
  return n;
}
