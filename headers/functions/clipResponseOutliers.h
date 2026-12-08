#pragma once
// Clip single-event weight outliers in a fine response matrix (reco x, gen y).
// Created 2026-10-08 for the muon-tagged b-jet responses (PYTHIA, PYTHIA+HYDJET).
//
// Why: with the pThat weights, a low-pThat event carries a weight hundreds of
// times that of the events filling high reco pT. One such event matched to a
// reco jet far above its gen pT (e.g. 30-50% PbPb: reco 162.5 / gen 37.5 GeV,
// one entry, 33% of all reco 150-200 GeV b jets) then dominates its reco
// column. Once the truth axis reaches below 50 GeV, such entries enter the
// unfolding and drag the result (-13% at 150-200 GeV in 30-50%).
//
// Rule: per reco column, the typical per-entry weight is the ENTRY-weighted
// median of w = e^2/c over the column's cells (n_eff = c^2/e^2 entries each).
// Weighting by content would let the outlier set its own median. A cell whose
// w exceeds kCap x that median is scaled down to w = kCap x median: content and
// error scale together, so its n_eff is kept and only its weight is clipped.
// kCap = 100 (the PF b chain): pThat weights legitimately span ~10-50x within a
// column, so 10 clipped 20-36% of the central matrices; 100 clips only the
// isolated entries (5 cells in 0-10%, 1 in 10-30%, 3 in 30-50%, none in 50-80%
// or pp), the worst at 1455x.
// Returns the number of clipped cells; the clipped fraction of the matrix is
// printed when verbose.

#include <vector>
#include <algorithm>
#include <cstdio>
#include "TH2D.h"

inline int clipResponseOutliers(TH2D *h, double kCap = 100., bool verbose = true, const char *tag = "")
{
  int nClip = 0; double removed = 0., total = 0.;
  for(int ix = 1; ix <= h->GetNbinsX(); ix++){
    std::vector<std::pair<double, double>> wn;   // per-entry weight, entries
    double nTot = 0.;
    for(int iy = 0; iy <= h->GetNbinsY() + 1; iy++){
      double c = h->GetBinContent(ix, iy), e = h->GetBinError(ix, iy);
      total += c > 0. ? c : 0.;
      if(c <= 0. || e <= 0.) continue;
      double n = c*c/(e*e); wn.push_back({e*e/c, n}); nTot += n;
    }
    if(wn.size() < 3) continue;
    std::sort(wn.begin(), wn.end());
    double acc = 0., med = wn.back().first;
    for(auto &p : wn){ acc += p.second; if(acc >= 0.5*nTot){ med = p.first; break; } }
    const double cap = kCap*med;
    for(int iy = 0; iy <= h->GetNbinsY() + 1; iy++){
      double c = h->GetBinContent(ix, iy), e = h->GetBinError(ix, iy);
      if(c <= 0. || e <= 0.) continue;
      double w = e*e/c; if(w <= cap) continue;
      double s = cap/w;
      if(verbose) printf("    clip %s: reco %6.1f gen %6.1f  n_eff %5.2f  w = %6.0f x column median -> %.0f x\n",
                         tag, h->GetXaxis()->GetBinCenter(ix), h->GetYaxis()->GetBinCenter(iy), c*c/(e*e), w/med, kCap);
      removed += c*(1. - s);
      h->SetBinContent(ix, iy, c*s); h->SetBinError(ix, iy, e*s);
      nClip++;
    }
  }
  if(verbose) printf("  clipResponseOutliers %s: %d cells clipped (cap %.0f x column median), %.3f%% of the matrix content removed\n",
                     tag, nClip, kCap, total > 0. ? 100.*removed/total : 0.);
  return nClip;
}
