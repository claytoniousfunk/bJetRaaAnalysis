#pragma once
// LIDO model jet R_AA (Ke, Wang et al.), 5.02 TeV Pb+Pb, R = 0.2, |y| < 2.1, as
// drawn against the ATLAS b-jet R_AA in Figure 10 of arXiv:2204.13530v2
// (Eur. Phys. J. C 83 (2023) 438). Two bands, b-jets and light-jets ("LIDO model
// light-jets"; ATLAS compares it with their inclusive jets).
// PDF: ~/Documents/nuclear/Literature/HIN-23-008/2204.13530v2.pdf
//
// EXTRACTED FROM THE VECTOR FIGURE, 2026-10-15 -- no HEPData record exists for the
// ATLAS paper (INSPIRE 2663988) or for the LIDO papers. tools/extractATLAS_LIDO_fig10.py
// reads page 22 through `mutool draw -F trace`: axes calibrated from the tick
// marks (residual <= 0.001 in R_AA), each band is one filled polygon whose
// vertices are the model's nodes. Expect ~0.002 precision.
//
// Band width = the medium-coupling parameter mu_min: 1.3 piT (lower edge, more
// suppression) to 1.8 piT (upper edge), per the caption. The edges are kept by
// identity; in 50-80% they touch near 150 GeV. The figure also draws the band
// to the frame edges (72 and 296 GeV); those clip points are dropped, so the
// band covers 75-260 GeV. Treat it as a band, not a central value +- error.
// Centrality classes are ATLAS's, not ours.

#include "TGraph.h"

namespace lidoRAA {

const int    nCls = 3;
const char  *clsLabel[nCls] = {"0-20%", "20-50%", "50-80%"};
const double clsLo[nCls] = {0., 20., 50.};
const double clsHi[nCls] = {20., 50., 80.};
const int    nPt = 11;
const double pt[nPt] = {75, 85, 95, 105, 115, 130, 150, 170, 190, 220, 260};

const double b_mu13[nCls][nPt] = {
  {0.621, 0.630, 0.636, 0.640, 0.643, 0.645, 0.646, 0.645, 0.644, 0.640, 0.633},
  {0.760, 0.762, 0.764, 0.765, 0.765, 0.766, 0.767, 0.768, 0.768, 0.766, 0.761},
  {0.949, 0.955, 0.961, 0.965, 0.969, 0.974, 0.977, 0.973, 0.968, 0.960, 0.946}};
const double b_mu18[nCls][nPt] = {
  {0.668, 0.677, 0.683, 0.687, 0.690, 0.693, 0.694, 0.694, 0.692, 0.687, 0.679},
  {0.802, 0.809, 0.814, 0.817, 0.819, 0.820, 0.819, 0.817, 0.813, 0.805, 0.794},
  {0.972, 0.976, 0.979, 0.980, 0.981, 0.980, 0.977, 0.976, 0.974, 0.966, 0.949}};
const double light_mu13[nCls][nPt] = {
  {0.381, 0.397, 0.410, 0.423, 0.434, 0.449, 0.466, 0.479, 0.491, 0.504, 0.518},
  {0.553, 0.566, 0.578, 0.588, 0.598, 0.610, 0.624, 0.636, 0.646, 0.657, 0.668},
  {0.816, 0.823, 0.830, 0.836, 0.840, 0.846, 0.851, 0.855, 0.856, 0.857, 0.856}};
const double light_mu18[nCls][nPt] = {
  {0.435, 0.450, 0.464, 0.476, 0.487, 0.501, 0.517, 0.530, 0.541, 0.554, 0.566},
  {0.604, 0.616, 0.627, 0.636, 0.645, 0.656, 0.668, 0.678, 0.685, 0.694, 0.702},
  {0.848, 0.854, 0.859, 0.863, 0.866, 0.870, 0.874, 0.876, 0.877, 0.877, 0.874}};

// b-jet / light-jet R_AA ratio, the LIDO band of Figure 11 (page 23, compared there
// with the ATLAS b / inclusive R_AA ratio), extracted 2026-10-15 by the same script
// with argument fig11 (calibration residual <= 0.004). Same nodes as above. The
// band is the same-mu_min ratio of the Figure 10 bands: upper edge = 1.3 piT
// (b_mu13 / light_mu13), lower = 1.8 piT, checked to 0.001 at 0-20% 75 GeV and
// 50-80% 150 GeV. Read off the figure, not recomputed, so it carries ATLAS's
// own drawing; the edges never cross.
const double bOverLight_mu18[nCls][nPt] = {
  {1.535, 1.503, 1.473, 1.445, 1.419, 1.384, 1.344, 1.309, 1.280, 1.242, 1.201},
  {1.326, 1.312, 1.298, 1.284, 1.270, 1.251, 1.227, 1.205, 1.186, 1.160, 1.131},
  {1.145, 1.143, 1.140, 1.136, 1.132, 1.126, 1.118, 1.111, 1.104, 1.094, 1.082}};
const double bOverLight_mu13[nCls][nPt] = {
  {1.630, 1.588, 1.549, 1.514, 1.481, 1.438, 1.389, 1.348, 1.313, 1.269, 1.223},
  {1.373, 1.346, 1.321, 1.299, 1.280, 1.256, 1.229, 1.207, 1.189, 1.166, 1.139},
  {1.163, 1.160, 1.157, 1.155, 1.154, 1.151, 1.147, 1.143, 1.137, 1.126, 1.110}};

// band as a closed TGraph, to draw with "F" (lower edge forward, upper edge back)
// usage: TGraph *g = lidoRAA::band(lidoRAA::b_mu13[i], lidoRAA::b_mu18[i]);
inline TGraph *band(const double *lo, const double *hi) {
  TGraph *g = new TGraph(2 * nPt);
  for (int i = 0; i < nPt; i++) {
    g->SetPoint(i, pt[i], lo[i]);
    g->SetPoint(2 * nPt - 1 - i, pt[i], hi[i]);
  }
  return g;
}

} // namespace lidoRAA
