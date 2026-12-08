#pragma once
// ATLAS b-jet R_AA / inclusive-jet R_AA, Pb+Pb 5.02 TeV (2018, 1.4 nb^-1) / pp
// (2017, 260 pb^-1), anti-kt R = 0.2, |y| < 2.1, muon-tagged b jets.
// arXiv:2204.13530v2, Eur. Phys. J. C 83 (2023) 438, Figure 11.
// PDF: ~/Documents/nuclear/Literature/HIN-23-008/2204.13530v2.pdf
//
// EXTRACTED FROM THE VECTOR FIGURE, 2026-10-09 (tools/extractATLAS_bOverInclRAA_fig11.py,
// page 23 through `mutool draw -F trace`; axes calibrated from the tick marks,
// residual <= 0.004 in the ratio and 0.000 GeV). The ratio is ATLAS's own, with
// their correlated-uncertainty treatment: the boxes are the systematic, the bars
// the statistical uncertainty. Expect ~0.003 precision. Same bins as Figure 10
// (ATLAS_bJetRAA_2204_13530.h). Replace with HEPData when available (none on
// hepdata.net as of 2026-10-09).

namespace atlasBOverIncl {

const int    nCls = 3;
const char  *clsLabel[nCls] = {"0-20%", "20-50%", "50-80%"};
const int    nPt = 5;
const double ptEdges[nPt + 1] = {80.7, 95.0, 113.4, 142.3, 200.0, 290.0};

const double ratio[nCls][nPt] = {
  {1.233, 1.196, 1.151, 1.334, 1.034},
  {1.011, 1.199, 1.302, 1.275, 1.168},
  {1.000, 0.964, 1.014, 1.110, 1.039}};
const double stat[nCls][nPt] = {
  {0.079, 0.083, 0.103, 0.195, 0.443},
  {0.071, 0.097, 0.137, 0.233, 0.332},
  {0.103, 0.144, 0.197, 0.363, 0.404}};
const double sysHi[nCls][nPt] = {
  {0.120, 0.089, 0.072, 0.184, 0.152},
  {0.092, 0.121, 0.103, 0.191, 0.132},
  {0.116, 0.154, 0.107, 0.106, 0.113}};
const double sysLo[nCls][nPt] = {
  {0.148, 0.114, 0.081, 0.219, 0.164},
  {0.132, 0.194, 0.159, 0.230, 0.138},
  {0.177, 0.190, 0.125, 0.091, 0.110}};

} // namespace atlasBOverIncl
