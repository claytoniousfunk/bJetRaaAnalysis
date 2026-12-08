#pragma once
// ATLAS b-jet R_AA, Pb+Pb 5.02 TeV (2018, 1.4 nb^-1) / pp (2017, 260 pb^-1),
// anti-kt R = 0.2, |y| < 2.1, muon-tagged b jets. arXiv:2204.13530v2,
// Eur. Phys. J. C 83 (2023) 438, Figure 10 (filled points).
// PDF: ~/Documents/nuclear/Literature/HIN-23-008/2204.13530v2.pdf
//
// EXTRACTED FROM THE VECTOR FIGURE, 2026-10-08 -- the paper has no table of
// these values and no HEPData record was on disk. tools/extractATLAS_bJetRAA_fig10.py
// reads page 22 through `mutool draw -F trace`: each panel's axes are calibrated
// from its tick marks and labels (linear fit, residual <= 0.001 in R_AA and
// 0.000 GeV), the value is the b-jet marker centre, stat. the E1 bar segments
// leaving the marker, syst. the coloured box. Expect ~0.002 precision. Replace
// with HEPData (INSPIRE record of arXiv:2204.13530) when it is downloaded.
//
// Bins: 80.7 / 95.0 / 113.4 / 142.3 / 200 / 290 GeV (80.7-95.0 and 113.4-142.3
// quoted in the text; markers sit at the bin centres). Statistical errors are
// symmetric; systematic boxes are asymmetric. normLo/Hi: the box at unity,
// <T_AA> (Table 1: 0.96 / 2.8 / 7.2%) and luminosity, not in the point errors;
// the inclusive jets carry an identical box.
//
// INCLUSIVE jets (open points of the same figure, added 2026-10-08): same bins,
// grey systematic boxes. Their statistical bars are hidden inside the markers,
// so only an upper bound is known: inclStatBelow = the marker radius, 0.023.

namespace atlasBRAA {

const int    nCls = 3;
const char  *clsLabel[nCls] = {"0-20%", "20-50%", "50-80%"};
const int    nPt = 5;
const double ptEdges[nPt + 1] = {80.7, 95.0, 113.4, 142.3, 200.0, 290.0};

const double raa[nCls][nPt] = {
  {0.555, 0.587, 0.601, 0.750, 0.645},
  {0.635, 0.801, 0.913, 0.944, 0.908},
  {0.873, 0.878, 0.918, 1.035, 0.988}};
const double stat[nCls][nPt] = {
  {0.035, 0.041, 0.054, 0.109, 0.276},
  {0.045, 0.065, 0.096, 0.172, 0.258},
  {0.090, 0.132, 0.178, 0.339, 0.384}};
const double sysHi[nCls][nPt] = {
  {0.056, 0.048, 0.043, 0.106, 0.100},
  {0.062, 0.083, 0.073, 0.143, 0.105},
  {0.103, 0.141, 0.097, 0.100, 0.108}};
const double sysLo[nCls][nPt] = {
  {0.068, 0.062, 0.049, 0.127, 0.109},
  {0.085, 0.130, 0.112, 0.171, 0.112},
  {0.156, 0.175, 0.113, 0.088, 0.109}};
const double normLo[nCls] = {0.982, 0.969, 0.932};
const double normHi[nCls] = {1.018, 1.031, 1.068};

const double inclRaa[nCls][nPt] = {
  {0.450, 0.491, 0.522, 0.563, 0.624},
  {0.628, 0.668, 0.701, 0.741, 0.777},
  {0.873, 0.911, 0.905, 0.933, 0.951}};
const double inclSysHi[nCls][nPt] = {
  {0.021, 0.024, 0.026, 0.030, 0.039},
  {0.020, 0.022, 0.024, 0.028, 0.031},
  {0.013, 0.013, 0.012, 0.012, 0.012}};
const double inclSysLo[nCls][nPt] = {
  {0.020, 0.023, 0.025, 0.029, 0.041},
  {0.019, 0.020, 0.023, 0.026, 0.029},
  {0.013, 0.013, 0.013, 0.013, 0.011}};
const double inclStatBelow = 0.023;

} // namespace atlasBRAA
