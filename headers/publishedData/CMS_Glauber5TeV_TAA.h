// CMS Glauber <T_AA> for 5.02 TeV PbPb (2018), mb^-1, with absolute and relative uncertainties, copied 2026-12-01
// from the CMS TWiki https://twiki.cern.ch/twiki/bin/viewauth/CMS/Glauber5TeVPbPbNewParameters (CMS internal), as
// given by the user ("new" parameters, Loizides, Kamin, d'Enterria, PRC 97 (2018) 054910; no TWiki page of the "old"
// parameters, PHOBOS Glauber, Loizides, Nagle, Steinberg, has been found). The COMMON T_AA table of
// compareSpectra_vsCMS_PF.C (both our and CMS HIN-18-014 per-T_AA spectra). Consistent with the 5% slices of
// CMS_ZYield_5p02TeV.h (Ncoll / 67.6 mb) within 0.3% for 0-10, 10-30, 30-50, 50-80%.
#ifndef CMS_GLAUBER5TEV_TAA_H
#define CMS_GLAUBER5TEV_TAA_H
#include <cstdio>
#include <cmath>
namespace glauber5TeV {
  struct Row { double lo, hi, taa, err, errPct; };
  const Row table[] = {
    {0, 5, 25.70, 0.47, 1.8},     {0, 10, 23.05, 0.42, 1.8},     {0, 20, 18.72, 0.36, 1.9},     {0, 30, 15.42, 0.30, 2.0},
    {0, 50, 10.83, 0.23, 2.1},    {0, 80, 7.048, 0.154, 2.2},    {0, 90, 6.274, 0.137, 2.2},    {0, 100, 5.649, 0.123, 2.2},
    {5, 10, 20.40, 0.40, 2.0},    {10, 15, 16.13, 0.33, 2.1},    {10, 20, 14.39, 0.30, 2.1},    {10, 30, 11.60, 0.26, 2.2},
    {10, 60, 6.494, 0.164, 2.5},  {15, 20, 12.66, 0.28, 2.2},    {20, 25, 9.916, 0.236, 2.4},   {20, 30, 8.798, 0.219, 2.5},
    {20, 40, 6.961, 0.188, 2.7},  {20, 90, 2.717, 0.083, 3.0},   {25, 30, 7.680, 0.203, 2.6},   {30, 35, 5.864, 0.174, 3.0},
    {30, 40, 5.124, 0.159, 3.1},  {30, 50, 3.950, 0.132, 3.3},   {30, 90, 1.704, 0.062, 3.6},   {30, 100, 1.464, 0.051, 3.5},
    {35, 40, 4.385, 0.145, 3.3},  {40, 45, 3.228, 0.119, 3.7},   {40, 50, 2.777, 0.107, 3.8},   {40, 60, 2.076, 0.086, 4.1},
    {40, 90, 1.020, 0.044, 4.3},  {40, 100, 0.8539, 0.0346, 4.0},{45, 50, 2.325, 0.096, 4.1},   {50, 55, 1.634, 0.075, 4.6},
    {50, 60, 1.376, 0.067, 4.9},  {50, 70, 0.9957, 0.0500, 5.0}, {50, 80, 0.7452, 0.0373, 5.0}, {50, 90, 0.5803, 0.0288, 5.0},
    {50, 100, 0.4693, 0.0210, 4.5},{55, 60, 1.118, 0.060, 5.4},  {60, 65, 0.7469, 0.0398, 5.3}, {60, 70, 0.6153, 0.0333, 5.4},
    {60, 80, 0.4298, 0.0226, 5.3},{65, 70, 0.4838, 0.0270, 5.6}, {70, 75, 0.3032, 0.0166, 5.5}, {70, 80, 0.2442, 0.0122, 5.0},
    {70, 90, 0.1650, 0.0077, 4.7},{70, 100, 0.1184, 0.0041, 3.5},{75, 80, 0.1852, 0.0084, 4.5}, {80, 85, 0.1088, 0.0047, 4.4},
    {80, 90, 0.08577, 0.00356, 4.2},{80, 100, 0.05555, 0.00293, 5.3},{85, 90, 0.06273, 0.00262, 4.2},{90, 95, 0.03296, 0.00379, 12.},
    {90, 100, 0.02532, 0.00375, 15.},{95, 100, 0.01768, 0.00375, 21.}
  };
  const int nRow = sizeof(table)/sizeof(Row);
  // <T_AA> of the class [lo, hi] %; negative (with a message) if the table has no such row
  inline double taa(double lo, double hi, double *err = nullptr){
    for(int i = 0; i < nRow; i++) if(std::fabs(table[i].lo - lo) < 1e-6 && std::fabs(table[i].hi - hi) < 1e-6){
      if(err) *err = table[i].err; return table[i].taa; }
    printf("glauber5TeV::taa: no row %g-%g%%\n", lo, hi); return -1.;
  }
}
#endif
