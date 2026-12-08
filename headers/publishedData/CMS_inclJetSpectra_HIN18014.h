// CMS inclusive-jet spectra, R = 0.4, |eta| < 2, 5.02 TeV, 2015 DATA (PbPb 404 ub^-1, pp 27.4 pb^-1, abstract of
// arXiv:2102.13080; corrected 2026-12-01, this line said 2018 PbPb / 2017 pp), HIN-18-014,
// JHEP 05 (2021) 284, HEPData ins1848440 Figure 5-3, copied 2026-11-19. Units nb/GeV:
// pp d2sigma/dpT deta, PbPb (1 / <T_AA> N_evt) d2N/dpT deta. -1 = not published.
// Rows: pp, 0-10, 10-30, 30-50, 50-90 pct. Errors symmetric: stat, sys, global (normalization).
#ifndef CMS_INCLJETSPECTRA_HIN18014_H
#define CMS_INCLJETSPECTRA_HIN18014_H
namespace cmsHIN18014 {
  const int nSys = 5, nPt = 5;
  const char* const sysLabel[nSys] = {"pp", "0-10%", "10-30%", "30-50%", "50-90%"};
  const double ptEdges[nPt + 1] = {200, 250, 300, 400, 500, 1000};
  const double val[nSys][nPt] = {
    {0.0264, 0.0071, 0.00156, 0.000231, 1.24e-05},
    {-1, -1, -1, 0.000162, 9.2e-06},
    {-1, -1, 0.00111, 0.000161, 1.02e-05},
    {-1, 0.00553, 0.00132, -1, -1},
    {0.0212, 0.0058, 0.00129, -1, -1}
  };
  const double stat[nSys][nPt] = {
    {0.0001, 0, 1e-05, 5e-06, 5e-07},
    {0, 0, 0, 8e-06, 8e-07},
    {0, 0, 2e-05, 8e-06, 9e-07},
    {0, 0.00011, 4e-05, 0, 0},
    {0.0004, 0.0002, 7e-05, 0, 0}
  };
  const double sys[nSys][nPt] = {
    {0.0038, 0.0011, 0.00026, 4.2e-05, 2.4e-06},
    {0, 0, 0, 2.4e-05, 1.6e-06},
    {0, 0, 0.00019, 2.8e-05, 1.7e-06},
    {0, 0.00085, 0.00023, 0, 0},
    {0.0037, 0.0011, 0.00026, 0, 0}
  };
  const double global[nSys][nPt] = {
    {0.0006, 0.0002, 4e-05, 5e-06, 3e-07},
    {0, 0, 0, 1.6e-05, 9e-07},
    {0, 0, 6e-05, 8e-06, 5e-07},
    {0, 0.00014, 3e-05, 0, 0},
    {0.0004, 0.0001, 2e-05, 0, 0}
  };
  // Table 1 of the paper (ref. [54], Loizides et al.): <Ncoll> and <T_AA> (mb^-1) for 0-10, 10-30, 30-50, 50-90%.
  // Ncoll / T_AA = 70 mb (ours: 67.6 mb, CMS_ZYield_5p02TeV.h). Their 50-90% Ncoll 30.8 is 21-24% BELOW
  // the mean of the CMS 2018 Glauber 5% slices we use (39.2, 80-90% extrapolated; 38.0 with 80-90% = 0).
  const double ncoll[nSys - 1] = {1630., 805., 267., 30.8};
  const double taa[nSys - 1]   = {23.2, 11.5, 3.82, 0.440};
}
#endif
