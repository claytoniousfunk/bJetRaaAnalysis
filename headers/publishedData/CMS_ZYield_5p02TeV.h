// N_Z from PUBLISHED CMS Z-boson measurements at 5.02 TeV, converted to the
// number of Z bosons in our data sets with the luminosity (2026-11-09, user:
// "fully get away from my own Z-boson measurements").
//
// NOMINAL since 2026-11-09 (user). Read by inclusiveJetsPerZSys_PF.C,
// bJetChain_caloJets_PbPb.C and bJetsPerZSys_PF_PbPb.C (PFJets mode). Environment
// BJET_NZ_SOURCE=own = our own Z->mumu count (the nominal until 2026-11-09), every
// output then carries _ownNZ (pubZ::tag()). The _pubNZ files of 2026-11-09 are the
// same published-N_Z results under the earlier opt-in name.
//
// PbPb  CMS, PRL 127 (2021) 102002, arXiv:2103.14089, HEPData ins1915909 v3
//       Table 4: Y = N_Z / (N_MB T_AA) [nb], Z/gamma* -> l+l- (mu and e
//       combined, BLUE), 60 < m_ll < 120 GeV, |y_Z| < 2.1, corrected for
//       efficiency AND acceptance. 1.696 nb^-1, 11.78e9 MB events in 0-90%.
//       The corrected Z count of a 5% slice is recovered exactly as
//         N_Z = Y x T_AA x N_MB x 0.05,   T_AA = Ncoll(slice) / 67.6 mb
//       (67.6 mb = the sigma_NN the paper's Table A.1 implies: Ncoll / T_AA;
//       the slice Ncoll average to the Table A.1 bins). T_AA therefore cancels:
//       no Glauber dependence. N_MB is scaled to our data set by lumiAA / 1.696.
//       The published 70-90% bin is used for 70-80% (ours stops at 80%).
// pp    CMS, JHEP 04 (2025) 162, arXiv:2408.03744: sigma(pp -> Z) B(Z -> l+l-)
//       = 669 +- 2 (stat) +- 6 (syst) +- 13 (lumi) pb, 60-120 GeV, TOTAL phase
//       space, 2017 data, 298 +- 6 pb^-1. Put into the PbPb phase space with
//       fYpp = the fraction of those Z bosons at |y_Z| < 2.1:
//         N_Z(pp) = 669 pb x fYpp x lumiPP
//       fYpp = 0.763 +- 0.010 from Pythia 8 (2026-11-09,
//       tools/computeZRapidityFraction_pythia.py, 500k events per PDF set):
//       NNPDF3.1 NNLO 0.7631 (nominal); NLO / NNLO sets CTEQ66, NNPDF2.3,
//       NNPDF3.1, NNPDF3.1sx span 0.759-0.765 (+-0.003). LO matrix element
//       with ISR: its fiducial acceptance (pT > 25, |eta| < 2.4) is 0.481-0.485
//       against the published 0.478, so 1.2% relative (0.009) is assigned for
//       the missing higher orders; total +-0.010. Its acceptance inside |y_Z| <
//       2.1 (pT > 20) is 0.69 against the PbPb paper's 0.68. fYpp sets the
//       pp-vs-PbPb scale of every class (1.3% per 0.01). Was a 0.77 +- 0.04
//       estimate from the papers' acceptances before.
//
// Luminosity: the absolute calibration cancels, since each paper's corrected
// count is rescaled by our / their luminosity of the same data. What does NOT
// cancel is which luminosity our JET samples actually processed: the PbPb
// HardProbes list is ~2.2% short of SingleMuon (memory: dataset-lumi-crosscheck).
// lumiAA / lumiPP should become the processed-lumisection values of the jet
// data sets; until then the golden totals below.
//
// Uncertainties (pubZ::relUnc*):
//   PbPb  Y stat. (uncorrelated between published bins) (+) Y syst. (taken
//         fully correlated between the bins of a range). The published syst.
//         includes the 1.3% N_MB uncertainty, which cancels for a count: kept,
//         conservative.
//   pp    stat. (+) syst. of sigma = 0.95%; fYpp separately (relUncFy, 1.3%).
#ifndef CMS_ZYIELD_5P02TEV_H
#define CMS_ZYIELD_5P02TEV_H

#include <cmath>
#include <cstdlib>
#include <cstdio>
#include "TString.h"

namespace pubZ {

inline bool enabled(){
  const char *e = std::getenv("BJET_NZ_SOURCE");
  if(e && TString(e) != "own" && TString(e) != "published" && TString(e) != "") printf("pubZ: BJET_NZ_SOURCE=%s unknown, using the published N_Z\n", e);
  return !(e && TString(e) == "own");
}
inline const char* tag(){ return enabled() ? "" : "_ownNZ"; }

// ---- PbPb, HEPData ins1915909 v3 Table 4 (YAML values; stat / syst absolute, nb)
const int    NBin = 8;
const double binLo[NBin]  = {0, 5, 10, 20, 30, 40, 50, 70};
const double binHi[NBin]  = {5, 10, 20, 30, 40, 50, 70, 90};
const double Y[NBin]      = {0.470, 0.481, 0.479, 0.477, 0.466, 0.438, 0.436, 0.360};
const double Ystat[NBin]  = {0.007, 0.008, 0.006, 0.008, 0.010, 0.012, 0.014, 0.033};
const double Ysyst[NBin]  = {0.016, 0.017, 0.017, 0.018, 0.020, 0.022, 0.028, 0.036};
const double sigmaNNTaa   = 67.6;          // mb: Ncoll / T_AA of the paper's Table A.1
const double nMB090Paper  = 11.78e9;       // MB events, 0-90%
const double lumiAAPaper  = 1.696;         // nb^-1
// Glauber <Ncoll> of the 5% slices 0-5 ... 75-80% (as plotNcollFromNZ_withSys.C)
const double ncollSlice[16] = {1737., 1379., 1090., 856.1, 670.3, 519.1, 396.4, 296.4,
                               218.2, 157.2, 110.5, 75.57, 50.49, 32.70, 20.50, 12.52};

// ---- pp, arXiv:2408.03744 Table 12
const double sigmaPPtot   = 669.;          // pb
const double sigmaPPrel   = std::sqrt(2.*2. + 6.*6.)/669.;   // stat (+) syst; lumi cancels (same data)
const double fYpp         = 0.763;         // Pythia 8, NNPDF3.1 NNLO (header)
const double fYppErr      = 0.010;         // PDF spread (+) higher orders

// ---- our data sets
const double lumiAA = 1.696;               // nb^-1  (2026-12-06, user: equal to the published luminosity, lumiAAPaper; was our certified 1.689)
const double lumiPP = 299.49;              // pb^-1  (ppCrossSectionCalculation.C)

inline double nMB100(){ return nMB090Paper/0.9 * lumiAA/lumiAAPaper; }
inline int binOfSlice(int s){   // s = 1..16 (5% slices, 1 = 0-5%)
  const double c = 5.*(s - 1) + 2.5;
  for(int b = 0; b < NBin; b++) if(c >= binLo[b] && c < binHi[b]) return b;
  return -1;
}
// corrected Z count in our PbPb data set, slices sLo..sHi (1-based, inclusive)
inline double nzSlices(int sLo, int sHi){
  double n = 0.;
  for(int s = sLo; s <= sHi; s++){
    const int b = binOfSlice(s);
    if(b < 0 || s < 1 || s > 16){ printf("pubZ: slice %d outside 0-80%%\n", s); return -1.; }
    n += Y[b] * ncollSlice[s-1]/sigmaNNTaa * 1e-6 * nMB100() * 0.05;   // nb x mb^-1 = 1e-6
  }
  return n;
}
inline double nzPP(){ return sigmaPPtot * fYpp * lumiPP; }
// relative uncertainty of nzSlices(sLo, sHi): stat uncorrelated between published bins, syst correlated
inline double relUncSlices(int sLo, int sHi){
  double w[NBin] = {0.}, tot = 0.;
  for(int s = sLo; s <= sHi; s++){ const int b = binOfSlice(s); if(b < 0) continue; const double x = Y[b]*ncollSlice[s-1]; w[b] += x; tot += x; }
  if(tot <= 0.) return 0.;
  double st2 = 0., sy = 0.;
  for(int b = 0; b < NBin; b++){ if(w[b] <= 0.) continue; const double f = w[b]/tot; st2 += pow(f*Ystat[b]/Y[b], 2); sy += f*Ysyst[b]/Y[b]; }
  return std::sqrt(st2 + sy*sy);
}
inline double relUncPP(){ return sigmaPPrel; }
// 2026-12-06 (user): the f_y uncertainty is NEGLIGIBLE and not propagated (pubZAcc = 0); BJET_FY_UNC=1 restores 1.3%
inline double relUncFy(){ const char *e = std::getenv("BJET_FY_UNC"); return (e && TString(e) == "1") ? fYppErr/fYpp : 0.; }

} // namespace pubZ

#endif
