#pragma once
// PbPb PF light-template axis smearing from the MC CLOSURE (2026-10-21, user's proposal):
// sigma* = the smearing of the pp PYTHIA light at which the purity fit of Asimov
// PYTHIA+HYDJET pseudo-data (the fit's own b and c templates + the stat-enhanced P+H light at
// the DiJet truth fractions) returns the truth; err = RMS over 40 toys of the P+H light
// statistics. From src/plots/bPurity/studyLightSigmaClosure_PF_PbPb.C(3.0, 0.5, 40): nominal
// fit edge 3 GeV, PF binning 0.5 GeV. Used by lightSigmaFor() (caloJetBPurityFit_PbPb.h): the
// NOMINAL light smearing since 2026-10-22 (BJET_PURITY_VARIANT=bcSigma bypasses it, purityVariant.h). -1 = the closure found no crossing
// there (the nominal b + c sigma is used). Classes: the nominal four (slices below); windows
// outside lsWin use the nominal sigma. Regenerate if the fit edge, binning or templates change.
const int lsNWin = 5;
const double lsWin[lsNWin][2] = {{80, 100}, {100, 120}, {120, 150}, {150, 200}, {200, 300}};
const int lsClsSlice[4][2] = {{1, 2}, {3, 6}, {7, 10}, {11, 16}};   // 0-10, 10-30, 30-50, 50-80%
const double lsSigma[4][lsNWin] = {
  {0.0251, 0.0233, 0.0113, 0.0117, 0.0116},   // 0-10%
  {0.0209, 0.0191, 0.0116, 0.0063, 0.0088},   // 10-30%
  {0.0108, 0.0114, 0.0067, 0.0014, 0.0044},   // 30-50%
  {0.0035, 0.0104, 0.0027, -1., 0.0020},   // 50-80%
};
const double lsErr[4][lsNWin] = {
  {0.0039, 0.0029, 0.0033, 0.0023, 0.0016},   // 0-10%
  {0.0023, 0.0019, 0.0016, 0.0024, 0.0018},   // 10-30%
  {0.0032, 0.0034, 0.0030, 0.0016, 0.0014},   // 30-50%
  {0.0035, 0.0026, 0.0016, 0.0000, 0.0011},   // 50-80%
};
