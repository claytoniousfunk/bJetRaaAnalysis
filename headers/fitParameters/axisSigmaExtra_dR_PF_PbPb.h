#pragma once
// Extra jet-axis smearing of the PYTHIA+HYDJET PF b and c templates, per class
// (0-10, 10-30, 30-50, 50-80%) and jet-pT window, from the muon-jet DeltaR tune
// (src/plots/bPurity/tuneAxisSmear_dR_PF_PbPb.C). Used by axisSigmaExtraFor() in
// caloJetBPurityFit_PbPb.h when useDRAxisSigma is set.
// PLACEHOLDER (2026-10-09): all zero, i.e. the nominal is unchanged, until the tune
// has been validated. Regenerate with the tune macro.
const int axSigDRNWin = 5;
const double axSigDREdges[axSigDRNWin + 1] = {80., 100., 120., 150., 200., 300.};
const double axSigDR[4][axSigDRNWin]    = {{0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}};
const double axSigDRErr[4][axSigDRNWin] = {{0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}};
