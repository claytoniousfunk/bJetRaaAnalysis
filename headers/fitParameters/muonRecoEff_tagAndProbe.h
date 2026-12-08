#pragma once
// Muon reco + tight-ID efficiency from Z -> mu mu tag and probe in DATA,
// the "all" step (any muon object -> analysis tight ID), probe pT > 15 GeV,
// |eta| < 2.0, same-sign background subtraction. Measured by
// src/muonReconstructionEfficiencyCalculator/muonTagAndProbeEfficiency.C on
//   PbPb  rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_muonTagAndProbe.root
//         (2026-10-04 scan of the fresh HISingleMuon forest), hiBin ranges
//         0-20 / 20-60 / 60-100 / 100-160 for the four coarse classes
//   pp    rootFiles/scanningOuput/pp/pp_HighEGJet_tnp.root (2026-10-01)
// Systematic: the shift under the sideband subtraction. The PbPb sample is
// muon triggered, so its values are biased up by at most ~0.005-0.015 in
// central events (scan header); pp is jet triggered.
//
// Replaces the simulation values (tight | gen: 0.8627 / 0.9069 / 0.9856 /
// 0.9778, pp 0.9708) in the N_Z normalization from 2026-10-04. The two
// differ by 11% in 0-10% and 6% in 10-30%; the data show no central drop.
// Re-run the macro and update if the inputs change.
const double muonRecoEffTnP[4]     = {0.9573, 0.9673, 0.9709, 0.9776};   // 0-10, 10-30, 30-50, 50-80
const double muonRecoEffTnPStat[4] = {0.0027, 0.0018, 0.0027, 0.0050};
const double muonRecoEffTnPSyst[4] = {0.0151, 0.0044, 0.0046, 0.0025};
const double muonRecoEffTnPPP      = 0.9638;
const double muonRecoEffTnPPPStat  = 0.0011;
const double muonRecoEffTnPPPSyst  = 0.0011;
