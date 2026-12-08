// pp PF b purity on the mu5 scans (2026-10-29, user: "run the bpurity fits with the new mu5 scans").
// Driver only: runs fitPtRelCSVv2Cut_pp_PF.C (the nominal CSVv2-cut purity, P = P_tag f_pass / eps_b,
// with the ptRel-only fit of all jets beside it) on the 2026-10-29 mu5 pp SingleMuon and PYTHIA DiJet
// scans: HLT_HIL3Mu5_NHitQ10, hybridSoft muon ID, muon pT 7-15 GeV, no mu12 trigger-efficiency
// correction; the pp scan weights each Mu5-triggered event by its prescale (_mu5PrescaleWeighted). Same windows, templates, axis
// smearing (the mu12-tuned axisSigmaPPPFFor table) and likelihood as the nominal.
//
// Outputs carry _mu5 after the fit tag, so the nominal mu12 results are not overwritten:
//   rootFiles/bPurityResults/ptRelCSVv2Cut_PF_pp_fit<max>_mu5.root
//   figures/bPurity/PFJets_pp/csvV2_2D/{cutPurity,cutFits_<wp>,cutPurity_wp0p90_summary}_fit<max>_mu5.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'fitPtRelCSVv2Cut_pp_PF_mu5.C(5.0)'
#include "fitPtRelCSVv2Cut_pp_PF.C"

void fitPtRelCSVv2Cut_pp_PF_mu5(double fitMax = 5.0){
  p2d::dataName = "rootFiles/scanningOuput/pp/pp_SingleMuon_manualJEC_mu5_pTmu-7to15_hybridSoft_deltaR-40_jetTrkMaxFilter_WDecayFilter_mu5PrescaleWeighted_2026-10-29.root";
  p2d::mcName = "rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu5_pTmu-7to15_hybridSoft_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-29.root";
  p2d::inputTag = "_mu5";
  fitPtRelCSVv2Cut_pp_PF(fitMax);
}
