#include "../../headers/functions/divideByBinwidth.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/fitParameters/muonRecoEff_10pctBins.h"
#include "../../headers/fitParameters/muonRecoEff_tagAndProbe.h"
#include "TVectorD.h"
#include "TSystem.h"
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include <iostream>
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif

bool doFakeJetSubtraction = true;
bool doUnfolding = true;
bool useMinBiasOnly = false;

// fakeJets_leakSubFit.root since 2026-10-21 (user): the mixed-event estimate minus its 3% real-jet
// leakage, as a fraction of MinBias fitted with exp(a + b pT) per class (makeFakeJetFile_leakSubFit.C,
// headers/functions/fakeJetLeakFit.h); fakeJets.root before
// 2026-11-05 (user): the full, unfitted forest-CS estimate (no leakage removal), as inclusiveJetsPerZSys_PF.C
TString fakeJetsPath  = "../../rootFiles/fakeJets/fakeJets_forestCS.root";
// Calo-jet fake estimate, used instead of fakeJetsPath when useCaloJets: the
// PF file above is FastJet on PF candidates and does not describe calo jets.
// Built by src/plots/jetPt/fakeJets/makeCaloFakeJetFile.C from the mixed-event
// tower-level PU subtraction scan. The _plateauRemoved version takes out the
// cell-mixing artifact (real-jet towers copied into the mixed events, a flat
// ~8-12% of the real jet rate) as a constant fraction per class; drop the
// suffix for the uncorrected mixed-event fakes, which over-subtract.
TString fakeJetsPathCalo = "../../rootFiles/fakeJets/fakeJets_caloTowerPUSub.root";
// Per-class jets-per-Z spectra, written by writeJetsPerZSpectra for the R_CP
// macros (src/calculateBJetsPerZ/plotJetsPerZ_CP.C). The jet collection and
// figSuffix() are appended, e.g. ..._caloJets_coarseMuEff.root.
TString outputRootPath = "./rootFiles/JetsPerZ/jetsPerZSpectra";

int N_iter_pp = 1;
int N_iter_C4 = 1;
int N_iter_C3 = 1;
int N_iter_C2 = 1;
int N_iter_C1 = 1;

// scanning files
TFile *file_pp_HighEGJet_jet60, *file_pp_HighEGJet_jet80, *file_pp_HighEGJet_jet100, *file_pp_SingleMuon, *file_pp_MinBias;
TFile *file_PbPb_HardProbes_jet60, *file_PbPb_HardProbes_jet80, *file_PbPb_HardProbes_jet100, *file_PbPb_SingleMuon, *file_PbPb_MinBias;
TFile *file_PYTHIA_response, *file_PH_response;

// pub data files
TFile *f_pubATLAS_C1, *f_pubATLAS_C2, *f_pubATLAS_C3, *f_pubATLAS_C4;
TH1D *h_pubATLAS_C1, *h_pubATLAS_C1_err, *h_pubATLAS_C1_orig;
TH1D *h_pubATLAS_C2, *h_pubATLAS_C2_err, *h_pubATLAS_C2_orig;
TH1D *h_pubATLAS_C3, *h_pubATLAS_C3_err, *h_pubATLAS_C3_orig;
TH1D *h_pubATLAS_C4, *h_pubATLAS_C4_err, *h_pubATLAS_C4_orig;
TH1D *h_pubATLAS_spectra_pp, *h_pubATLAS_spectra_pp_err, *h_pubATLAS_spectra_pp_orig;
TH1D *h_pubATLAS_spectra_C1, *h_pubATLAS_spectra_C1_err, *h_pubATLAS_spectra_C1_orig;
TDirectoryFile *dirATLAS_C1, *dirATLAS_C2, *dirATLAS_C3, *dirATLAS_C4;
TDirectoryFile *dirATLAS_spectra_pp, *dirATLAS_spectra_C1;
TFile *f_pubCMS_C1, *f_pubCMS_C2, *f_pubCMS_C3, *f_pubCMS_C4;
TH1D *h_pubCMS_C1, *h_pubCMS_C1_err, *h_pubCMS_C1_orig;
TH1D *h_pubCMS_C2, *h_pubCMS_C2_err, *h_pubCMS_C2_orig;
TH1D *h_pubCMS_C3, *h_pubCMS_C3_err, *h_pubCMS_C3_orig;
TH1D *h_pubCMS_C4, *h_pubCMS_C4_err, *h_pubCMS_C4_orig;
TDirectoryFile *dirCMS_C1, *dirCMS_C2, *dirCMS_C3, *dirCMS_C4;
TFile *f_pubATLAS_spectra_pp, *f_pubATLAS_spectra_C1;

// loaded histograms
TH1D *h_pp, *h_C4, *h_C3, *h_C2, *h_C1;
TH1D *h_pp_jetMB, *h_C4_jetMB, *h_C3_jetMB, *h_C2_jetMB, *h_C1_jetMB;
TH1D *h_pp_jet60, *h_C4_jet60, *h_C3_jet60, *h_C2_jet60, *h_C1_jet60;
TH1D *h_pp_jet80, *h_C4_jet80, *h_C3_jet80, *h_C2_jet80, *h_C1_jet80;
TH1D *h_pp_jet100, *h_C4_jet100, *h_C3_jet100, *h_C2_jet100, *h_C1_jet100;
TH1D *hiBin_pp, *hiBin_PbPb;
TH1D *h_vz_pp, *h_vz_C4, *h_vz_C3, *h_vz_C2, *h_vz_C1;
TH1D *r_C4, *r_C3, *r_C2, *r_C1;
double N_coll_avg_C4, N_coll_avg_C3, N_coll_avg_C2, N_coll_avg_C1;
TH1D *h_vz_MinBias_C4, *h_vz_MinBias_C3, *h_vz_MinBias_C2, *h_vz_MinBias_C1;
TH1D *h_vz_MinBias_Jet100_C4, *h_vz_MinBias_Jet100_C3, *h_vz_MinBias_Jet100_C2, *h_vz_MinBias_Jet100_C1;
TH1D *h_vz_MinBias_Jet100_withJetAbove130_C4, *h_vz_MinBias_Jet100_withJetAbove130_C3, *h_vz_MinBias_Jet100_withJetAbove130_C2, *h_vz_MinBias_Jet100_withJetAbove130_C1;
double N_evt_MinBias_C4, N_evt_MinBias_C3, N_evt_MinBias_C2, N_evt_MinBias_C1;
double N_evt_MinBias_Jet100_C4, N_evt_MinBias_Jet100_C3, N_evt_MinBias_Jet100_C2, N_evt_MinBias_Jet100_C1;
double N_evt_MinBias_Jet100_withJetAbove130_C4, N_evt_MinBias_Jet100_withJetAbove130_C3, N_evt_MinBias_Jet100_withJetAbove130_C2, N_evt_MinBias_Jet100_withJetAbove130_C1;
double minBiasEquivalentEventConversion_C4, minBiasEquivalentEventConversion_C3, minBiasEquivalentEventConversion_C2, minBiasEquivalentEventConversion_C1;
double triggerLossCorrection_C4, triggerLossCorrection_C3, triggerLossCorrection_C2, triggerLossCorrection_C1;

TH1D *h_dimuonMass_pp, *h_dimuonMass_C4, *h_dimuonMass_C3, *h_dimuonMass_C2, *h_dimuonMass_C1;

TFile *file_fakeJets;
TH1D *h_fakeJets_C4, *h_fakeJets_C3, *h_fakeJets_C2, *h_fakeJets_C1;

TH1D *h_C1_clone, *h_fakeJets_C1_clone, *h_C1_sub, *r_C1_sub;
TH1D *h_C2_clone, *h_fakeJets_C2_clone, *h_C2_sub, *r_C2_sub;
TH1D *h_C3_clone, *h_fakeJets_C3_clone, *h_C3_sub, *r_C3_sub;
TH1D *h_C4_clone, *h_fakeJets_C4_clone, *h_C4_sub, *r_C4_sub;

TCanvas *canv_fakeJets_C1, *canv_fakeJets_C2, *canv_fakeJets_C3, *canv_fakeJets_C4;
TPad *pad_fakeJets_C1_upper, *pad_fakeJets_C1_lower;
TPad *pad_fakeJets_C2_upper, *pad_fakeJets_C2_lower;
TPad *pad_fakeJets_C3_upper, *pad_fakeJets_C3_lower;
TPad *pad_fakeJets_C4_upper, *pad_fakeJets_C4_lower;
TLegend *leg_fakeJets_C1, *leg_fakeJets_C2, *leg_fakeJets_C3, *leg_fakeJets_C4;

TH2D *h_response_pp, *h_response_C4, *h_response_C3, *h_response_C2, *h_response_C1;
TH1D *h_meas_pp, *h_meas_C4, *h_meas_C3, *h_meas_C2, *h_meas_C1;
TH1D *h_truth_pp, *h_truth_C4, *h_truth_C3, *h_truth_C2, *h_truth_C1;

RooUnfoldResponse* response_pp = nullptr;
RooUnfoldResponse* response_C4 = nullptr;
RooUnfoldResponse* response_C3 = nullptr;
RooUnfoldResponse* response_C2 = nullptr;
RooUnfoldResponse* response_C1 = nullptr;

RooUnfoldBayes* unfold_pp = nullptr;
RooUnfoldBayes* unfold_C4 = nullptr;
RooUnfoldBayes* unfold_C3 = nullptr;
RooUnfoldBayes* unfold_C2 = nullptr;
RooUnfoldBayes* unfold_C1 = nullptr;

TH1D *h_pp_unfold, *h_C4_unfold, *h_C3_unfold, *h_C2_unfold, *h_C1_unfold;
// The same spectra on the scan's 5 GeV axis, kept before rebinUnfoldedHistograms
// so a consumer can rebin onto an axis that newAxis does not contain (the b-jet
// axis has 120 and 300). Normalized per Z like the rebinned ones, but counts:
// no pT or eta bin-width division.
TH1D *h_pp_fine, *h_C4_fine, *h_C3_fine, *h_C2_fine, *h_C1_fine;
TLegend *leg;

const int N_edge = 14;
double newAxis[N_edge] = {60,70,80,90,100,110,130,150,180,200,240,280,350,500};

// Reco pT below which neither the data nor the response enter the unfolding.
// Below ~35 GeV the fake-subtracted PbPb spectra are hugely negative (-1e9 to
// -1e10 against ~1e6 at 80 GeV), and the PbPb responses have entries down to
// 5 GeV, so without a floor those bins were unfolded into the analysis range.
// Truth is taken from the untruncated response, so matched jets reconstructed
// below the floor count as inefficiency.  Same treatment as unfoldppData_caloJets.C.
double recoFloor = 60.;   // nominal (nominalFloor(): 70 in MBcaloMatched mode); the 3rd argument of calculateJetsPerZ overrides it

// Z counts for the per-Z normalization. Same definition as the Z-yield checks
// against the published CMS measurement (src/plots/dimuonMass/plotZYieldVsPublished.C,
// src/plots/glauber/plotZYieldOverTAA_vsHEPData.C):
//   PbPb  2026-09-24 ultraFine SingleMuon scan, 5% slices summed into the coarse
//         classes, each slice divided by the muon reco+ID efficiency squared of
//         its 10% class (muonRecoEff_10pctBins.h)
//   pp    2026-05-04 SingleMuon scan, efficiency 0.9708
//   both  opposite-sign, 60 < m_mumu < 120 GeV (the published window)
// The 2026-05-04 PbPb scan used before gives a ~9% different 0-10% vs 50-80%
// dependence and does not reproduce the published centrality shape.
const char  *zCountFilePbPb = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
const double zMassLo = 60., zMassHi = 120.;
// Same-sign background subtraction, OFF by default (2026-10-07): the scaled
// same-sign removes 12-17% of the Zs, mostly the opposite-sign Z/gamma* and FSR
// tails in the out-of-peak region (see plotDimuonMass_sameSignSubtraction_
// coarseCent.C). Nominal N_Z is the plain opposite-sign count; the same-sign
// count is carried as the zBkg systematic in inclusiveJetsPerZSys_caloJets.C.
// When on: the same-sign
// spectrum is scaled so its integral over the out-of-peak region matches the
// opposite-sign one there, then subtracted bin by bin; N_Z is the integral of
// what is left over the full window. The scanned mass axis is only 60-120, so
// the out-of-peak region is the window minus [zPeakLo, zPeakHi]. By
// construction the subtracted shape integrates to zero over the sidebands, so
// N_Z = OS_peak - k*SS_peak with k = OS_side/SS_side. In PbPb k is taken per
// coarse class (the 5% slices have single-digit same-sign counts) and applied
// to each slice before its efficiency correction.
bool subtractSameSignBkg = false;
// With subtractSameSignBkg: true = subtract the same-sign spectrum UNSCALED
// (k = 1), bin by bin, and a bin whose OS - SS is negative counts zero Z
// rather than a negative count -- the definition of the zBkg systematic in
// inclusiveJetsPerZSys_caloJets.C. PbPb bins are summed over the class's 5%
// slices before clamping; each slice then keeps the class's surviving fraction.
bool sameSignUnscaledClamped = true;
const double zPeakLo = 75., zPeakHi = 105.;
// true: the data tag-and-probe efficiencies (muonRecoEff_tagAndProbe.h) replace
// the simulation values below, for pp and the coarse classes. Off (2026-10-04):
// with them the T_AA-normalized Z yield no longer has the published centrality
// shape (ours/published 0.59 in 0-5% to 0.78 at 40-50%, flat at 0.76 with the
// simulation values), so tag and probe is missing a central loss that the
// simulation reproduces. Under study; see plotZYieldOverTAA_vsHEPData.C.
bool useTagAndProbeMuonEff = false;
const double muEffPP = 0.9708;
// true: per-COARSE-class efficiencies (the values used before the 10% header);
// false: per-10%-class, muonRecoEff_10pctBins.h. Changes only N_Z.
bool useCoarseMuonEff = true;
const double muEffCoarse[4] = {0.8627, 0.9069, 0.9856, 0.9778};   // 0-10, 10-30, 30-50, 50-80
// true: normalize PbPb by N_evt * <T_AA> and pp by its luminosity instead of by
// N_Z, giving R_AA = [N_jet^PbPb / (N_evt T_AA)] / [N_jet^pp / L_pp].
//   N_evt = L_PbPb * sigma_PbPb * f_cent  (MinBias-equivalent events)
//   T_AA  = Glauber <Ncoll> / sigma_NN    (sigma_NN = 67.6 mb, the value the
//                                          CMS Z paper's Table A.1 implies)
// The jet spectra are in Jet100-sample units (stitchSamples), so L_PbPb and
// L_pp must be the luminosities of the Jet100 samples -- the analogue of the
// Z normalization's assumption that the Jet100 and SingleMuon samples share
// a luminosity. All quantities in mb / mb^-1.
bool useTAANormalization = false;
const double lumiPbPb_mb  = 1689e3;      // 1689 ub^-1
const double lumiPP_mb    = 299.49e9;    // 299.49 pb^-1 (ppCrossSectionCalculation.C)
const double sigmaPbPb_mb = 7644.;       // 7.644 b
const double sigmaNN_mb   = 67.6;
const double coarseFrac[4]   = {0.10, 0.20, 0.20, 0.30};          // C1..C4
const double coarseNcoll[4]  = {1558., 783.9, 267.0, 50.37};
const double coarseNcollE[4] = {28.,   17.4,  8.9,   2.52};

// PF jets with the calo-match jet ID (requireCaloJetMatch in the scans: a PF
// jet is kept only if an akPu4Calo (PbPb) / ak4Calo (pp) jet lies within
// dR < 0.2). Every sample -- data and both responses -- is a caloJetMatched
// scan of 2026-10-06, so the ID is applied identically on both sides of the
// ratio and in the unfolding. There is no calo-matched Jet60 scan, so pp
// MinBias is normalized directly to Jet80, as PbPb already is (stitchSamples).
// The fake-jet subtraction still uses the all-PF-jet FastJet estimate
// (fakeJetsPath), which is not specific to calo-matched jets.
bool useCaloMatchedPF = false;
// Plain PF everywhere EXCEPT the PbPb MinBias leg, which is the calo-matched
// PF scan (2026-10-06): the calo match is used only as a fake-jet ID where the
// fakes live (MinBias, below the Jet80 stitch window), and the Jet80/Jet100
// legs and pp are plain PF (user, 2026-10-07). The all-PF-jet fake estimate is
// still subtracted from the MinBias leg (its no-subtraction result is the
// fake-jet systematic in inclusiveJetsPerZSys_PF.C). PbPb is unfolded with the
// calo-matched 2026-10-06 PYTHIA+HYDJET response (ultraFine -> classes; was the
// plain-PF 2026-09-21 one until 2026-10-08).
// The calo match keeps >= 98% of MinBias jets above 130 GeV (measureCaloMatchEff.C
// context), so the MinBias -> Jet80 normalisation at 130-170 GeV is unbiased to ~2%.
bool useMBCaloMatched = false;
// Per-class stitch edges from the PF trigger turn-on curves (2026-10-08, user),
// deriveTriggerThresholds_PFJets.C -> src/newFractionCalculation/rootFiles/
// JetsPerZ/triggerThresholds_PFJets.txt: each sample starts where its trigger is
// flat within 2 sigma of 98% of its plateau. Applied in the MBcaloMatched mode
// only; the calo and caloMatchedPF chains keep the fixed 150 / 200 GeV edges.
//   index        pp   0-10%  10-30%  30-50%  50-80%
//   MB -> Jet80  115   140    145     115     120     PbPb: absolute vs MinBias;
//   -> Jet100    140   155    155     140     140     pp: relative (Jet80|Jet60,
//                                                       Jet100|Jet80)
// 30-50% / 50-80% MB -> Jet80 are the floor+erf estimates (chi2/ndf 1.8, 1.1):
// MinBias statistics give no flatness threshold there. The MinBias normalization
// window becomes [MB->Jet80, +40] and the Jet80 -> Jet100 one [->Jet100, 500].
bool useTurnOnStitch = true;
const double turnOnJ80Lo[5]  = {115., 140., 145., 115., 120.};
const double turnOnJ100Lo[5] = {140., 155., 155., 140., 140.};

// Nominal reco floor: 70 GeV in MBcaloMatched mode since 2026-10-08 (user), as
// the PF b-jet unfolding -- at 60 the 0-10% unfolding leaned on the 60-70 GeV
// bin, ~40% fake; 60 elsewhere. Output names carry _recoFloor<N> only when the
// floor differs from this nominal, so the MBcaloMatched file name is unchanged.
double nominalFloor() { return 60.; }   // 2026-11-05 (user): 60 in MBcaloMatched mode too (was 70)

TString figSuffix() {
  TString s = useTagAndProbeMuonEff ? "_tnpMuEff" : (useCoarseMuonEff ? "_coarseMuEff" : "");
  if(subtractSameSignBkg) s += sameSignUnscaledClamped ? "_SSSubUnscaled" : "_SSSub";
  if(useTAANormalization) s = "_TAA";                  // N_Z, hence its eff, unused
  if(useCaloMatchedPF) s = "_caloMatchedPF" + s;
  if(useMBCaloMatched) s = "_MBcaloMatched" + s;
  if(doUnfolding) s += Form("_unfold%diter", N_iter_C1);
  if(fabs(recoFloor - nominalFloor()) > 1e-6) s += Form("_recoFloor%.0f", recoFloor);
  return s;
}

double NZ_pp, NZ_C4, NZ_C3, NZ_C2, NZ_C1;
double NZraw_pp, NZraw_C4, NZraw_C3, NZraw_C2, NZraw_C1;   // before efficiency; effective count N^2/var, for the Poisson error

TH1D *R_C4, *R_C3, *R_C2, *R_C1; // systematics from NZ counts

TCanvas *canv_prime;
TPad *pad_prime;

bool useCaloJets;


void openScanFiles(){


  if(useCaloJets){
    
    file_pp_MinBias = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-29.root");
    file_pp_HighEGJet_jet60 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_caloJets_manualJEC_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root");
    file_pp_HighEGJet_jet80 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root");
    file_pp_HighEGJet_jet100 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root");
    file_pp_SingleMuon = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-5-4.root");


    file_PbPb_MinBias = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_caloJets_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-29_ultraFineCentBins.root");
    file_PbPb_HardProbes_jet60 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet60HLT_mu12_pTmu-15to999_tight_WDecayFilter_2026-3-11.root");
    file_PbPb_HardProbes_jet80 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_HardProbes_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-19.root");
    file_PbPb_HardProbes_jet100 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_HardProbes_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-20.root");
    file_PbPb_SingleMuon = TFile::Open(zCountFilePbPb);
    

    
    file_PYTHIA_response = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_response_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_2026-9-22.root");
    file_PH_response = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-25.root");

  }
  else if(useCaloMatchedPF){
    file_pp_HighEGJet_jet60 = nullptr;   // no calo-matched Jet60 scan
    file_pp_HighEGJet_jet80  = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_manualJEC_caloJetMatched_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-10-6.root");
    file_pp_HighEGJet_jet100 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_manualJEC_caloJetMatched_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-10-6.root");
    file_pp_MinBias          = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_MinBias_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-10-6.root");
    // N_Z does not depend on the jets: same SingleMuon files as the PF chain
    file_pp_SingleMuon = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-5-4.root");

    file_PbPb_HardProbes_jet60 = nullptr;
    file_PbPb_HardProbes_jet80  = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_HardProbes_manualJEC_caloJetMatched_Jet80HLT_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root");
    file_PbPb_HardProbes_jet100 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_HardProbes_manualJEC_caloJetMatched_Jet100HLT_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root");
    file_PbPb_MinBias           = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root");
    file_PbPb_SingleMuon = TFile::Open(zCountFilePbPb);

    // full samples; there is no even/odd split of these yet
    file_PYTHIA_response = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_response_manualJEC_caloJetMatched_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6.root");
    file_PH_response     = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_caloJetMatched_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6_ultraFineCentBins.root");
  }
  else{
    file_pp_HighEGJet_jet60 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_HighEGJet_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_2026-3-10.root");
    file_pp_HighEGJet_jet80 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root");
    file_pp_HighEGJet_jet100 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root");
    //file_pp_SingleMuon = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-3-16.root");
    file_pp_SingleMuon = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-5-4.root");
    file_pp_MinBias = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_MinBias_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-6.root");

    file_PbPb_HardProbes_jet60 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet60HLT_mu12_pTmu-15to999_tight_WDecayFilter_2026-3-11.root");
    file_PbPb_HardProbes_jet80 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-5-5.root");
    file_PbPb_HardProbes_jet100 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-5-5.root");
    file_PbPb_SingleMuon = TFile::Open(zCountFilePbPb);
    file_PbPb_MinBias = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PbPb/latest/PbPb_MinBias_mu12_pTmu-15to999_tight_WDecayFilter_2026-4-8.root");
    //file_PbPb_MinBias = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_noRhoModification_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_sameEventPFClustering_pseudoJetCandPtMin-0.0_2026-8-25_ultraFineCentBins.root");

    file_PYTHIA_response = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_response_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-8-3.root");
    file_PH_response = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/latest/response/PYTHIAHYDJET_response_DiJet_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-4-6_evenEvents.root");
    if(useMBCaloMatched){
      file_PbPb_MinBias = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root");
      // Calo-matched response (2026-10-08, user): the plain-PF 2026-09-21 response
      // left central R_Z ~6-7% high at 80-100 GeV, because the calo match drops
      // 7-14% of genuine 50-80 GeV reco jets in 0-10%. Migration fractions are the
      // same in both; above 80 GeV reco the matrices agree to 1-3%, so this one
      // also serves the plain-PF Jet80/Jet100 part of the spectrum.
      file_PH_response  = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_caloJetMatched_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6_ultraFineCentBins.root");
    }
  }
  
  return;
}

void openPubDataFiles(){

  f_pubATLAS_C1 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1673184-v1-Table_19.root");
  f_pubATLAS_C2 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1673184-v1-Table_20.root");
  f_pubATLAS_C3 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1673184-v1-Table_22.root");
  f_pubATLAS_C4 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1673184-v1-Table_24.root");
  
  f_pubCMS_C1 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1848440-v1-Figure_7-3.root");
  f_pubCMS_C2 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1848440-v1-Figure_7-3.root");
  f_pubCMS_C3 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1848440-v1-Figure_7-3.root");
  f_pubCMS_C4 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1848440-v1-Figure_7-3.root");

  f_pubATLAS_spectra_pp = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1673184-v1-Table_4.root");
  f_pubATLAS_spectra_C1 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData/HEPData-ins1673184-v1-Table_11.root");

  dirATLAS_C1 = (TDirectoryFile*) f_pubATLAS_C1->Get("Table 19");
  dirATLAS_C2 = (TDirectoryFile*) f_pubATLAS_C2->Get("Table 20");
  dirATLAS_C3 = (TDirectoryFile*) f_pubATLAS_C3->Get("Table 22");
  dirATLAS_C4 = (TDirectoryFile*) f_pubATLAS_C4->Get("Table 24");

  dirCMS_C1 = (TDirectoryFile*) f_pubCMS_C1->Get("Figure 7-3");
  dirCMS_C2 = (TDirectoryFile*) f_pubCMS_C2->Get("Figure 7-3");
  dirCMS_C3 = (TDirectoryFile*) f_pubCMS_C3->Get("Figure 7-3");
  dirCMS_C4 = (TDirectoryFile*) f_pubCMS_C4->Get("Figure 7-3");

  dirATLAS_spectra_pp = (TDirectoryFile*) f_pubATLAS_spectra_pp->Get("Table 4");
  dirATLAS_spectra_C1 = (TDirectoryFile*) f_pubATLAS_spectra_C1->Get("Table 11");

  return;
  
}

void stylizeHistograms(TH1D *h0, TH1D *h1, TH1D *h2, TH1D *h3, TH1D *h4){

  double lw  = 2;
  double ms = 2;
  
  h0->SetLineColor(kBlack);
  h0->SetMarkerColor(kBlack);
  h0->SetLineWidth(lw);
  h0->SetMarkerSize(ms);
  h0->SetMarkerStyle(24);
  h0->SetStats(0);
  h0->SetTitle("");

  h4->SetLineColor(kBlack);
  h4->SetMarkerColor(kBlack);
  h4->SetLineWidth(lw);
  h4->SetMarkerSize(ms);
  h4->SetMarkerStyle(33);
  h4->SetStats(0);
  h4->SetTitle("");

  h3->SetLineColor(kBlue-4);
  h3->SetMarkerColor(kBlue-4);
  h3->SetLineWidth(lw);
  h3->SetMarkerSize(ms);
  h3->SetMarkerStyle(21);
  h3->SetStats(0);
  h3->SetTitle("");
  
  h2->SetLineColor(kGreen+2);
  h2->SetMarkerColor(kGreen+2);
  h2->SetLineWidth(lw);
  h2->SetMarkerSize(ms);
  h2->SetMarkerStyle(34);
  h2->SetStats(0);
  h2->SetTitle("");

  h1->SetLineColor(kRed-4);
  h1->SetMarkerColor(kRed-4);
  h1->SetLineWidth(lw);
  h1->SetMarkerSize(ms);
  h1->SetMarkerStyle(47);
  h1->SetStats(0);
  h1->SetTitle("");

  return;

}

void stylizeSystematics(TH1D *h1, TH1D *h2, TH1D *h3, TH1D *h4){

  h1->SetMarkerSize(0);
  h2->SetMarkerSize(0);
  h3->SetMarkerSize(0);
  h4->SetMarkerSize(0);

  double alpha = 0.5;
  h1->SetFillColorAlpha(kRed-4,alpha);
  h2->SetFillColorAlpha(kGreen+2,alpha);
  h3->SetFillColorAlpha(kBlue-4,alpha);
  h4->SetFillColorAlpha(kGray,alpha);

}


void stylizePubHistograms_ATLAS(TH1D *h1, TH1D *h2, TH1D *h3, TH1D *h4){

  double lw  = 2;
  double ms = 2;

  h1->SetLineColor(kRed-4);
  h1->SetMarkerColor(kRed-4);
  h1->SetLineWidth(lw);
  h1->SetMarkerSize(ms);
  h1->SetMarkerStyle(24);
  h1->SetStats(0);
  h1->SetTitle("");

  h2->SetLineColor(kGreen+2);
  h2->SetMarkerColor(kGreen+2);
  h2->SetLineWidth(lw);
  h2->SetMarkerSize(ms);
  h2->SetMarkerStyle(24);
  h2->SetStats(0);
  h2->SetTitle("");

  h3->SetLineColor(kBlue-4);
  h3->SetMarkerColor(kBlue-4);
  h3->SetLineWidth(lw);
  h3->SetMarkerSize(ms);
  h3->SetMarkerStyle(24);
  h3->SetStats(0);
  h3->SetTitle("");

  h4->SetLineColor(kBlack);
  h4->SetMarkerColor(kBlack);
  h4->SetLineWidth(lw);
  h4->SetMarkerSize(ms);
  h4->SetMarkerStyle(24);
  h4->SetStats(0);
  h4->SetTitle("");

}

void stylizePubHistograms_CMS(TH1D *h1, TH1D *h2, TH1D *h3, TH1D *h4){

  double lw  = 2;
  double ms = 2;

  h1->SetLineColor(kRed-4);
  h1->SetMarkerColor(kRed-4);
  h1->SetLineWidth(lw);
  h1->SetMarkerSize(ms);
  h1->SetMarkerStyle(46);
  h1->SetStats(0);
  h1->SetTitle("");

  h2->SetLineColor(kGreen+2);
  h2->SetMarkerColor(kGreen+2);
  h2->SetLineWidth(lw);
  h2->SetMarkerSize(ms);
  h2->SetMarkerStyle(28);
  h2->SetStats(0);
  h2->SetTitle("");

  h3->SetLineColor(kBlue-4);
  h3->SetMarkerColor(kBlue-4);
  h3->SetLineWidth(lw);
  h3->SetMarkerSize(ms);
  h3->SetMarkerStyle(25);
  h3->SetStats(0);
  h3->SetTitle("");

  h4->SetLineColor(kBlack);
  h4->SetMarkerColor(kBlack);
  h4->SetLineWidth(lw);
  h4->SetMarkerSize(ms);
  h4->SetMarkerStyle(27);
  h4->SetStats(0);
  h4->SetTitle("");

}


void buildPubDataHistograms(){

  // ATLAS
  
  h_pubATLAS_C1 = (TH1D*) dirATLAS_C1->Get("Hist1D_y1");
  h_pubATLAS_C1_orig = (TH1D*) dirATLAS_C1->Get("Hist1D_y1");
  h_pubATLAS_C1_err = (TH1D*) dirATLAS_C1->Get("Hist1D_y1_e1plus");
  for(int i = 0; i < h_pubATLAS_C1->GetSize(); i++){
    h_pubATLAS_C1->SetBinContent(i,h_pubATLAS_C1_orig->GetBinContent(i));
    h_pubATLAS_C1->SetBinError(i,h_pubATLAS_C1_err->GetBinContent(i));
  }

  h_pubATLAS_C2 = (TH1D*) dirATLAS_C2->Get("Hist1D_y1");
  h_pubATLAS_C2_orig = (TH1D*) dirATLAS_C2->Get("Hist1D_y1");
  h_pubATLAS_C2_err = (TH1D*) dirATLAS_C2->Get("Hist1D_y1_e1plus");
  for(int i = 0; i < h_pubATLAS_C2->GetSize(); i++){
    h_pubATLAS_C2->SetBinContent(i,h_pubATLAS_C2_orig->GetBinContent(i));
    h_pubATLAS_C2->SetBinError(i,h_pubATLAS_C2_err->GetBinContent(i));
  }

  h_pubATLAS_C3 = (TH1D*) dirATLAS_C3->Get("Hist1D_y1");
  h_pubATLAS_C3_orig = (TH1D*) dirATLAS_C3->Get("Hist1D_y1");
  h_pubATLAS_C3_err = (TH1D*) dirATLAS_C3->Get("Hist1D_y1_e1plus");
  for(int i = 0; i < h_pubATLAS_C3->GetSize(); i++){
    h_pubATLAS_C3->SetBinContent(i,h_pubATLAS_C3_orig->GetBinContent(i));
    h_pubATLAS_C3->SetBinError(i,h_pubATLAS_C3_err->GetBinContent(i));
  }

  h_pubATLAS_C4 = (TH1D*) dirATLAS_C4->Get("Hist1D_y1");
  h_pubATLAS_C4_orig = (TH1D*) dirATLAS_C4->Get("Hist1D_y1");
  h_pubATLAS_C4_err = (TH1D*) dirATLAS_C4->Get("Hist1D_y1_e1plus");
  for(int i = 0; i < h_pubATLAS_C4->GetSize(); i++){
    h_pubATLAS_C4->SetBinContent(i,h_pubATLAS_C4_orig->GetBinContent(i));
    h_pubATLAS_C4->SetBinError(i,h_pubATLAS_C4_err->GetBinContent(i));
  }

  h_pubATLAS_spectra_pp = (TH1D*) dirATLAS_spectra_pp->Get("Hist1D_y1");
  h_pubATLAS_spectra_pp_orig = (TH1D*) dirATLAS_spectra_pp->Get("Hist1D_y1");
  h_pubATLAS_spectra_pp_err = (TH1D*) dirATLAS_spectra_pp->Get("Hist1D_y1_e1plus");
  for(int i = 0; i < h_pubATLAS_spectra_pp->GetSize(); i++){
    h_pubATLAS_spectra_pp->SetBinContent(i,h_pubATLAS_spectra_pp_orig->GetBinContent(i));
    h_pubATLAS_spectra_pp->SetBinError(i,h_pubATLAS_spectra_pp_err->GetBinContent(i));
  }

  h_pubATLAS_spectra_C1 = (TH1D*) dirATLAS_spectra_C1->Get("Hist1D_y1");
  h_pubATLAS_spectra_C1_orig = (TH1D*) dirATLAS_spectra_C1->Get("Hist1D_y1");
  h_pubATLAS_spectra_C1_err = (TH1D*) dirATLAS_spectra_C1->Get("Hist1D_y1_e1plus");
  for(int i = 0; i < h_pubATLAS_spectra_C1->GetSize(); i++){
    h_pubATLAS_spectra_C1->SetBinContent(i,h_pubATLAS_spectra_C1_orig->GetBinContent(i));
    h_pubATLAS_spectra_C1->SetBinError(i,h_pubATLAS_spectra_C1_err->GetBinContent(i));
  }

  // CMS

  h_pubCMS_C1 = (TH1D*) dirCMS_C1->Get("Hist1D_y1");
  h_pubCMS_C1_orig = (TH1D*) dirCMS_C1->Get("Hist1D_y1");
  h_pubCMS_C1_err = (TH1D*) dirCMS_C1->Get("Hist1D_y1_e1plus");
  for(int i = 0; i < h_pubCMS_C1->GetSize(); i++){
    h_pubCMS_C1->SetBinContent(i,h_pubCMS_C1_orig->GetBinContent(i));
    h_pubCMS_C1->SetBinError(i,h_pubCMS_C1_err->GetBinContent(i));
  }

  h_pubCMS_C2 = (TH1D*) dirCMS_C2->Get("Hist1D_y2");
  h_pubCMS_C2_orig = (TH1D*) dirCMS_C2->Get("Hist1D_y2");
  h_pubCMS_C2_err = (TH1D*) dirCMS_C2->Get("Hist1D_y2_e1plus");
  for(int i = 0; i < h_pubCMS_C2->GetSize(); i++){
    h_pubCMS_C2->SetBinContent(i,h_pubCMS_C2_orig->GetBinContent(i));
    h_pubCMS_C2->SetBinError(i,h_pubCMS_C2_err->GetBinContent(i));
  }

  h_pubCMS_C3 = (TH1D*) dirCMS_C3->Get("Hist1D_y3");
  h_pubCMS_C3_orig = (TH1D*) dirCMS_C3->Get("Hist1D_y3");
  h_pubCMS_C3_err = (TH1D*) dirCMS_C3->Get("Hist1D_y3_e1plus");
  for(int i = 0; i < h_pubCMS_C3->GetSize(); i++){
    h_pubCMS_C3->SetBinContent(i,h_pubCMS_C3_orig->GetBinContent(i));
    h_pubCMS_C3->SetBinError(i,h_pubCMS_C3_err->GetBinContent(i));
  }

  h_pubCMS_C4 = (TH1D*) dirCMS_C4->Get("Hist1D_y4");
  h_pubCMS_C4_orig = (TH1D*) dirCMS_C4->Get("Hist1D_y4");
  h_pubCMS_C4_err = (TH1D*) dirCMS_C4->Get("Hist1D_y4_e1plus");
  for(int i = 0; i < h_pubCMS_C4->GetSize(); i++){
    h_pubCMS_C4->SetBinContent(i,h_pubCMS_C4_orig->GetBinContent(i));
    h_pubCMS_C4->SetBinError(i,h_pubCMS_C4_err->GetBinContent(i));
  }


  stylizePubHistograms_ATLAS(h_pubATLAS_C1, h_pubATLAS_C2, h_pubATLAS_C3, h_pubATLAS_C4);
  stylizePubHistograms_CMS(h_pubCMS_C1, h_pubCMS_C2, h_pubCMS_C3, h_pubCMS_C4);

  return;

}

// C1..C4 in this file always mean the coarse classes 0-10/10-30/30-50/50-80%.
// An ultraFineCentBins scan stores 5% slices under the same _C<n> names
// (there C1..C4 = 0-5..15-20%), so for those files the coarse class is
// rebuilt by summing its slices instead of being read by index.
TH1D* getCentHist(TFile *f, const char *base, int c){
  TH1D *h = nullptr;
  if(TString(f->GetName()).Contains("ultraFineCentBins")){
    h = coarseSum1(f, base, c-1, "calcJetsPerZ");
    if(!h) printf("ERROR: %s missing a 5%% slice for %s in %s\n", base, coarseLabel[c-1], f->GetName());
  }
  else{
    f->GetObject(Form("%s_C%d", base, c), h);
    if(!h) printf("ERROR: %s_C%d not found in %s\n", base, c, f->GetName());
  }
  return h;
}

void fetchHistograms(){

  printf("PbPb MinBias centrality: %s\n",
         TString(file_PbPb_MinBias->GetName()).Contains("ultraFineCentBins")
         ? "ultraFine file, merging 5% slices into coarse classes" : "coarse classes read directly");

  file_pp_SingleMuon->GetObject("h_dimuonMass",h_dimuonMass_pp);
  h_dimuonMass_C4 = getCentHist(file_PbPb_SingleMuon, "h_dimuonMass", 4);
  h_dimuonMass_C3 = getCentHist(file_PbPb_SingleMuon, "h_dimuonMass", 3);
  h_dimuonMass_C2 = getCentHist(file_PbPb_SingleMuon, "h_dimuonMass", 2);
  h_dimuonMass_C1 = getCentHist(file_PbPb_SingleMuon, "h_dimuonMass", 1);

  h_vz_MinBias_C4 = getCentHist(file_PbPb_MinBias, "h_vz", 4);
  h_vz_MinBias_C3 = getCentHist(file_PbPb_MinBias, "h_vz", 3);
  h_vz_MinBias_C2 = getCentHist(file_PbPb_MinBias, "h_vz", 2);
  h_vz_MinBias_C1 = getCentHist(file_PbPb_MinBias, "h_vz", 1);

  h_vz_MinBias_Jet100_withJetAbove130_C4 = getCentHist(file_PbPb_MinBias, "h_vz_jet100_withJetAbove130", 4);
  h_vz_MinBias_Jet100_withJetAbove130_C3 = getCentHist(file_PbPb_MinBias, "h_vz_jet100_withJetAbove130", 3);
  h_vz_MinBias_Jet100_withJetAbove130_C2 = getCentHist(file_PbPb_MinBias, "h_vz_jet100_withJetAbove130", 2);
  h_vz_MinBias_Jet100_withJetAbove130_C1 = getCentHist(file_PbPb_MinBias, "h_vz_jet100_withJetAbove130", 1);

  h_vz_MinBias_Jet100_C4 = getCentHist(file_PbPb_MinBias, "h_vz_jet100", 4);
  h_vz_MinBias_Jet100_C3 = getCentHist(file_PbPb_MinBias, "h_vz_jet100", 3);
  h_vz_MinBias_Jet100_C2 = getCentHist(file_PbPb_MinBias, "h_vz_jet100", 2);
  h_vz_MinBias_Jet100_C1 = getCentHist(file_PbPb_MinBias, "h_vz_jet100", 1);

  triggerLossCorrection_C4 = h_vz_MinBias_Jet100_C4->Integral() / h_vz_MinBias_Jet100_withJetAbove130_C4->Integral();
  triggerLossCorrection_C3 = h_vz_MinBias_Jet100_C3->Integral() / h_vz_MinBias_Jet100_withJetAbove130_C3->Integral();
  triggerLossCorrection_C2 = h_vz_MinBias_Jet100_C2->Integral() / h_vz_MinBias_Jet100_withJetAbove130_C2->Integral();
  triggerLossCorrection_C1 = h_vz_MinBias_Jet100_C1->Integral() / h_vz_MinBias_Jet100_withJetAbove130_C1->Integral();

  minBiasEquivalentEventConversion_C4 = h_vz_MinBias_C4->Integral() / h_vz_MinBias_Jet100_C4->Integral();
  minBiasEquivalentEventConversion_C3 = h_vz_MinBias_C3->Integral() / h_vz_MinBias_Jet100_C3->Integral();
  minBiasEquivalentEventConversion_C2 = h_vz_MinBias_C2->Integral() / h_vz_MinBias_Jet100_C2->Integral();
  minBiasEquivalentEventConversion_C1 = h_vz_MinBias_C1->Integral() / h_vz_MinBias_Jet100_C1->Integral();

  h_pp_jet60 = nullptr;
  if(file_pp_HighEGJet_jet60) file_pp_HighEGJet_jet60->GetObject("h_inclRecoJetPt",h_pp_jet60);
  file_pp_HighEGJet_jet80->GetObject("h_inclRecoJetPt",h_pp_jet80);
  file_pp_HighEGJet_jet100->GetObject("h_inclRecoJetPt",h_pp_jet100);
  file_pp_MinBias->GetObject("h_inclRecoJetPt",h_pp_jetMB);

  file_pp_HighEGJet_jet100->GetObject("h_vz",h_vz_pp);

  h_C4_jetMB = getCentHist(file_PbPb_MinBias, "h_inclRecoJetPt", 4);
  h_C3_jetMB = getCentHist(file_PbPb_MinBias, "h_inclRecoJetPt", 3);
  h_C2_jetMB = getCentHist(file_PbPb_MinBias, "h_inclRecoJetPt", 2);
  h_C1_jetMB = getCentHist(file_PbPb_MinBias, "h_inclRecoJetPt", 1);

  h_C4_jet60 = file_PbPb_HardProbes_jet60 ? getCentHist(file_PbPb_HardProbes_jet60, "h_inclRecoJetPt", 4) : nullptr;
  h_C3_jet60 = file_PbPb_HardProbes_jet60 ? getCentHist(file_PbPb_HardProbes_jet60, "h_inclRecoJetPt", 3) : nullptr;
  h_C2_jet60 = file_PbPb_HardProbes_jet60 ? getCentHist(file_PbPb_HardProbes_jet60, "h_inclRecoJetPt", 2) : nullptr;
  h_C1_jet60 = file_PbPb_HardProbes_jet60 ? getCentHist(file_PbPb_HardProbes_jet60, "h_inclRecoJetPt", 1) : nullptr;

  h_C4_jet80 = getCentHist(file_PbPb_HardProbes_jet80, "h_inclRecoJetPt", 4);
  h_C3_jet80 = getCentHist(file_PbPb_HardProbes_jet80, "h_inclRecoJetPt", 3);
  h_C2_jet80 = getCentHist(file_PbPb_HardProbes_jet80, "h_inclRecoJetPt", 2);
  h_C1_jet80 = getCentHist(file_PbPb_HardProbes_jet80, "h_inclRecoJetPt", 1);

  h_C4_jet100 = getCentHist(file_PbPb_HardProbes_jet100, "h_inclRecoJetPt", 4);
  h_C3_jet100 = getCentHist(file_PbPb_HardProbes_jet100, "h_inclRecoJetPt", 3);
  h_C2_jet100 = getCentHist(file_PbPb_HardProbes_jet100, "h_inclRecoJetPt", 2);
  h_C1_jet100 = getCentHist(file_PbPb_HardProbes_jet100, "h_inclRecoJetPt", 1);

  file_fakeJets = TFile::Open(useCaloJets ? fakeJetsPathCalo : fakeJetsPath);
  if(!file_fakeJets || file_fakeJets->IsZombie()){
    printf("ERROR: cannot open fake-jet file %s\n", (useCaloJets ? fakeJetsPathCalo : fakeJetsPath).Data());
    return;
  }
  printf("fake jets: %s\n", file_fakeJets->GetName());

  file_fakeJets->GetObject("h_fakeJets_C4", h_fakeJets_C4);
  file_fakeJets->GetObject("h_fakeJets_C3", h_fakeJets_C3);
  file_fakeJets->GetObject("h_fakeJets_C2", h_fakeJets_C2);
  file_fakeJets->GetObject("h_fakeJets_C1", h_fakeJets_C1);

  h_vz_C4 = getCentHist(file_PbPb_HardProbes_jet100, "h_vz_jet100", 4);
  h_vz_C3 = getCentHist(file_PbPb_HardProbes_jet100, "h_vz_jet100", 3);
  h_vz_C2 = getCentHist(file_PbPb_HardProbes_jet100, "h_vz_jet100", 2);
  h_vz_C1 = getCentHist(file_PbPb_HardProbes_jet100, "h_vz_jet100", 1);

  return;
  
}


void normalizeMinBiasDataByNEvent(){

  h_C4_jetMB->Scale(1./h_vz_MinBias_C4->Integral());
  h_C3_jetMB->Scale(1./h_vz_MinBias_C3->Integral());
  h_C2_jetMB->Scale(1./h_vz_MinBias_C2->Integral());
  h_C1_jetMB->Scale(1./h_vz_MinBias_C1->Integral());

  return;

}


void cloneMinBiasDataHistogramsForDrawing(){

  h_C1_clone = (TH1D*) h_C1_jetMB->Clone("h_C1_clone");
  h_fakeJets_C1_clone = (TH1D*) h_fakeJets_C1->Clone("h_fakeJets_C1_clone");
  h_C1_sub = (TH1D*) h_C1_jetMB->Clone("h_C1_sub");

  h_C2_clone = (TH1D*) h_C2_jetMB->Clone("h_C2_clone");
  h_fakeJets_C2_clone = (TH1D*) h_fakeJets_C2->Clone("h_fakeJets_C2_clone");
  h_C2_sub = (TH1D*) h_C2_jetMB->Clone("h_C2_sub");

  h_C3_clone = (TH1D*) h_C3_jetMB->Clone("h_C3_clone");
  h_fakeJets_C3_clone = (TH1D*) h_fakeJets_C3->Clone("h_fakeJets_C3_clone");
  h_C3_sub = (TH1D*) h_C3_jetMB->Clone("h_C3_sub");

  h_C4_clone = (TH1D*) h_C4_jetMB->Clone("h_C4_clone");
  h_fakeJets_C4_clone = (TH1D*) h_fakeJets_C4->Clone("h_fakeJets_C4_clone");
  h_C4_sub = (TH1D*) h_C4_jetMB->Clone("h_C4_sub");
  
}

void subtractFakeJetsFromMinBiasDataForDrawing(){

  h_C1_sub->Add(h_fakeJets_C1,-1);
  h_C2_sub->Add(h_fakeJets_C2,-1);
  h_C3_sub->Add(h_fakeJets_C3,-1);
  h_C4_sub->Add(h_fakeJets_C4,-1);

}


void drawFakeJetsVsMinBiasData(){
  
  h_C1_clone->SetLineColor(kRed-4);
  h_fakeJets_C1_clone->SetLineColor(kGray+1);
  h_C1_sub->SetLineColor(kRed-4);
  h_fakeJets_C1_clone->SetLineStyle(1);
  h_C1_sub->SetLineStyle(7);
  h_C1_clone->SetLineWidth(2);
  h_fakeJets_C1_clone->SetLineWidth(2);
  h_C1_sub->SetLineWidth(2);
  r_C1_sub = (TH1D*) h_C1_sub->Clone("r_C1_sub");
  r_C1_sub->Divide(h_C1_sub,h_C1_clone,1,1,"B");
  canv_fakeJets_C1 = new TCanvas("canv_fakeJets_C1","canv_fakeJets_C1",700,700);
  canv_fakeJets_C1->cd();
  pad_fakeJets_C1_upper = new TPad("pad_fakeJets_C1_upper","pad_fakeJets_C1_upper",0,0.4,1,1);
  pad_fakeJets_C1_lower = new TPad("pad_fakeJets_C1_lower","pad_fakeJets_C1_lower",0,0,1,0.4);
  pad_fakeJets_C1_upper->SetLeftMargin(0.15);
  pad_fakeJets_C1_lower->SetLeftMargin(0.15);
  pad_fakeJets_C1_upper->SetBottomMargin(0.);
  pad_fakeJets_C1_lower->SetBottomMargin(0.18);
  pad_fakeJets_C1_upper->SetTopMargin(0.15);
  pad_fakeJets_C1_lower->SetTopMargin(0.);
  pad_fakeJets_C1_upper->SetLogy();
  pad_fakeJets_C1_upper->Draw();
  pad_fakeJets_C1_lower->Draw();
  pad_fakeJets_C1_upper->cd();
  h_C1_clone->SetStats(0);
  h_C1_clone->SetTitle("");
  h_C1_clone->GetYaxis()->SetLabelSize(0.045);
  h_C1_clone->GetYaxis()->SetTitleSize(0.055);
  h_C1_clone->GetYaxis()->SetTitle("#frac{1}{#it{N}^{evt}} #frac{d#it{N}^{jet}}{d#it{p}_{T}} [GeV^{-1}]");
  h_C1_clone->Draw("hist");
  h_fakeJets_C1_clone->Draw("hist same");
  h_C1_sub->Draw("hist same");
  leg_fakeJets_C1 = new TLegend(0.3,0.7,0.7,0.84);
  leg_fakeJets_C1->SetBorderSize(0);
  leg_fakeJets_C1->SetTextSize(0.045);
  leg_fakeJets_C1->AddEntry(h_C1_clone,"PbPb MinBias 0-10%");
  leg_fakeJets_C1->AddEntry(h_fakeJets_C1_clone,"fake-jets, data (mixed-event) 0-10%");
  leg_fakeJets_C1->AddEntry(h_C1_sub,"Corrected PbPb MinBias 0-10%");
  leg_fakeJets_C1->Draw();
  pad_fakeJets_C1_lower->cd();
  r_C1_sub->GetXaxis()->SetTitle("Jet #it{p}_{T} [GeV]");
  r_C1_sub->GetYaxis()->SetTitle("Corrected / Nominal");
  r_C1_sub->GetXaxis()->SetLabelSize(0.06);
  r_C1_sub->GetXaxis()->SetTitleSize(0.07);
  r_C1_sub->GetYaxis()->SetLabelSize(0.06);
  r_C1_sub->GetYaxis()->SetTitleSize(0.07);
  r_C1_sub->SetTitle("");
  r_C1_sub->SetStats(0);
  r_C1_sub->GetYaxis()->SetRangeUser(0,1);
  r_C1_sub->Draw("hist");

  h_C2_clone->SetLineColor(kRed-4);
  h_fakeJets_C2_clone->SetLineColor(kGray+1);
  h_C2_sub->SetLineColor(kRed-4);
  h_fakeJets_C2_clone->SetLineStyle(1);
  h_C2_sub->SetLineStyle(7);
  h_C2_clone->SetLineWidth(2);
  h_fakeJets_C2_clone->SetLineWidth(2);
  h_C2_sub->SetLineWidth(2);
  r_C2_sub = (TH1D*) h_C2_sub->Clone("r_C2_sub");
  r_C2_sub->Divide(h_C2_sub,h_C2_clone,1,1,"B");
  canv_fakeJets_C2 = new TCanvas("canv_fakeJets_C2","canv_fakeJets_C2",700,700);
  canv_fakeJets_C2->cd();
  pad_fakeJets_C2_upper = new TPad("pad_fakeJets_C2_upper","pad_fakeJets_C2_upper",0,0.4,1,1);
  pad_fakeJets_C2_lower = new TPad("pad_fakeJets_C2_lower","pad_fakeJets_C2_lower",0,0,1,0.4);
  pad_fakeJets_C2_upper->SetLeftMargin(0.15);
  pad_fakeJets_C2_lower->SetLeftMargin(0.15);
  pad_fakeJets_C2_upper->SetBottomMargin(0.);
  pad_fakeJets_C2_lower->SetBottomMargin(0.18);
  pad_fakeJets_C2_upper->SetTopMargin(0.15);
  pad_fakeJets_C2_lower->SetTopMargin(0.);
  pad_fakeJets_C2_upper->SetLogy();
  pad_fakeJets_C2_upper->Draw();
  pad_fakeJets_C2_lower->Draw();
  pad_fakeJets_C2_upper->cd();
  h_C2_clone->SetStats(0);
  h_C2_clone->SetTitle("");
  h_C2_clone->GetYaxis()->SetLabelSize(0.045);
  h_C2_clone->GetYaxis()->SetTitleSize(0.055);
  h_C2_clone->GetYaxis()->SetTitle("#frac{1}{#it{N}^{evt}} #frac{d#it{N}^{jet}}{d#it{p}_{T}} [GeV^{-1}]");
  h_C2_clone->Draw("hist");
  h_fakeJets_C2_clone->Draw("hist same");
  h_C2_sub->Draw("hist same");
  leg_fakeJets_C2 = new TLegend(0.3,0.7,0.7,0.84);
  leg_fakeJets_C2->SetBorderSize(0);
  leg_fakeJets_C2->SetTextSize(0.045);
  leg_fakeJets_C2->AddEntry(h_C2_clone,"PbPb MinBias 10-30%");
  leg_fakeJets_C2->AddEntry(h_fakeJets_C2_clone,"fake-jets, data (mixed-event) 10-30%");
  leg_fakeJets_C2->AddEntry(h_C2_sub,"Corrected PbPb MinBias 10-30%");
  leg_fakeJets_C2->Draw();
  pad_fakeJets_C2_lower->cd();
  r_C2_sub->GetXaxis()->SetTitle("Jet #it{p}_{T} [GeV]");
  r_C2_sub->GetYaxis()->SetTitle("Corrected / Nominal");
  r_C2_sub->GetXaxis()->SetLabelSize(0.06);
  r_C2_sub->GetXaxis()->SetTitleSize(0.07);
  r_C2_sub->GetYaxis()->SetLabelSize(0.06);
  r_C2_sub->GetYaxis()->SetTitleSize(0.07);
  r_C2_sub->SetTitle("");
  r_C2_sub->SetStats(0);
  r_C2_sub->Draw("hist");

  h_C3_clone->SetLineColor(kRed-4);
  h_fakeJets_C3_clone->SetLineColor(kGray+1);
  h_C3_sub->SetLineColor(kRed-4);
  h_fakeJets_C3_clone->SetLineStyle(1);
  h_C3_sub->SetLineStyle(7);
  h_C3_clone->SetLineWidth(2);
  h_fakeJets_C3_clone->SetLineWidth(2);
  h_C3_sub->SetLineWidth(2);
  r_C3_sub = (TH1D*) h_C3_sub->Clone("r_C3_sub");
  r_C3_sub->Divide(h_C3_sub,h_C3_clone,1,1,"B");
  canv_fakeJets_C3 = new TCanvas("canv_fakeJets_C3","canv_fakeJets_C3",700,700);
  canv_fakeJets_C3->cd();
  pad_fakeJets_C3_upper = new TPad("pad_fakeJets_C3_upper","pad_fakeJets_C3_upper",0,0.4,1,1);
  pad_fakeJets_C3_lower = new TPad("pad_fakeJets_C3_lower","pad_fakeJets_C3_lower",0,0,1,0.4);
  pad_fakeJets_C3_upper->SetLeftMargin(0.15);
  pad_fakeJets_C3_lower->SetLeftMargin(0.15);
  pad_fakeJets_C3_upper->SetBottomMargin(0.);
  pad_fakeJets_C3_lower->SetBottomMargin(0.18);
  pad_fakeJets_C3_upper->SetTopMargin(0.15);
  pad_fakeJets_C3_lower->SetTopMargin(0.);
  pad_fakeJets_C3_upper->SetLogy();
  pad_fakeJets_C3_upper->Draw();
  pad_fakeJets_C3_lower->Draw();
  pad_fakeJets_C3_upper->cd();
  h_C3_clone->SetStats(0);
  h_C3_clone->SetTitle("");
  h_C3_clone->GetYaxis()->SetLabelSize(0.045);
  h_C3_clone->GetYaxis()->SetTitleSize(0.055);
  h_C3_clone->GetYaxis()->SetTitle("#frac{1}{#it{N}^{evt}} #frac{d#it{N}^{jet}}{d#it{p}_{T}} [GeV^{-1}]");
  h_C3_clone->Draw("hist");
  h_fakeJets_C3_clone->Draw("hist same");
  h_C3_sub->Draw("hist same");
  leg_fakeJets_C3 = new TLegend(0.3,0.7,0.7,0.84);
  leg_fakeJets_C3->SetBorderSize(0);
  leg_fakeJets_C3->SetTextSize(0.045);
  leg_fakeJets_C3->AddEntry(h_C3_clone,"PbPb MinBias 30-50%");
  leg_fakeJets_C3->AddEntry(h_fakeJets_C3_clone,"fake-jets, data (mixed-event) 30-50%");
  leg_fakeJets_C3->AddEntry(h_C3_sub,"Corrected PbPb MinBias 30-50%");
  leg_fakeJets_C3->Draw();
  pad_fakeJets_C3_lower->cd();
  r_C3_sub->GetXaxis()->SetTitle("Jet #it{p}_{T} [GeV]");
  r_C3_sub->GetYaxis()->SetTitle("Corrected / Nominal");
  r_C3_sub->GetXaxis()->SetLabelSize(0.06);
  r_C3_sub->GetXaxis()->SetTitleSize(0.07);
  r_C3_sub->GetYaxis()->SetLabelSize(0.06);
  r_C3_sub->GetYaxis()->SetTitleSize(0.07);
  r_C3_sub->SetTitle("");
  r_C3_sub->SetStats(0);
  r_C3_sub->Draw("hist");

  h_C4_clone->SetLineColor(kRed-4);
  h_fakeJets_C4_clone->SetLineColor(kGray+1);
  h_C4_sub->SetLineColor(kRed-4);
  h_fakeJets_C4_clone->SetLineStyle(1);
  h_C4_sub->SetLineStyle(7);
  h_C4_clone->SetLineWidth(2);
  h_fakeJets_C4_clone->SetLineWidth(2);
  h_C4_sub->SetLineWidth(2);
  r_C4_sub = (TH1D*) h_C4_sub->Clone("r_C4_sub");
  r_C4_sub->Divide(h_C4_sub,h_C4_clone,1,1,"B");
  canv_fakeJets_C4 = new TCanvas("canv_fakeJets_C4","canv_fakeJets_C4",700,700);
  canv_fakeJets_C4->cd();
  pad_fakeJets_C4_upper = new TPad("pad_fakeJets_C4_upper","pad_fakeJets_C4_upper",0,0.4,1,1);
  pad_fakeJets_C4_lower = new TPad("pad_fakeJets_C4_lower","pad_fakeJets_C4_lower",0,0,1,0.4);
  pad_fakeJets_C4_upper->SetLeftMargin(0.15);
  pad_fakeJets_C4_lower->SetLeftMargin(0.15);
  pad_fakeJets_C4_upper->SetBottomMargin(0.);
  pad_fakeJets_C4_lower->SetBottomMargin(0.18);
  pad_fakeJets_C4_upper->SetTopMargin(0.15);
  pad_fakeJets_C4_lower->SetTopMargin(0.);
  pad_fakeJets_C4_upper->SetLogy();
  pad_fakeJets_C4_upper->Draw();
  pad_fakeJets_C4_lower->Draw();
  pad_fakeJets_C4_upper->cd();
  h_C4_clone->SetStats(0);
  h_C4_clone->SetTitle("");
  h_C4_clone->GetYaxis()->SetLabelSize(0.045);
  h_C4_clone->GetYaxis()->SetTitleSize(0.055);
  h_C4_clone->GetYaxis()->SetTitle("#frac{1}{#it{N}^{evt}} #frac{d#it{N}^{jet}}{d#it{p}_{T}} [GeV^{-1}]");
  h_C4_clone->Draw("hist");
  h_fakeJets_C4_clone->Draw("hist same");
  h_C4_sub->Draw("hist same");
  leg_fakeJets_C4 = new TLegend(0.3,0.7,0.7,0.84);
  leg_fakeJets_C4->SetBorderSize(0);
  leg_fakeJets_C4->SetTextSize(0.045);
  leg_fakeJets_C4->AddEntry(h_C4_clone,"PbPb MinBias 50-80%");
  leg_fakeJets_C4->AddEntry(h_fakeJets_C4_clone,"fake-jets, data (mixed-event) 50-80%");
  leg_fakeJets_C4->AddEntry(h_C4_sub,"Corrected PbPb MinBias 50-80%");
  leg_fakeJets_C4->Draw();
  pad_fakeJets_C4_lower->cd();
  r_C4_sub->GetXaxis()->SetTitle("Jet #it{p}_{T} [GeV]");
  r_C4_sub->GetYaxis()->SetTitle("Corrected / Nominal");
  r_C4_sub->GetXaxis()->SetLabelSize(0.06);
  r_C4_sub->GetXaxis()->SetTitleSize(0.07);
  r_C4_sub->GetYaxis()->SetLabelSize(0.06);
  r_C4_sub->GetYaxis()->SetTitleSize(0.07);
  r_C4_sub->SetTitle("");
  r_C4_sub->SetStats(0);
  r_C4_sub->Draw("hist");

  canv_fakeJets_C1->SaveAs("../../figures/JetsPerZ/fakeJets_C1.pdf");
  canv_fakeJets_C2->SaveAs("../../figures/JetsPerZ/fakeJets_C2.pdf");
  canv_fakeJets_C3->SaveAs("../../figures/JetsPerZ/fakeJets_C3.pdf");
  canv_fakeJets_C4->SaveAs("../../figures/JetsPerZ/fakeJets_C4.pdf");


}

TH1D* stitchSamples(TH1D *h_jetMB, TH1D *h_fakeJets, TH1D *h_jet60, TH1D *h_jet80, TH1D *h_jet100,
		    bool isPP, bool isPbPb, int sysIdx){

  TH1D *h_return = (TH1D*) h_jet100->Clone("h_return");

  // double jetMB_pTmin = 60.;
  // double jet60_pTmin = 200;
  // double jet80_pTmin = 300;
  // double jet100_pTmin = 500;
  // double smallShift = 0.01;

  double jetMB_pTmin = 60.;
  double jet60_pTmin = 150;
  double jet80_pTmin = 150;
  double jet100_pTmin = 200;
  double smallShift = 0.01;

  const bool turnOn = useTurnOnStitch && useMBCaloMatched;
  if(turnOn){
    jet80_pTmin  = turnOnJ80Lo[sysIdx];
    jet60_pTmin  = jet80_pTmin;     // no Jet60 segment: MinBias up to the Jet80 edge
    jet100_pTmin = turnOnJ100Lo[sysIdx];
  }

  if(!isPP){
    jet60_pTmin = jet80_pTmin;
  }




  double N_jet100 = h_jet100->Integral(h_jet100->FindBin(jet100_pTmin + smallShift),h_jet100->FindBin(500. - smallShift));
  double N_jet80 = h_jet80->Integral(h_jet80->FindBin(jet100_pTmin + smallShift),h_jet80->FindBin(500. - smallShift));
  // Without a Jet60 sample (calo-matched PF) pp MinBias is normalized directly
  // to Jet80, exactly as PbPb is; so it is with the turn-on stitch
  // (MBcaloMatched) since 2026-11-05 (user), where Jet60 had been only a 0.1%
  // normalization bridge and supplied no part of the spectrum.
  const bool mbToJet80 = isPbPb || !h_jet60 || turnOn;
  double N_jet60 = h_jet60 ? h_jet60->Integral(h_jet60->FindBin(jet80_pTmin + smallShift),h_jet60->FindBin(jet100_pTmin - smallShift)) : 0.;

  // For PbPb, jet60_pTmin == jet80_pTmin (Jet60 sample not used), so the
  // [jet60_pTmin, jet80_pTmin] overlap range is empty and gives N_jetMB = 0.
  // Normalize MinBias directly to Jet80.
  //
  // The window used to sit at [100,150], on the claim that Jet80 is ~100%
  // efficient above ~90 GeV.  It is not: the MinBias/Jet80 ratio varies by 2.5x
  // across [100,150] in C1 (1.7x in C2, 1.4x in C3/C4), i.e. the window sat
  // inside the trigger turn-on, and the turn-on is slowest in central events
  // where the background is largest.  That made k too small for C1 in
  // particular, scaled the whole sub-150 GeV region down by a
  // centrality-dependent factor, and inverted the PbPb/pp ordering: at 108 GeV
  // C1 came out BELOW C2 (0.71 vs 0.78) even though the raw per-event MinBias
  // spectra, which involve no stitching at all, give C1 > C2 > C3 > C4.
  //
  // MinBias/Jet80 reaches its plateau around 130 GeV.  Normalizing over
  // [130,170] restores the monotonic ordering and reproduces the shape seen in
  // the stitching-free MinBias comparison: at 88 GeV that gives C1/C2 = 1.41,
  // [130,170] gives 1.33, the old window gave 1.13.  The cost is the MinBias
  // normalization statistics: 0.44% -> 0.96% in C1, 1.60% -> 3.20% in C4.
  double mbNormLo = turnOn ? jet80_pTmin       : 130.;
  double mbNormHi = turnOn ? jet80_pTmin + 40. : 170.;
  double N_jetMB     = h_jetMB->Integral(h_jetMB->FindBin(mbNormLo + smallShift), h_jetMB->FindBin(mbNormHi - smallShift));
  double N_fakeJets  = h_fakeJets->Integral(h_fakeJets->FindBin(mbNormLo + smallShift), h_fakeJets->FindBin(mbNormHi - smallShift));

  TH1D *h_jet80_scaled = (TH1D*) h_jet80->Clone("h_jet80_scaled");
  h_jet80_scaled->Scale(N_jet100 / N_jet80);

  double N_jet80_scaled = h_jet80_scaled->Integral(h_jet80_scaled->FindBin(jet80_pTmin + smallShift),h_jet80_scaled->FindBin(jet100_pTmin - smallShift));

  TH1D *h_jet60_scaled = nullptr;
  if(h_jet60){
    h_jet60_scaled = (TH1D*) h_jet60->Clone("h_jet60_scaled");
    h_jet60_scaled->Scale(N_jet80_scaled / N_jet60);
  }

  // For PbPb: normalize MinBias directly to Jet80 over [jetMB_pTmin, jet80_pTmin].
  // For pp: normalize MinBias to (scaled) Jet60 over [jet60_pTmin, jet80_pTmin] as before.
  double N_jet80_scaled_mbRange = mbToJet80
    ? h_jet80_scaled->Integral(h_jet80_scaled->FindBin(mbNormLo + smallShift), h_jet80_scaled->FindBin(mbNormHi - smallShift))
    : h_jet60_scaled->Integral(h_jet60_scaled->FindBin(mbNormLo + smallShift), h_jet60_scaled->FindBin(mbNormHi - smallShift));

  TH1D *h_jetMB_scaled = (TH1D*) h_jetMB->Clone("h_jetMB_scaled");
  h_jetMB_scaled->Scale(N_jet80_scaled_mbRange / N_jetMB);

  TH1D *h_fakeJets_scaled = (TH1D*) h_fakeJets->Clone("h_fakeJets_scaled");
  h_fakeJets_scaled->Scale(N_jet80_scaled_mbRange / N_jetMB);
    
  // subtract mixed-event FastJet fake jets from MinBias spectrum
  if(isPbPb && doFakeJetSubtraction) h_jetMB_scaled->Add(h_fakeJets_scaled,-1);

  if(useMinBiasOnly){
    // Return the MinBias spectrum over the whole pT range instead of handing the
    // high-pT region to the triggered samples -- but keep the normalisation the
    // stitch just computed for it. That factor is what puts MinBias into
    // jet100-trigger units, so the per-Z scaling downstream stays valid; without
    // it the ratio carries a stray 1/N_evt and is meaningless in absolute terms.
    for(int i = 0; i < h_jetMB_scaled->GetSize(); i++){
      h_return->SetBinContent(i, h_jetMB_scaled->GetBinContent(i));
      h_return->SetBinError  (i, h_jetMB_scaled->GetBinError(i));
    }
    return h_return;
  }
  
  // Bin index and pT from the output's own axis: the PbPb Jet60 file (PF-era
  // scan) books [20,500] in 96 bins against [0,500] in 100 for the others, so
  // h_jet60->GetBinCenter(i) read every PbPb bin 20 GeV high and moved the
  // MinBias->Jet80 switch to 130 GeV and Jet80->Jet100 to 180 (fixed 2026-10-05).
  for(int i = 0; i < h_return->GetSize(); i++){
    double pT = h_return->GetBinCenter(i);
    if(pT < jet60_pTmin){
      h_return->SetBinContent(i,h_jetMB_scaled->GetBinContent(i));
      h_return->SetBinError(i,h_jetMB_scaled->GetBinError(i));
    }
    else if(pT > jet60_pTmin && pT < jet80_pTmin && h_jet60_scaled){
      h_return->SetBinContent(i,h_jet60_scaled->GetBinContent(i));
      h_return->SetBinError(i,h_jet60_scaled->GetBinError(i));
    }
    else if(pT > jet80_pTmin && pT < jet100_pTmin){
      h_return->SetBinContent(i,h_jet80_scaled->GetBinContent(i));
      h_return->SetBinError(i,h_jet80_scaled->GetBinError(i));
    }
    else if(pT > jet100_pTmin){
      h_return->SetBinContent(i,h_jet100->GetBinContent(i));
      h_return->SetBinError(i,h_jet100->GetBinError(i));
    }
    else{};
  }

  return h_return;
  
}

void stitchHistograms(){

  h_pp = (TH1D*) stitchSamples(h_pp_jetMB, h_fakeJets_C4, h_pp_jet60, h_pp_jet80, h_pp_jet100, 1, 0, 0);
  h_C4 = (TH1D*) stitchSamples(h_C4_jetMB, h_fakeJets_C4, h_C4_jet60, h_C4_jet80, h_C4_jet100, 0, 1, 4);
  h_C3 = (TH1D*) stitchSamples(h_C3_jetMB, h_fakeJets_C3, h_C3_jet60, h_C3_jet80, h_C3_jet100, 0, 1, 3);
  h_C2 = (TH1D*) stitchSamples(h_C2_jetMB, h_fakeJets_C2, h_C2_jet60, h_C2_jet80, h_C2_jet100, 0, 1, 2);
  h_C1 = (TH1D*) stitchSamples(h_C1_jetMB, h_fakeJets_C1, h_C1_jet60, h_C1_jet80, h_C1_jet100, 0, 1, 1);

  return;

}

void fetchHistogramsMC(){

  file_PYTHIA_response->GetObject("h_matchedRecoJetPt_genJetPt_allJets",h_response_pp);
  if(TString(file_PH_response->GetName()).Contains("ultraFineCentBins")){
    // 5% slices: rebuild the coarse classes (coarseCent.h), as getCentHist does
    h_response_C4 = coarseSum2(file_PH_response, "h_matchedRecoJetPt_genJetPt_allJets", 3, "resp");
    h_response_C3 = coarseSum2(file_PH_response, "h_matchedRecoJetPt_genJetPt_allJets", 2, "resp");
    h_response_C2 = coarseSum2(file_PH_response, "h_matchedRecoJetPt_genJetPt_allJets", 1, "resp");
    h_response_C1 = coarseSum2(file_PH_response, "h_matchedRecoJetPt_genJetPt_allJets", 0, "resp");
    printf("PbPb response: ultraFine file, merging 5%% slices into coarse classes\n");
  }
  else{
    file_PH_response->GetObject("h_matchedRecoJetPt_genJetPt_allJets_C4",h_response_C4);
    file_PH_response->GetObject("h_matchedRecoJetPt_genJetPt_allJets_C3",h_response_C3);
    file_PH_response->GetObject("h_matchedRecoJetPt_genJetPt_allJets_C2",h_response_C2);
    file_PH_response->GetObject("h_matchedRecoJetPt_genJetPt_allJets_C1",h_response_C1);
  }

  return;

}

// Projections run over the in-range bins of the other axis only: the defaults
// include its under/overflow, which RooUnfold ignores.
void getMeasuredAndTruthHistograms(){

  h_meas_pp = (TH1D*) h_response_pp->ProjectionX("h_meas_pp",1,h_response_pp->GetNbinsY());
  h_meas_C4 = (TH1D*) h_response_C4->ProjectionX("h_meas_C4",1,h_response_C4->GetNbinsY());
  h_meas_C3 = (TH1D*) h_response_C3->ProjectionX("h_meas_C3",1,h_response_C3->GetNbinsY());
  h_meas_C2 = (TH1D*) h_response_C2->ProjectionX("h_meas_C2",1,h_response_C2->GetNbinsY());
  h_meas_C1 = (TH1D*) h_response_C1->ProjectionX("h_meas_C1",1,h_response_C1->GetNbinsY());

  h_truth_pp = (TH1D*) h_response_pp->ProjectionY("h_truth_pp",1,h_response_pp->GetNbinsX());
  h_truth_C4 = (TH1D*) h_response_C4->ProjectionY("h_truth_C4",1,h_response_C4->GetNbinsX());
  h_truth_C3 = (TH1D*) h_response_C3->ProjectionY("h_truth_C3",1,h_response_C3->GetNbinsX());
  h_truth_C2 = (TH1D*) h_response_C2->ProjectionY("h_truth_C2",1,h_response_C2->GetNbinsX());
  h_truth_C1 = (TH1D*) h_response_C1->ProjectionY("h_truth_C1",1,h_response_C1->GetNbinsX());

  return;

}

TH2D* truncateRecoBelowFloor(TH2D *h, const char *name){
  TH2D *t = (TH2D*) h->Clone(name);
  t->SetDirectory(0);
  for(int ix = 0; ix <= t->GetNbinsX()+1; ix++){
    if(t->GetXaxis()->GetBinUpEdge(ix) > recoFloor + 1e-6) continue;
    for(int iy = 0; iy <= t->GetNbinsY()+1; iy++){
      t->SetBinContent(ix,iy,0.);
      t->SetBinError(ix,iy,0.);
    }
  }
  return t;
}

void zeroBelowRecoFloor(TH1D *h){
  for(int b = 0; b <= h->GetNbinsX()+1; b++){
    if(h->GetXaxis()->GetBinUpEdge(b) > recoFloor + 1e-6) continue;
    h->SetBinContent(b,0.);
    h->SetBinError(b,0.);
  }
}

// Must run after getMeasuredAndTruthHistograms: truth keeps the untruncated
// projection, so RooUnfold sees the jets cut here as misses.
void applyRecoFloor(){

  h_response_pp = truncateRecoBelowFloor(h_response_pp,"h_response_pp_floor");
  h_response_C4 = truncateRecoBelowFloor(h_response_C4,"h_response_C4_floor");
  h_response_C3 = truncateRecoBelowFloor(h_response_C3,"h_response_C3_floor");
  h_response_C2 = truncateRecoBelowFloor(h_response_C2,"h_response_C2_floor");
  h_response_C1 = truncateRecoBelowFloor(h_response_C1,"h_response_C1_floor");

  h_meas_pp = (TH1D*) h_response_pp->ProjectionX("h_meas_pp_floor",1,h_response_pp->GetNbinsY());
  h_meas_C4 = (TH1D*) h_response_C4->ProjectionX("h_meas_C4_floor",1,h_response_C4->GetNbinsY());
  h_meas_C3 = (TH1D*) h_response_C3->ProjectionX("h_meas_C3_floor",1,h_response_C3->GetNbinsY());
  h_meas_C2 = (TH1D*) h_response_C2->ProjectionX("h_meas_C2_floor",1,h_response_C2->GetNbinsY());
  h_meas_C1 = (TH1D*) h_response_C1->ProjectionX("h_meas_C1_floor",1,h_response_C1->GetNbinsY());

  zeroBelowRecoFloor(h_pp);
  zeroBelowRecoFloor(h_C4);
  zeroBelowRecoFloor(h_C3);
  zeroBelowRecoFloor(h_C2);
  zeroBelowRecoFloor(h_C1);

  return;

}

void defineRooUnfoldObjects(){

  response_pp = new RooUnfoldResponse(h_meas_pp, h_truth_pp, h_response_pp, "response_pp", "pp response");
  response_C4 = new RooUnfoldResponse(h_meas_C4, h_truth_C4, h_response_C4, "response_C4", "C4 response");
  response_C3 = new RooUnfoldResponse(h_meas_C3, h_truth_C3, h_response_C3, "response_C3", "C3 response");
  response_C2 = new RooUnfoldResponse(h_meas_C2, h_truth_C2, h_response_C2, "response_C2", "C2 response");
  response_C1 = new RooUnfoldResponse(h_meas_C1, h_truth_C1, h_response_C1, "response_C1", "C1 response");

  unfold_pp = new RooUnfoldBayes(response_pp, h_pp, N_iter_pp);
  unfold_C4 = new RooUnfoldBayes(response_C4, h_C4, N_iter_C4);
  unfold_C3 = new RooUnfoldBayes(response_C3, h_C3, N_iter_C3);
  unfold_C2 = new RooUnfoldBayes(response_C2, h_C2, N_iter_C2);
  unfold_C1 = new RooUnfoldBayes(response_C1, h_C1, N_iter_C1);

  return;
  
}

void unfoldSpectra(){

  if(doUnfolding){
    h_pp_unfold = (TH1D*) unfold_pp->Hunfold();
    h_C4_unfold = (TH1D*) unfold_C4->Hunfold();
    h_C3_unfold = (TH1D*) unfold_C3->Hunfold();
    h_C2_unfold = (TH1D*) unfold_C2->Hunfold();
    h_C1_unfold = (TH1D*) unfold_C1->Hunfold();
  }
  else{
    h_pp_unfold = (TH1D*) h_pp->Clone("h_pp_noUnfold");
    h_C4_unfold = (TH1D*) h_C4->Clone("h_C4_noUnfold");
    h_C3_unfold = (TH1D*) h_C3->Clone("h_C3_noUnfold");
    h_C2_unfold = (TH1D*) h_C2->Clone("h_C2_noUnfold");
    h_C1_unfold = (TH1D*) h_C1->Clone("h_C1_noUnfold");
  }

  stylizeHistograms(h_pp_unfold,h_C1_unfold,h_C2_unfold,h_C3_unfold,h_C4_unfold);

  return;

}

void rebinUnfoldedHistograms(){

  h_pp_fine = (TH1D*) h_pp_unfold->Clone("h_pp_fine");
  h_C4_fine = (TH1D*) h_C4_unfold->Clone("h_C4_fine");
  h_C3_fine = (TH1D*) h_C3_unfold->Clone("h_C3_fine");
  h_C2_fine = (TH1D*) h_C2_unfold->Clone("h_C2_fine");
  h_C1_fine = (TH1D*) h_C1_unfold->Clone("h_C1_fine");

  h_pp_unfold = (TH1D*) h_pp_unfold->Rebin(N_edge-1,"h_pp_unfold",newAxis);
  h_C4_unfold = (TH1D*) h_C4_unfold->Rebin(N_edge-1,"h_C4_unfold",newAxis);
  h_C3_unfold = (TH1D*) h_C3_unfold->Rebin(N_edge-1,"h_C3_unfold",newAxis);
  h_C2_unfold = (TH1D*) h_C2_unfold->Rebin(N_edge-1,"h_C2_unfold",newAxis);
  h_C1_unfold = (TH1D*) h_C1_unfold->Rebin(N_edge-1,"h_C1_unfold",newAxis);

  return;
  
}

void normalizeUnfoldedHistogramsByPTAndEtaBinWidth(){
  
   divideByBinwidth(h_pp_unfold); // pT normalization
   h_pp_unfold->Scale(1./3.2); // eta normalization

   divideByBinwidth(h_C4_unfold);
   h_C4_unfold->Scale(1./3.2);

   divideByBinwidth(h_C3_unfold);
   h_C3_unfold->Scale(1./3.2);

   divideByBinwidth(h_C2_unfold);
   h_C2_unfold->Scale(1./3.2);

   divideByBinwidth(h_C1_unfold);
   h_C1_unfold->Scale(1./3.2);

   return;

}

// Opposite- and same-sign counts in the peak and the out-of-peak sidebands,
// with their errors (the PbPb histograms are weighted).
struct ZCounts {
  double osPeak = 0., osSide = 0., ssPeak = 0., ssSide = 0.;
  double osPeakE2 = 0., osSideE2 = 0., ssPeakE2 = 0., ssSideE2 = 0.;
  void add(TH1D *os, TH1D *ss){
    auto in = [](TH1D *h, double lo, double hi, double &e2){
      double e; double n = h->IntegralAndError(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6), e);
      e2 += e*e; return n;
    };
    osPeak += in(os, zPeakLo, zPeakHi, osPeakE2);
    osSide += in(os, zMassLo, zPeakLo, osSideE2) + in(os, zPeakHi, zMassHi, osSideE2);
    if(!ss) return;
    ssPeak += in(ss, zPeakLo, zPeakHi, ssPeakE2);
    ssSide += in(ss, zMassLo, zPeakLo, ssSideE2) + in(ss, zPeakHi, zMassHi, ssSideE2);
  }
  // unscaled, clamped mode: pairs removed, sum_b min(SS_b, OS_b) (setClamped)
  double removed = -1.;
  void setClamped(const std::vector<TH1D*> &os, const std::vector<TH1D*> &ss){
    removed = 0.;
    const int bLo = os[0]->FindBin(zMassLo + 1e-6), bHi = os[0]->FindBin(zMassHi - 1e-6);
    for(int b = bLo; b <= bHi; b++){
      double o = 0., x = 0.;
      for(size_t i = 0; i < os.size(); i++){ o += os[i]->GetBinContent(b); if(ss[i]) x += ss[i]->GetBinContent(b); }
      removed += TMath::Max(0., TMath::Min(x, o));
    }
  }
  bool clamped() const { return removed >= 0.; }
  // same-sign scale factor; 0 when the subtraction is off
  double k() const {
    if(!subtractSameSignBkg) return 0.;
    if(clamped()) return 1.;
    return ssSide > 0. ? osSide/ssSide : 0.;
  }
  double signal() const {
    if(clamped()) return osPeak + osSide - removed;
    return osPeak + osSide - k()*(ssPeak + ssSide);
  }
  // N = OS_peak - OS_side*SS_peak/SS_side, four independent counts
  double var() const {
    if(k() == 0.) return osPeakE2 + osSideE2;
    if(clamped()) return osPeakE2 + osSideE2 + ssPeakE2 + ssSideE2;   // clamped bins ignored
    const double r = ssPeak/ssSide, kk = k();
    return osPeakE2 + r*r*osSideE2 + kk*kk*ssPeakE2 + kk*kk*r*r*ssSideE2;
  }
  // count whose Poisson error equals the propagated one
  double effectiveCount() const { double v = var(); return v > 0. ? signal()*signal()/v : 0.; }
};

void calculateZBosonYield(){

  auto getSS = [](TFile *f, const char *name){
    TH1D *h = nullptr; f->GetObject(name, h);
    if(!h && subtractSameSignBkg){ printf("ERROR: %s missing from %s\n", name, f->GetName()); }
    return h;
  };
  auto report = [](const char *lbl, const ZCounts &z){
    if(!subtractSameSignBkg || z.clamped()){
      if(z.clamped()){
        printf("N_Z %-7s: OS %8.1f  SS %6.1f  -> OS - SS (bins < 0 -> 0) %8.1f +- %6.1f  (removed %.2f%%)\n", lbl,
               z.osPeak + z.osSide, z.ssPeak + z.ssSide, z.signal(), sqrt(z.var()), 100.*z.removed/(z.osPeak + z.osSide));
        return;
      }
      printf("N_Z %-7s: raw %8.1f +- %6.1f  (same sign %.1f, %.2f%%; zBkg in inclusiveJetsPerZSys_caloJets.C)\n", lbl, z.signal(), sqrt(z.var()),
             z.ssPeak + z.ssSide, 100.*(z.ssPeak + z.ssSide)/z.signal());
      return;
    }
    printf("N_Z %-7s: OS %8.1f  SS %6.1f  k = %6.2f +- %5.2f  (OS/SS sidebands %7.1f / %5.1f)  -> %8.1f +- %6.1f  (bkg %.1f%%)\n",
           lbl, z.osPeak + z.osSide, z.ssPeak + z.ssSide, z.k(),
           z.ssSide > 0. ? z.k()*sqrt(z.osSideE2/(z.osSide*z.osSide) + z.ssSideE2/(z.ssSide*z.ssSide)) : 0.,
           z.osSide, z.ssSide, z.signal(), sqrt(z.var()),
           100.*(1. - z.signal()/(z.osPeak + z.osSide)));
  };

  printf("muon reco eff: %s\n", useTagAndProbeMuonEff ? "data tag and probe, coarse classes (muonRecoEff_tagAndProbe.h)"
                                : (useCoarseMuonEff ? "simulation, coarse classes" : "simulation, 10% classes (muonRecoEff_10pctBins.h)"));
  if(subtractSameSignBkg && sameSignUnscaledClamped) printf("same-sign subtraction: on, unscaled, per-bin OS - SS < 0 counts zero\n");
  else printf("same-sign subtraction: %s (peak %g-%g, sidebands %g-%g and %g-%g GeV)\n", subtractSameSignBkg ? "on" : "off",
              zPeakLo, zPeakHi, zMassLo, zPeakLo, zPeakHi, zMassHi);

  if(subtractSameSignBkg && !sameSignUnscaledClamped && !(zMassLo < zPeakLo && zPeakLo < zPeakHi && zPeakHi < zMassHi)){
    printf("ERROR: peak %g-%g must sit strictly inside the window %g-%g\n", zPeakLo, zPeakHi, zMassLo, zMassHi);
  }

  ZCounts zpp;
  TH1D *ssPP = getSS(file_pp_SingleMuon, "h_dimuonMass_sameSign");
  zpp.add(h_dimuonMass_pp, ssPP);
  if(subtractSameSignBkg && sameSignUnscaledClamped) zpp.setClamped({h_dimuonMass_pp}, {ssPP});
  const double effPP = useTagAndProbeMuonEff ? muonRecoEffTnPPP : muEffPP;
  NZ_pp = zpp.signal()/(effPP*effPP);
  NZraw_pp = zpp.effectiveCount();
  report("pp", zpp);
  printf("N_Z pp     : corrected %9.1f\n", NZ_pp);

  // ultraFine slices s = 1..16 (5% each); 10% class (s-1)/2
  double *nz[NCoarse]    = {&NZ_C1, &NZ_C2, &NZ_C3, &NZ_C4};
  double *nzRaw[NCoarse] = {&NZraw_C1, &NZraw_C2, &NZraw_C3, &NZraw_C4};
  for(int ci = 0; ci < NCoarse; ci++){
    // k from the whole class, then slice by slice so each gets its own efficiency
    ZCounts zc;
    TH1D *os[17] = {nullptr}, *ss[17] = {nullptr};
    bool ok = true;
    for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){
      file_PbPb_SingleMuon->GetObject(Form("h_dimuonMass_C%d", si), os[si]);
      if(!os[si]){ printf("ERROR: h_dimuonMass_C%d missing from %s\n", si, zCountFilePbPb); ok = false; break; }
      ss[si] = getSS(file_PbPb_SingleMuon, Form("h_dimuonMass_sameSign_C%d", si));
      zc.add(os[si], ss[si]);
    }
    if(!ok){ *nz[ci] = -1.; *nzRaw[ci] = -1.; continue; }
    if(subtractSameSignBkg && sameSignUnscaledClamped){
      std::vector<TH1D*> vo, vs;
      for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){ vo.push_back(os[si]); vs.push_back(ss[si]); }
      zc.setClamped(vo, vs);
    }
    if(subtractSameSignBkg && !zc.clamped() && zc.ssSide <= 0.) printf("WARNING: no same-sign sideband entries in %s, not subtracted\n", coarseLabel[ci]);

    const double k = zc.k();
    double corr = 0.;
    for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){
      ZCounts z; z.add(os[si], ss[si]);
      const double n = zc.clamped() ? (z.osPeak + z.osSide)*zc.signal()/(zc.osPeak + zc.osSide)
                                    : (z.osPeak + z.osSide) - k*(z.ssPeak + z.ssSide);
      const double eff = useTagAndProbeMuonEff ? muonRecoEffTnP[ci] : (useCoarseMuonEff ? muEffCoarse[ci] : muonRecoEff10[(si-1)/2]);
      corr += n/(eff*eff);
    }
    *nz[ci] = corr;
    *nzRaw[ci] = zc.effectiveCount();
    report(coarseLabel[ci], zc);
    printf("N_Z %-7s: corrected %9.1f\n", coarseLabel[ci], corr);
  }

  return;

}

void normalizeUnfoldedHistogramsByZBosonYield(){

  TH1D *h[4] = {h_C1_unfold, h_C2_unfold, h_C3_unfold, h_C4_unfold};
  TH1D *f[4] = {h_C1_fine,   h_C2_fine,   h_C3_fine,   h_C4_fine};

  if(useTAANormalization){
    h_pp_unfold->Scale(1./lumiPP_mb);                              // -> d sigma [mb]
    h_pp_fine  ->Scale(1./lumiPP_mb);
    for(int ci = 0; ci < 4; ci++){
      double nEvt = lumiPbPb_mb*sigmaPbPb_mb*coarseFrac[ci];
      double taa  = coarseNcoll[ci]/sigmaNN_mb;                    // mb^-1
      h[ci]->Scale(1./(nEvt*taa));                                 // -> mb
      f[ci]->Scale(1./(nEvt*taa));
      printf("T_AA norm %-7s: N_evt = %.4g, T_AA = %.4g mb^-1\n", coarseLabel[ci], nEvt, taa);
    }
    return;
  }

  const double nz[4] = {NZ_C1, NZ_C2, NZ_C3, NZ_C4};
  h_pp_unfold->Scale(1./NZ_pp);
  h_pp_fine  ->Scale(1./NZ_pp);
  for(int ci = 0; ci < 4; ci++){
    h[ci]->Scale(1./nz[ci]);
    f[ci]->Scale(1./nz[ci]);
  }

  return;

}

void calculateUnfoldedPbPbToPPRatio(){

  r_C4 = (TH1D*) h_C4_unfold->Clone("r_C4");
  r_C4->Divide(h_C4_unfold,h_pp_unfold,1,1,"");

  r_C3 = (TH1D*) h_C3_unfold->Clone("r_C3");
  r_C3->Divide(h_C3_unfold,h_pp_unfold,1,1,"");

  r_C2 = (TH1D*) h_C2_unfold->Clone("r_C2");
  r_C2->Divide(h_C2_unfold,h_pp_unfold,1,1,"");

  r_C1 = (TH1D*) h_C1_unfold->Clone("r_C1");
  r_C1->Divide(h_C1_unfold,h_pp_unfold,1,1,"");

  return;

}

void calculateSystematicFromZBosonYield(){

  R_C4 = (TH1D*) r_C4->Clone("R_C4");
  R_C3 = (TH1D*) r_C3->Clone("R_C3");
  R_C2 = (TH1D*) r_C2->Clone("R_C2");
  R_C1 = (TH1D*) r_C1->Clone("R_C1");

  if(useTAANormalization){
    // Glauber <T_AA> uncertainty, relative, on each bin. Luminosity uncertainties
    // (global) are not included.
    TH1D *R[4] = {R_C1, R_C2, R_C3, R_C4};
    for(int ci = 0; ci < 4; ci++)
      for(int i = 0; i < R[ci]->GetSize(); i++)
        R[ci]->SetBinError(i, R[ci]->GetBinContent(i)*coarseNcollE[ci]/coarseNcoll[ci]);
    stylizeSystematics(R_C1,R_C2,R_C3,R_C4);
    return;
  }

  for(int i = 0; i < R_C4->GetSize(); i++){
    R_C4->SetBinError(i,1./TMath::Sqrt(NZ_C4));
    R_C3->SetBinError(i,1./TMath::Sqrt(NZ_C3));
    R_C2->SetBinError(i,1./TMath::Sqrt(NZ_C2));
    R_C1->SetBinError(i,1./TMath::Sqrt(NZ_C1));
  }

  stylizeSystematics(R_C1,R_C2,R_C3,R_C4);

  return;

}

void drawJetsPerZ(){
  
  leg = new TLegend(0.3,0.7,0.68,0.88);
  leg->SetBorderSize(0);
  leg->SetTextSize(0.04);
  leg->AddEntry(h_C4_unfold,"PbPb 50-80%","p");  
  leg->AddEntry(h_C3_unfold,"PbPb 30-50%","p");
  leg->AddEntry(h_C2_unfold,"PbPb 10-30%","p");
  leg->AddEntry(h_C1_unfold,"PbPb 0-10%","p");


  canv_prime = new TCanvas("canv_prime","canv_prime",700,700);
  canv_prime->cd();
  pad_prime = new TPad("pad_prime","pad_prime",0,0,1,1);
  pad_prime->SetLeftMargin(0.2);
  pad_prime->SetBottomMargin(0.15);
  //  pad->SetLogy();
  //pad->SetLogx();
  pad_prime->Draw();
  pad_prime->cd();
  R_C1->SetTitle("");
  R_C1->SetStats(0);
  R_C1->GetYaxis()->SetTitleOffset(2.0);
  //R_C1->GetYaxis()->SetTitle("#it{R}_{AA}^{jet}");
  R_C1->GetYaxis()->SetTitle(useTAANormalization
    ? "#frac{1}{#it{N}_{evt} #LT#it{T}_{AA}#GT} #frac{d#it{N}_{jet}^{PbPb}}{d#it{p}_{T}} #scale[3.0]{/} #frac{d#sigma_{jet}^{pp}}{d#it{p}_{T}}"
    : "#frac{1}{#it{N}_{Z}^{PbPb}} #frac{d#it{N}_{jet}^{PbPb}}{d#it{p}_{T}} #scale[3.0]{/} #frac{1}{#it{N}_{Z}^{pp}} #frac{d#it{N}_{jet}^{pp}}{d#it{p}_{T}}");
  R_C1->GetXaxis()->SetTitle("Jet #it{p}_{T} [GeV]");
  //R_C1->GetYaxis()->SetRangeUser(0,1.);
  R_C1->GetYaxis()->SetRangeUser(0,2.);
  R_C1->GetXaxis()->SetRangeUser(newAxis[0],newAxis[N_edge-1]);
  R_C1->Draw("e2");
  r_C1->Draw("same");
  R_C2->Draw("e2 same");
  r_C2->Draw("same");
  R_C3->Draw("e2 same");
  r_C3->Draw("same");
  R_C4->Draw("e2 same");
  r_C4->Draw("same");
    TLine *li = new TLine();
  li->SetLineStyle(7);
  li->DrawLine(newAxis[0],1,newAxis[N_edge-1],1);
  leg->Draw();

  canv_prime->SaveAs("../../figures/JetsPerZ/JetsPerZ_lightJets" + figSuffix() + ".pdf");

  return;
  
}

// PbPb/pp Jets-per-Z against published inclusive-jet R_AA, one panel per class.
// Jets/Z equals R_AA only if Z production scales with N_coll and the jet
// selections match, which they do not exactly (ATLAS |y| < 2.8, here |eta| < 1.6),
// so read this as a comparison of shapes more than of normalization. The
// published points carry the errors buildPubDataHistograms gives them
// (HEPData e1, statistical).
// Published series, as mapped in buildPubDataHistograms:
//   ATLAS PLB 790 (2019) 108, HEPData ins1673184, Tables 19 / 20 / 22 / 24
//   CMS JHEP 05 (2021) 284,   HEPData ins1848440, Figure 7-3 series y1..y4
void drawJetsPerZVsPublished(){

  TH1 *ours[4]  = {r_C1, r_C2, r_C3, r_C4};
  TH1 *zsyst[4] = {R_C1, R_C2, R_C3, R_C4};
  TH1 *atlas[4] = {h_pubATLAS_C1, h_pubATLAS_C2, h_pubATLAS_C3, h_pubATLAS_C4};
  TH1 *cms[4]   = {h_pubCMS_C1, h_pubCMS_C2, h_pubCMS_C3, h_pubCMS_C4};
  const char *cent[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};

  const double xLo = newAxis[0], xHi = newAxis[N_edge-1];

  TCanvas *canv = new TCanvas("canv_vsPub","canv_vsPub",1100,1000);
  canv->Divide(2,2,0.001,0.001);

  // bottom of the 50-80% panel: the only region every class leaves empty
  TLegend *legPub = makeLegend(0.20,0.17,0.70,0.42,0.045);

  for(int i = 0; i < 4; i++){

    canv->cd(i+1);
    gPad->SetLeftMargin(0.15);  gPad->SetRightMargin(0.04);
    gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06);
    gPad->SetTickx(1); gPad->SetTicky(1);

    TH1F *fr = gPad->DrawFrame(xLo,0.,xHi,1.4);
    fr->GetXaxis()->SetTitle("Jet #it{p}_{T} [GeV]");
    fr->GetYaxis()->SetTitle("PbPb / pp");
    fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
    fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045);
    fr->GetYaxis()->SetTitleOffset(1.35);

    TH1 *z = (TH1*) zsyst[i]->Clone(Form("vsPub_zsyst_%d",i));
    z->SetDirectory(0);
    z->SetFillColorAlpha(kGray+1,0.5); z->SetLineWidth(0); z->SetMarkerSize(0);
    z->Draw("e2 same");

    TH1 *a = (TH1*) atlas[i]->Clone(Form("vsPub_atlas_%d",i));
    a->SetDirectory(0);
    styleH(a, okabeHex[6], markOpenCircle, 1.3);
    a->Draw("e1 same");

    TH1 *m = (TH1*) cms[i]->Clone(Form("vsPub_cms_%d",i));
    m->SetDirectory(0);
    styleH(m, okabeHex[5], markOpenSquare, 1.3);
    m->Draw("e1 same");

    TH1 *o = (TH1*) ours[i]->Clone(Form("vsPub_ours_%d",i));
    o->SetDirectory(0);
    styleH(o, hexData, markFilledCircle, 1.2);
    o->Draw("e1 same");

    TLine *one = new TLine(xLo,1.,xHi,1.);
    one->SetLineStyle(7); one->SetLineColor(kGray+2);
    one->Draw();

    TLatex lat; lat.SetNDC(); lat.SetTextFont(42);
    lat.SetTextSize(0.055); lat.DrawLatex(0.70,0.88,cent[i]);

    if(i == 3){
      legPub->AddEntry(o, useTAANormalization ? "#it{R}_{AA}, #it{T}_{AA}-normalized (this analysis)"
                                              : "Jets / #it{N}_{Z}, PbPb / pp (this analysis)","pe");
      legPub->AddEntry(z, useTAANormalization ? "#LT#it{T}_{AA}#GT uncertainty" : "#it{N}_{Z} uncertainty","f");
      legPub->AddEntry(a,"ATLAS #it{R}_{AA}, PLB 790 (2019) 108","pe");
      legPub->AddEntry(m,"CMS #it{R}_{AA}, JHEP 05 (2021) 284","pe");
      legPub->Draw();
    }

  }

  savePdfTight(canv,"../../figures/JetsPerZ/JetsPerZ_lightJets_vsPublished" + figSuffix() + ".pdf");

  return;

}

// Per-class spectra for the central-to-peripheral ratios, which the PbPb/pp
// figures above never expose on their own.
//   jetsPerZ_{pp,C1..C4}       newAxis, per Z per GeV per unit eta
//   jetsPerZ_fine_{pp,C1..C4}  5 GeV scan axis, per Z, counts (no width/eta)
//   NZ, NZraw                  TVectorD {pp, C1, C2, C3, C4}, efficiency-
//                              corrected and raw; NZraw is the effective count
//                              N^2/var after the same-sign subtraction, so
//                              1/NZraw is still the relative variance
//   config                     TNamed recording the switches behind the file
void writeJetsPerZSpectra(){

  TString path = outputRootPath + (useCaloJets ? "_caloJets" : "_PFJets") + figSuffix() + ".root";
  gSystem->mkdir(gSystem->DirName(path), true);
  TFile *wf = TFile::Open(path, "recreate");
  if(!wf || wf->IsZombie()){ printf("ERROR: cannot write %s\n", path.Data()); return; }

  const char *sys[5] = {"pp","C1","C2","C3","C4"};
  TH1D *hr[5] = {h_pp_unfold, h_C1_unfold, h_C2_unfold, h_C3_unfold, h_C4_unfold};
  TH1D *hf[5] = {h_pp_fine,   h_C1_fine,   h_C2_fine,   h_C3_fine,   h_C4_fine};
  for(int i = 0; i < 5; i++){
    hr[i]->Write(Form("jetsPerZ_%s", sys[i]));
    hf[i]->Write(Form("jetsPerZ_fine_%s", sys[i]));
  }

  TVectorD nz(5), nzRaw(5);
  nz[0] = NZ_pp;  nz[1] = NZ_C1;  nz[2] = NZ_C2;  nz[3] = NZ_C3;  nz[4] = NZ_C4;
  nzRaw[0] = NZraw_pp; nzRaw[1] = NZraw_C1; nzRaw[2] = NZraw_C2; nzRaw[3] = NZraw_C3; nzRaw[4] = NZraw_C4;
  nz.Write("NZ");
  nzRaw.Write("NZraw");

  TNamed("config", Form("jets=%s%s doUnfolding=%d doFakeJetSubtraction=%d useMinBiasOnly=%d "
                        "useCoarseMuonEff=%d useTagAndProbeMuonEff=%d useTAANormalization=%d recoFloor=%g zWindow=%g-%g subtractSameSignBkg=%d sameSignUnscaledClamped=%d zPeak=%g-%g zFile=%s",
                        useCaloJets ? "calo" : "PF", useCaloMatchedPF ? " caloMatched" : "", doUnfolding, doFakeJetSubtraction, useMinBiasOnly,
                        useCoarseMuonEff, useTagAndProbeMuonEff, useTAANormalization, recoFloor, zMassLo, zMassHi, subtractSameSignBkg, sameSignUnscaledClamped, zPeakLo, zPeakHi, zCountFilePbPb)).Write();
  wf->Close();
  printf("wrote %s\n", path.Data());

  return;

}

// unfold: -1 keeps doUnfolding as set above, 0/1 overrides it
// floor:  < 0 keeps recoFloor; e.g. 50 to quote the spectra from 50 GeV (the
//         JEU macros in src/unfoldTest use 50). Output names gain _recoFloor<N>.
// caloMatchedPF: with caloJets = false, the calo-matched PF chain (useCaloMatchedPF)
// mbCaloMatched: with caloJets = false and caloMatchedPF = false, plain PF with a
// calo-matched PbPb MinBias leg (useMBCaloMatched)
int calculateJetsPerZ(bool caloJets = true, int unfold = -1, double floor = -1., bool caloMatchedPF = false, bool mbCaloMatched = false){

  //////////////////////////////
  useCaloJets = caloJets;
  useCaloMatchedPF = caloMatchedPF && !caloJets;
  useMBCaloMatched = mbCaloMatched && !caloJets && !caloMatchedPF;
  if(unfold >= 0) doUnfolding = unfold;
  recoFloor = floor >= 0. ? floor : nominalFloor();

  //////////////////////////////
  openScanFiles();
  openPubDataFiles();
  buildPubDataHistograms();
  fetchHistograms();
  normalizeMinBiasDataByNEvent();
  cloneMinBiasDataHistogramsForDrawing();
  subtractFakeJetsFromMinBiasDataForDrawing();
  drawFakeJetsVsMinBiasData();
  stitchHistograms();
  fetchHistogramsMC();
  getMeasuredAndTruthHistograms();
  applyRecoFloor();
  defineRooUnfoldObjects();
  unfoldSpectra();
  rebinUnfoldedHistograms();
  normalizeUnfoldedHistogramsByPTAndEtaBinWidth();
  calculateZBosonYield();
  normalizeUnfoldedHistogramsByZBosonYield();
  calculateUnfoldedPbPbToPPRatio();
  calculateSystematicFromZBosonYield();
  drawJetsPerZ();
  drawJetsPerZVsPublished();
  writeJetsPerZSpectra();

  return -1;

}
