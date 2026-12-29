// general ROOT/C includes
#include <iostream>
#include "TFile.h"
#include "TRandom.h"
#include "TRandom2.h"
#include "TSystem.h"
#include "TTree.h"
#include "TH1F.h"
#include "TH1D.h"
#include "TProfile.h"
#include "TRandom.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TProfile2D.h"
#include <TF1.h>
#include "assert.h"
#include <fstream>
#include "TMath.h"
#include "TH2F.h"
#include "TH2D.h"
#include "TMath.h"
#include <TNtuple.h>
#include "TChain.h"
#include <TString.h>
#include <TLatex.h>
#include <TCut.h>
#include "TDatime.h"
#include <vector>
#include "TCanvas.h"
#include <dirent.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

// event map
#include "../../../eventMap/eventMap.h"
#include "../../../headers/AnalysisSetup/ptRelMuPt3D.h"   // ptRel x muon pT x jet pT (2026-10-09)
#include "../../../headers/AnalysisSetup/ptRelDeepCSV3D.h" // ptRel x jet pT x CSVv2 (2026-10-22; DeepCSV until the same day)
#include "../../../headers/AnalysisSetup/zJetBalance.h" // Z+jet pT balance, doZJetBalance (2026-11-18)
#include "../../../headers/AnalysisSetup/system8.h"      // System8 away-jet and negative-tag maps (2026-10-26)
#include "../../../headers/AnalysisSetup/muonIP3D.h"     // muon ln|IP3D| maps for the IP3D template fit (2026-10-27)
// jet corrector
#include "../../../JetEnergyCorrections/JetCorrector.h"
// jet uncertainty
#include "../../../JetEnergyCorrections/JetUncertainty.h"
// general analysis variables
#include "../../../headers/AnalysisSetupV2p3.h"
// JERCorrection params
#include "../../../headers/fitParameters/JERCorrectionParams_PYTHIA_mu12.h"
TF1 *fitFxn_PYTHIA_JERCorrection;
// JER-correction function
#include "../../../headers/fitFunctions/fitFxn_PYTHIA_JERCorrection.h"
// HLT fit params/fxn
#include "../../../headers/fitParameters/HLTFitParams_pp.h"
TF1 *fitFxn_pp_HLT;
#include "../../../headers/fitFunctions/fitFxn_pp_HLT.h"
// eta-phi mask function
#include "../../../headers/functions/etaPhiMask.h"
// getDr function
#include "../../../headers/functions/getDr.h"
// getJetPtBin function
#include "../../../headers/functions/getJetPtBin.h"
// getCentBin function
#include "../../../headers/functions/getCentBin_v2.h"
// getPtRel function
#include "../../../headers/functions/getPtRel.h"
// isQualityMuon_hybridSoft function
#include "../../../headers/functions/isQualityMuon_hybridSoft.h"
// isQualityMuon_tight function
#include "../../../headers/functions/isQualityMuon_tight.h"
// isWDecayMuon function
#include "../../../headers/functions/isWDecayMuon.h"
// triggerIsOn function
#include "../../../headers/functions/triggerIsOn.h"
// pthat filter function
#include "../../../headers/functions/passesLeadingGenJetPthatFilter.h"
// JetTrkMax filter function
#include "../../../headers/functions/jet_filter/passesJetTrkMaxFilter.h"
// print introduction
#include "../../../headers/introductions/printIntroduction_pp_scan_V3p7.h"
// analysis config
#include "../../../headers/config/config_pp.h"
//#include "../../../headers/config/config_pp_SingleMuon.h"
//#include "../../../headers/config/config_pp_MB.h"
// read config
#include "../../../headers/config/readConfig.h"
// shared scanning helpers
#include "../scan_jet_corrections.h"
#include "../scan_muon_tag.h"
// dataset naming functions
#include "../../../headers/functions/getDatasetName/getDatasetName_pp.h"
#include "../../../headers/functions/getInputFileName/getInputFileName_pp.h"
#include "../../../headers/functions/configureOutputDatasetName/configureOutputDatasetName_pp.h"
// calo-jet match jet ID for PF jets (config_pp.h: requireCaloJetMatch)
#include "../scan_calo_jet_match.h"
// dimuon mass calculation
#include "../../../headers/functions/calculateDimuonMass.h"




// initialize histograms
// ~~~~~~~~~ event variables ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// ----------------------------------- inclusive events -------------------
TH1D *h_eventsBeforeSelection;
TH1D *h_eventsAfterSelection;
TH1D *h_vz;
TH1D *h_hiBin;
// -----------------------------------------events w/ muTrigger----- -------
TH1D *h_vz_triggerOn;
TH1D *h_hiBin_triggerOn;
// -----------------------------------------events w/ jetTrigger----- -------
TH1D *h_vz_jet15;
TH1D *h_hiBin_jet15;
TH1D *h_vz_jet30;
TH1D *h_hiBin_jet30;
TH1D *h_vz_jet40;
TH1D *h_hiBin_jet40;
TH1D *h_vz_jet60;
TH1D *h_hiBin_jet60;
TH1D *h_vz_jet80;
TH1D *h_hiBin_jet80;
TH1D *h_vz_jet100;
TH1D *h_hiBin_jet100;
// LUMINOSITY CROSS-CHECK between primary datasets. An event firing both
// HLT_HIAK4PFJet100 and HLT_HIL3Mu12 is written to BOTH HighEGJet and
// SingleMuon, so a HighEGJet scan and a SingleMuon scan must count the same
// number of them -- unless the two scans cover different luminosity, which
// would bias jets per Z directly. Filled after the event selection only, before
// any config-dependent trigger requirement, so the count does not depend on
// which dataset or trigger flags a scan was run with. The per-run version
// localizes a mismatch to missing runs/files.
TH1D *h_vz_jet100_mu12;
TH1D *h_run_jet100_mu12;
// -----------------------------------------events w/ incl. reco jet -------
TH1D *h_vz_jet;
TH1D *h_hiBin_jet;
// ----------------------- events w/ incl. reco jet + incl. reco muon tag --
TH1D *h_vz_inclRecoMuonTag;
TH1D *h_hiBin_inclRecoMuonTag;
// ---------- events w/ incl. reco jet + incl. reco muon tag + trigger on --
TH1D *h_vz_inclRecoMuonTag_triggerOn;
TH1D *h_hiBin_inclRecoMuonTag_triggerOn;
// ~~~~~~~~~ leading jet pT per event, per trigger bit (for efficiency turn-on) ~
TH1D *h_leadJetPt_jet15;
TH1D *h_leadJetPt_jet30;
TH1D *h_leadJetPt_jet40;
TH1D *h_leadJetPt_jet60;
TH1D *h_leadJetPt_jet80;
TH1D *h_leadJetPt_jet100;

// ---------------- pp jet trigger efficiency ------------------------------
//
// The h_leadJetPt_jetXX histograms above are already the NUMERATORS: leading
// offline jet pT, filled once per event when that HLT bit fired.  What was
// missing is a denominator, so no efficiency could be formed.  Two methods
// are supported here.
//
// 1. ABSOLUTE, against an unbiased sample.  eff(JetX) =
//      h_leadJetPt_jetX / h_leadJetPt_all
//    Only valid when the sample carries no jet-trigger requirement, i.e. run
//    on MinBias with EVERY applyJetNNTrigger = false.  config_pp.h currently
//    ships applyJet80Trigger = true, and that cut is a hard `continue`, so
//    leaving it on silently makes the denominator the Jet80 sample and the
//    "efficiency" comes out flat at 1 by construction.  h_nEventsNoJetTrigSel
//    below records whether the run was actually unbiased.
//
// 2. BOOTSTRAP / reference-trigger, for where MinBias runs out of statistics.
//      eff(JetB | JetA) = h_leadJetPt_jetA_and_jetB / h_leadJetPt_jetA
//    valid on the plateau of the lower-threshold trigger JetA.  Chained
//    15 -> 30 -> 40 -> 60 -> 80 -> 100 so each step overlaps the previous
//    one's plateau.
//
// PRESCALES: these HLT paths are prescaled, and a prescale draw is random and
// independent of jet pT, so it scales the measured efficiency by a constant
// 1/prescale without distorting the turn-on SHAPE.  The plateau therefore
// sits at 1/prescale, not 1, and must be normalized to 1 by hand.  The
// h_prescale_jetXX histograms record the prescale values actually seen so
// that normalization can be checked rather than assumed.
//
// pT REFERENCE: leadingRecoJetPt is JEC-corrected, which is the right axis
// because the efficiency gets applied to the corrected analysis spectrum.
// The raw-pT twin is filled alongside as a cross-check, using the raw pT OF
// THE SAME JET (the corrected-pT leader), not a separately-found raw leader.
TH1D *h_leadJetPt_all;
TH1D *h_leadJetPt_jet15_and_jet30;
TH1D *h_leadJetPt_jet30_and_jet40;
TH1D *h_leadJetPt_jet40_and_jet60;
TH1D *h_leadJetPt_jet60_and_jet80;
TH1D *h_leadJetPt_jet80_and_jet100;

TH1D *h_leadRawJetPt_all;
TH1D *h_leadRawJetPt_jet15;
TH1D *h_leadRawJetPt_jet30;
TH1D *h_leadRawJetPt_jet40;
TH1D *h_leadRawJetPt_jet60;
TH1D *h_leadRawJetPt_jet80;
TH1D *h_leadRawJetPt_jet100;

TH1D *h_prescale_jet15;
TH1D *h_prescale_jet30;
TH1D *h_prescale_jet40;
TH1D *h_prescale_jet60;
TH1D *h_prescale_jet80;
TH1D *h_prescale_jet100;

// 2 bins: [0] = runs with no jet-trigger selection applied (denominator
// usable), [1] = runs with one applied (denominator biased). Lets a
// downstream macro refuse to compute an absolute efficiency from a bad file.
TH1D *h_nEventsNoJetTrigSel;
// ~~~~~~~~~ jet variables ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// ----------------------------------------- incl. reco jets --------------
TH1D *h_inclRecoJetPt;
// Genuine raw-pT spectrum: x axis is em->rawpt, not JEC-corrected. Added to
// match PbPb_scan.C's h_inclRawJetPt, for a raw-pT-consistent PbPb/pp
// comparison against a raw-axis fake-jet estimate.
TH1D *h_inclRawJetPt;
// Calo-match diagnostics (scan_calo_jet_match.h), as in PbPb_scan.C. With
// requireCaloJetMatch off they show the full dR distribution, for choosing
// caloMatchDr; with it on, the cut has already been applied and they stop at
// caloMatchDr. A PF jet with no calo jet in the event is filled at dR = 9.9
// (overflow).
TH2D *h_caloJetDr_inclRecoJetPt;
TH2D *h_caloJetDr_inclRecoJetPt_inclRecoMuonTag_triggerOn;
// raw pT of the closest calo jet vs PF jet pT, for jets with one inside caloMatchDr
TH2D *h_caloJetRawPt_inclRecoJetPt;

// jetTrkMax filter diagnostics, mirroring PbPb_scan.C. Filled immediately
// BEFORE and immediately AFTER the passesJetTrkMaxFilter block with nothing
// in between, so post/pre is that one cut's rejection rate measured inside a
// single scan rather than by pairing two scans taken with the flag flipped.
// Needed on the pp side too because the filter is currently ON for every pp
// input to calculateRAA.C but OFF for PbPb MinBias and PbPb Jet60, so the
// bias on the PbPb/pp ratio depends on both sides.
// Both filled regardless of doJetTrkMaxFilter: with the flag off they are
// identical by construction, a null check on the bookkeeping.
TH1D *h_inclRecoJetPt_preTrkMaxFilter;
TH1D *h_inclRecoJetPt_postTrkMaxFilter;
// trkMax/jetPt vs jetPt, filled pre-filter, so the 0.01 / 0.98 cut positions
// can be seen against the actual distribution.
TH2D *h_jetTrkMaxFraction_jetPt;
// Same quantity against RAW pT, so one scan settles whether the cut should be
// trkMax/rawPt or trkMax/correctedPt. Measured JEC factor <corr>/<raw> is
// 1.154-1.189 across centrality, so the corrected-pT reference currently in
// use makes the nominal 0.01 lower cut behave like ~0.0115-0.0119 on the raw
// fraction. That factor is nearly centrality-flat (3% spread), so it is a
// definitional issue rather than a source of centrality bias.
TH2D *h_jetTrkMaxFractionRaw_rawJetPt;

TH1D *h_muTaggedRecoJetPt;
TH1D *h_muTaggedRecoJetPt_triggerOn;
TH1D *h_inclRecoJetEta;
TH1D *h_inclRecoJetPhi;
TH2D *h_inclRecoJetPt_inclRecoJetEta;
TH2D *h_inclRecoJetPt_inclRecoJetPhi;
TH2D *h_inclRecoJetEta_inclRecoJetPhi[NJetPtIndices];
// ------------------------------ incl. reco jets + incl. reco muon tag ----
TH1D *h_inclRecoJetPt_inclRecoMuonTag;
TH1D *h_inclRecoJetEta_inclRecoMuonTag;
TH1D *h_inclRecoJetPhi_inclRecoMuonTag;
TH2D *h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag;
TH2D *h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag;
TH2D *h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[NJetPtIndices];
// ------------------ incl. reco jets + incl. reco muon tag + trigger on ----
TH1D *h_inclRecoJetPt_inclRecoMuonTag_triggerOn;
TH1D *h_inclRecoJetEta_inclRecoMuonTag_triggerOn;
TH1D *h_inclRecoJetPhi_inclRecoMuonTag_triggerOn;
TH2D *h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn;
TH2D *h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn;
//TH2D *h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_triggerOn[NJetPtIndices];
// ~~~~~~~~~ muon variables ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
TH1D *h_inclMuPt;
TH2D *h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn;
TH3D *h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn;   // ptRelMuPt3D.h
TH3D *h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn = nullptr;   // ptRelDeepCSV3D.h, doCSVv2Map
TH3D *h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn = nullptr;   // ptRelDeepCSV3D.h, doDeepCSVMap (2026-11-16)
TH2D *h_zJetXjz_zPt = nullptr;   // zJetBalance.h, doZJetBalance (2026-11-18)
TH1D *h_zPt_zJet = nullptr;
TH3D *h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn = nullptr, *h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn = nullptr;   // system8.h, doSystem8Maps
TH3D *h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn = nullptr, *h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn = nullptr;   // muonIP3D.h, doMuonIP3DMaps
TH2D *h_mupt_recoJetPt_inclRecoMuonTag_triggerOn;
TH2D *h_mueta_recoJetPt_inclRecoMuonTag_triggerOn;
TH2D *h_muphi_recoJetPt_inclRecoMuonTag_triggerOn;
TH2D *h_muJetDr_recoJetPt;

// MUON TRIGGER EFFICIENCY: per-muon HLT_HIL3Mu12 efficiency = pass / all,
// in muon pT vs eta. Meaningful only over an unbiased sample
// (doMinBiasSample) or a jet-triggered one (doHighEGJetSample); over
// SingleMuon every event fired a muon trigger. Probes are tight-ID muons with
// |eta| < 2.4 (project eta to choose the acceptance). Only events with
// HLT_HIL3Mu12 prescale 1 are used, unweighted, so pass/all is binomial. The
// trigger bit cannot say which muon fired it, so all/pass drop a probe when
// another reco muon (any quality) has pT > 10 GeV; the _noVeto versions keep
// every probe so the size of that effect can be checked.
TH2D *h_muTrigEff_all;
TH2D *h_muTrigEff_pass;
TH2D *h_muTrigEff_all_noVeto;
TH2D *h_muTrigEff_pass_noVeto;
TH1D *h_muTrigEff_mu12Prescale;
TH1D *h_dimuonMass;
TH1D *h_dimuonMass_sameSign;




///////////////////////  start the program
void pp_scan(TString inputFile, TString outputFile); // forward declaration

// standalone entry point: pp_scan(N) reads file N from the list and writes to EOS
// sample (2026-12-08): overrides the dataset and jet-trigger flags of config_pp.h, so the inclusive-jet legs of the
// stitch can be queued together (condor_pp_jetScans.py); every other flag stays the config's.
//   0 = config_pp.h as is
//   1 = MinBias (ZeroBias), no trigger requirement
//   2 = HighEGJet, HLT_HIAK4PFJet80
//   3 = HighEGJet, HLT_HIAK4PFJet100
// 1-3 also switch off the mu12 trigger-efficiency weight, as in the nominal pp jet scans (2026-7-6 / 7-27).
void pp_scan(int group = 1, int sample = 0){

  if(sample < 0 || sample > 3){ cout << "pp_scan: sample must be 0-3, got " << sample << endl; return; }
  if(sample > 0){
    doSingleMuonSample = false;
    doMinBiasSample    = (sample == 1);
    doHighEGJetSample  = (sample >= 2);
    applyJet15Trigger = applyJet30Trigger = applyJet40Trigger = applyJet60Trigger = false;
    applyAntiMu5Jet30Trigger = applyAntiMu5Jet40Trigger = applyAntiMu5Jet60Trigger = false;
    applyJet80Trigger  = (sample == 2);
    applyJet100Trigger = (sample == 3);
    applyMu12TriggerEfficiencyCorrection = false;
  }

  if(fillMu5){ muPtCut = 7.0; muPtMaxCut = 15.0; }
  else if(fillMu7){ muPtCut = 9.0; muPtMaxCut = 15.0; }
  else if(fillMu12){ muPtCut = 15.0; muPtMaxCut = 999.0; }

  std::string inputFileList = "";
  if(doSingleMuonSample) inputFileList = "../../../fileNames/fileNames_pp_SingleMuon.txt";
  else if(doMinBiasSample) inputFileList = "../../../fileNames/fileNames_pp_ZeroBias1_withCaloJets_fresh.txt";
  else if(doHighEGJetSample) inputFileList = "../../../fileNames/fileNames_pp_HighEGJet.txt";

  if(requireCaloJetMatch && useCaloJetsOverride){
    std::cout << "\033[1;31m requireCaloJetMatch is a PF-jet ID; it cannot be combined with useCaloJetsOverride \033[0m" << std::endl;
    return;
  }
  TString outputBaseDir = "/eos/cms/store/group/phys_heavyions/cbennett/scanningOutput/";
  TString outputDatasetName = configureOutputDatasetName(doSingleMuonSample,doMinBiasSample,doHighEGJetSample,
    applyJet15Trigger,applyJet30Trigger,applyJet40Trigger,applyJet60Trigger,applyJet80Trigger,applyJet100Trigger,
    applyAntiMu5Jet30Trigger,applyAntiMu5Jet40Trigger,applyAntiMu5Jet60Trigger,
    applyMu12TriggerEfficiencyCorrection,doJetTrkMaxFilter,doEtaPhiMask,doWDecayFilter,
    doJESCorrection,doBJetNeutrinoEnergyShift,doJERCorrection,
							 apply_JER_smear,apply_JEU_shift_up,apply_JEU_shift_down,muPtCut,muPtMaxCut,fillMu5,fillMu7,fillMu12, useCaloJetsOverride, useManualJEC, skipCaloL2L3Residual, requireCaloJetMatch);
  if(fillMu5 && weightMu5Prescale) outputDatasetName.Insert(outputDatasetName.Last('_'), "_mu5PrescaleWeighted");   // before the date
  if(jetEtaMaxOverride > 0)   // config_pp.h: reco-jet |eta| acceptance; before the date
    outputDatasetName.Insert(outputDatasetName.Last('_'), TString(Form("_jetEta%.1f", jetEtaMaxOverride)).ReplaceAll(".", "p"));
  TString outputDir = Form("%s%s",outputBaseDir.Data(),outputDatasetName.Data());

  if(group == 0){ // query mode for condor submit scripts
    cout << "INPUTFILELIST=" << inputFileList << endl;
    cout << "OUTPUTDIR=" << outputDir << endl;
    return;
  }

  std::ifstream instr(inputFileList.c_str(), std::ifstream::in);
  if(!instr.is_open()){ cout << "filelist not found!! Exiting..." << endl; return; }
  std::string filename; Int_t ifile = 0;
  while(instr >> filename){ ifile++; if(ifile == group) break; }
  if(ifile < group){
    cout << "File index " << group << " out of range (list has " << ifile << " files). Exiting." << endl;
    return;
  }
  TString inputFile = TString(filename.c_str());

  TString outputFile = Form("%s/pp_scan_output_%i.root",outputDir.Data(),group);

  if(gSystem->AccessPathName(outputDir)){
    std::cout << "\033[1;31m Output directory not found: \033[0m " << outputDir << std::endl;
    return;
  }

  pp_scan(inputFile, outputFile);
}

// condor entry point: called by jobManager with explicit file paths
void pp_scan(TString inputFile, TString outputFile){

  if(useCaloJetsOverride) doJetTrkMaxFilter = false; // force to false, jetTrk filter = 0 for every event in caloJet tree

  if(fillMu5){
    muPtCut = 7.0;
    muPtMaxCut = 15.0;
  }
  else if(fillMu7){
    muPtCut = 9.0;
    muPtMaxCut = 15.0;
  }
  else if(fillMu12){
    muPtCut = 15.0;
    //muPtMaxCut = 60.0;
    muPtMaxCut = 999.0;
  }
  else{};

  {
    std::string input = std::string(inputFile.Data());

    // TString inputDataset = "";
    // TString inputFileName = "";

    // inputDataset = getDatasetName(doSingleMuonSample,
    // 				doMinBiasSample,
    // 				doHighEGJetSample);

    // inputFileName = getInputFileName(doSingleMuonSample,
    // 				   doMinBiasSample,
    // 				   doHighEGJetSample);

    // TString input = Form("%s%s_%i.root",inputDataset.Data(),inputFileName.Data(),group);
    
    std::cout << "input dataset = " << input << std::endl;

    TString outputBaseDir = "/eos/cms/store/group/phys_heavyions/cbennett/scanningOutput/";

    TString outputDatasetName = "";
    outputDatasetName = configureOutputDatasetName(doSingleMuonSample,
						   doMinBiasSample,
						   doHighEGJetSample,
						   applyJet15Trigger,
						   applyJet30Trigger,
						   applyJet40Trigger,
						   applyJet60Trigger,
						   applyJet80Trigger,
						   applyJet100Trigger,
						   applyAntiMu5Jet30Trigger,
						   applyAntiMu5Jet40Trigger,
						   applyAntiMu5Jet60Trigger,
						   applyMu12TriggerEfficiencyCorrection,
						   doJetTrkMaxFilter,
						   doEtaPhiMask,
						   doWDecayFilter,
						   doJESCorrection,
						   doBJetNeutrinoEnergyShift,
						   doJERCorrection,
						   apply_JER_smear,
						   apply_JEU_shift_up,
						   apply_JEU_shift_down,
						   muPtCut,
						   muPtMaxCut,
						   fillMu5,
						   fillMu7,
						   fillMu12,
						   useCaloJetsOverride,
						   useManualJEC,
						   skipCaloL2L3Residual,
						   requireCaloJetMatch);
    if(fillMu5 && weightMu5Prescale) outputDatasetName.Insert(outputDatasetName.Last('_'), "_mu5PrescaleWeighted");   // before the date

    TString output = outputFile;

    std::cout << "output dataset = " << output << std::endl;

    // JET ENERGY CORRECTIONS
    vector<string> Files;
    // calo jets need the AK4Calo files: the AK4PF ones are ~1.1x where the calo
    // correction is ~1.3-1.8x, so loading PF files here was only harmless while
    // the jet pT came from the forest jtpt
    if(useCaloJetsOverride){
      Files.push_back("../../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_DATA_L2Relative_AK4Calo.txt"); // L2Relative correction
      // the AK4Calo residual is a copy of the AK4PF one (config_pp.h: skipCaloL2L3Residual)
      if(!skipCaloL2L3Residual) Files.push_back("../../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_DATA_L2L3Residual_AK4Calo.txt"); // L2L3Residual correction
      else std::cout << "\033[1;33m calo jets: L2L3Residual NOT applied (skipCaloL2L3Residual) \033[0m" << std::endl;
    }
    else{
      if(skipCaloL2L3Residual) std::cout << "\033[1;33m WARNING: skipCaloL2L3Residual is set but these are PF jets; ignored \033[0m" << std::endl;
      Files.push_back("../../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_DATA_L2Relative_AK4PF.txt"); // L2Relative correction
      Files.push_back("../../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_DATA_L2L3Residual_AK4PF.txt"); // L2L3Residual correction
    }
    // Files.push_back("../../../JetEnergyCorrections/Fall17_17Nov2017F_V6_DATA_L2Relative_AK4PF.txt"); // L2Relative correction
    // Files.push_back("../../../JetEnergyCorrections/Fall17_17Nov2017F_V6_DATA_L2L3Residual_AK4PF.txt"); // L2L3Residual correction
    JetCorrector JEC(Files);
    JetUncertainty JEU("../../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_Uncertainty_AK4PF.txt");
    /// >>>>>>>>>>>>>>> print out some info
    printIntroduction_pp_scan_V3p7();
    readConfig();
    // >>>>>>>>>>>>>>>> define histograms
    // ---------------------- event histograms --------------------------------
    h_eventsBeforeSelection = new TH1D("h_eventsBeforeSelection","events before selection",2,0,1);
    h_eventsAfterSelection = new TH1D("h_eventsAfterSelection","events before selection",2,0,1);
    // ------------ hiBin ---------------
    h_hiBin = new TH1D("h_hiBin","hiBin, inclusive events",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_triggerOn = new TH1D("h_hiBin_triggerOn","hiBin, events with triggerOn",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_jet15 = new TH1D("h_hiBin_jet15","hiBin, events with jet15",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_jet30 = new TH1D("h_hiBin_jet30","hiBin, events with jet30",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_jet40 = new TH1D("h_hiBin_jet40","hiBin, events with jet40",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_jet60 = new TH1D("h_hiBin_jet60","hiBin, events with jet60",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_jet80 = new TH1D("h_hiBin_jet80","hiBin, events with jet80",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_jet100 = new TH1D("h_hiBin_jet100","hiBin, events with jet100",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_jet = new TH1D("h_hiBin_jet","hiBin, events with inclRecoJet",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_inclRecoMuonTag = new TH1D("h_hiBin_inclRecoMuonTag","hiBin, events with inclRecoJet-inclRecoMuonTag",NhiBinBins,hiBinMin,hiBinMax);
    h_hiBin_inclRecoMuonTag_triggerOn = new TH1D("h_hiBin_inclRecoMuonTag_triggerOn","hiBin, events with inclRecoJet-inclRecoMuonTag-triggerOn",NhiBinBins,hiBinMin,hiBinMax);
    // ------------ vz ------------------
    h_vz = new TH1D("h_vz","vz, inclusive events",NVzBins,vzMin,vzMax);
    h_vz_triggerOn = new TH1D("h_vz_triggerOn","vz, triggerOn",NVzBins,vzMin,vzMax);
    h_vz_jet15 = new TH1D("h_vz_jet15","vz, events with jet15",NVzBins,vzMin,vzMax);
    h_vz_jet30 = new TH1D("h_vz_jet30","vz, events with jet30",NVzBins,vzMin,vzMax);
    h_vz_jet40 = new TH1D("h_vz_jet40","vz, events with jet40",NVzBins,vzMin,vzMax);
    h_vz_jet60 = new TH1D("h_vz_jet60","vz, events with jet60",NVzBins,vzMin,vzMax);
    h_vz_jet80 = new TH1D("h_vz_jet80","vz, events with jet80",NVzBins,vzMin,vzMax);
    h_vz_jet100 = new TH1D("h_vz_jet100","vz, events with jet100",NVzBins,vzMin,vzMax);
    h_vz_jet100_mu12 = new TH1D("h_vz_jet100_mu12","vz, events with jet100 && mu12",NVzBins,vzMin,vzMax);
    // 2017 5.02 TeV pp runs span 306546-306826; one bin per run
    h_run_jet100_mu12 = new TH1D("h_run_jet100_mu12","events with jet100 && mu12, per run;run;events",300,306540.5,306840.5);
    h_vz_jet = new TH1D("h_vz_jet","vz, events with inclRecoJet",NVzBins,vzMin,vzMax);
    h_vz_inclRecoMuonTag = new TH1D("h_vz_inclRecoMuonTag","vz, events with inclRecoJet-inclRecoMuonTag",NVzBins,vzMin,vzMax);
    h_vz_inclRecoMuonTag_triggerOn = new TH1D("h_vz_inclRecoMuonTag_triggerOn","vz, events with inclRecoJet-inclRecoMuonTag-triggerOn",NVzBins,vzMin,vzMax);
    // --- leading jet pT per event, per trigger bit (efficiency turn-on) ---
    h_leadJetPt_jet15  = new TH1D("h_leadJetPt_jet15", "leading jet p_{T}, Jet15 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet30  = new TH1D("h_leadJetPt_jet30", "leading jet p_{T}, Jet30 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet40  = new TH1D("h_leadJetPt_jet40", "leading jet p_{T}, Jet40 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet60  = new TH1D("h_leadJetPt_jet60", "leading jet p_{T}, Jet60 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet80  = new TH1D("h_leadJetPt_jet80", "leading jet p_{T}, Jet80 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet100 = new TH1D("h_leadJetPt_jet100","leading jet p_{T}, Jet100 fired",NPtBins,ptMin,ptMax);
    h_leadJetPt_jet15 ->Sumw2();
    h_leadJetPt_jet30 ->Sumw2();
    h_leadJetPt_jet40 ->Sumw2();
    h_leadJetPt_jet60 ->Sumw2();
    h_leadJetPt_jet80 ->Sumw2();
    h_leadJetPt_jet100->Sumw2();

    // ---- jet trigger efficiency: denominators, bootstrap pairs, raw twin ----
    h_leadJetPt_all = new TH1D("h_leadJetPt_all","leading jet p_{T}, no trigger requirement",NPtBins,ptMin,ptMax);
    h_leadJetPt_jet15_and_jet30  = new TH1D("h_leadJetPt_jet15_and_jet30", "leading jet p_{T}, Jet15 && Jet30 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet30_and_jet40  = new TH1D("h_leadJetPt_jet30_and_jet40", "leading jet p_{T}, Jet30 && Jet40 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet40_and_jet60  = new TH1D("h_leadJetPt_jet40_and_jet60", "leading jet p_{T}, Jet40 && Jet60 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet60_and_jet80  = new TH1D("h_leadJetPt_jet60_and_jet80", "leading jet p_{T}, Jet60 && Jet80 fired", NPtBins,ptMin,ptMax);
    h_leadJetPt_jet80_and_jet100 = new TH1D("h_leadJetPt_jet80_and_jet100","leading jet p_{T}, Jet80 && Jet100 fired",NPtBins,ptMin,ptMax);
    h_leadJetPt_all             ->Sumw2();
    h_leadJetPt_jet15_and_jet30 ->Sumw2();
    h_leadJetPt_jet30_and_jet40 ->Sumw2();
    h_leadJetPt_jet40_and_jet60 ->Sumw2();
    h_leadJetPt_jet60_and_jet80 ->Sumw2();
    h_leadJetPt_jet80_and_jet100->Sumw2();

    h_leadRawJetPt_all   = new TH1D("h_leadRawJetPt_all",  "leading jet raw p_{T}, no trigger requirement",NPtBins,ptMin,ptMax);
    h_leadRawJetPt_jet15 = new TH1D("h_leadRawJetPt_jet15","leading jet raw p_{T}, Jet15 fired", NPtBins,ptMin,ptMax);
    h_leadRawJetPt_jet30 = new TH1D("h_leadRawJetPt_jet30","leading jet raw p_{T}, Jet30 fired", NPtBins,ptMin,ptMax);
    h_leadRawJetPt_jet40 = new TH1D("h_leadRawJetPt_jet40","leading jet raw p_{T}, Jet40 fired", NPtBins,ptMin,ptMax);
    h_leadRawJetPt_jet60 = new TH1D("h_leadRawJetPt_jet60","leading jet raw p_{T}, Jet60 fired", NPtBins,ptMin,ptMax);
    h_leadRawJetPt_jet80 = new TH1D("h_leadRawJetPt_jet80","leading jet raw p_{T}, Jet80 fired", NPtBins,ptMin,ptMax);
    h_leadRawJetPt_jet100= new TH1D("h_leadRawJetPt_jet100","leading jet raw p_{T}, Jet100 fired",NPtBins,ptMin,ptMax);
    h_leadRawJetPt_all  ->Sumw2();
    h_leadRawJetPt_jet15->Sumw2();
    h_leadRawJetPt_jet30->Sumw2();
    h_leadRawJetPt_jet40->Sumw2();
    h_leadRawJetPt_jet60->Sumw2();
    h_leadRawJetPt_jet80->Sumw2();
    h_leadRawJetPt_jet100->Sumw2();

    h_prescale_jet15 = new TH1D("h_prescale_jet15","Jet15 prescale when fired", 2000,0,2000);
    h_prescale_jet30 = new TH1D("h_prescale_jet30","Jet30 prescale when fired", 2000,0,2000);
    h_prescale_jet40 = new TH1D("h_prescale_jet40","Jet40 prescale when fired", 2000,0,2000);
    h_prescale_jet60 = new TH1D("h_prescale_jet60","Jet60 prescale when fired", 2000,0,2000);
    h_prescale_jet80 = new TH1D("h_prescale_jet80","Jet80 prescale when fired", 2000,0,2000);
    h_prescale_jet100= new TH1D("h_prescale_jet100","Jet100 prescale when fired",2000,0,2000);

    h_nEventsNoJetTrigSel = new TH1D("h_nEventsNoJetTrigSel","0 = no jet-trigger selection applied, 1 = biased",2,0,2);
    // ----------------------------------------- incl. reco jets --------------
    h_inclRecoJetPt = new TH1D("h_inclRecoJetPt","incl. reco p_{T}^{jet}",NPtBins,ptMin,ptMax);
    h_inclRawJetPt = new TH1D("h_inclRawJetPt","incl. raw p_{T}^{jet}",NPtBins,ptMin,ptMax);
    h_caloJetDr_inclRecoJetPt = new TH2D("h_caloJetDr_inclRecoJetPt","#DeltaR(PF jet, closest calo jet) vs p_{T}^{jet}; p_{T}^{jet} [GeV]; #DeltaR",NPtBins,ptMin,ptMax,100,0.0,1.0);
    h_caloJetDr_inclRecoJetPt_inclRecoMuonTag_triggerOn = new TH2D("h_caloJetDr_inclRecoJetPt_inclRecoMuonTag_triggerOn","#DeltaR(PF jet, closest calo jet) vs p_{T}^{jet}, #mu-tagged, trigger ON; p_{T}^{jet} [GeV]; #DeltaR",NPtBins,ptMin,ptMax,100,0.0,1.0);
    h_caloJetRawPt_inclRecoJetPt = new TH2D("h_caloJetRawPt_inclRecoJetPt",Form("closest calo raw p_{T} vs PF p_{T}^{jet}, #DeltaR < %.2f; p_{T}^{jet} [GeV]; calo raw p_{T} [GeV]",caloMatchDr),NPtBins,ptMin,ptMax,NPtBins,ptMin,ptMax);
    h_inclRecoJetPt_preTrkMaxFilter = new TH1D("h_inclRecoJetPt_preTrkMaxFilter","incl. reco p_{T}^{jet}, before trkMax filter",NPtBins,ptMin,ptMax);
    h_inclRecoJetPt_postTrkMaxFilter = new TH1D("h_inclRecoJetPt_postTrkMaxFilter","incl. reco p_{T}^{jet}, after trkMax filter",NPtBins,ptMin,ptMax);
    h_jetTrkMaxFraction_jetPt = new TH2D("h_jetTrkMaxFraction_jetPt","jetTrkMax/p_{T}^{jet} vs p_{T}^{jet}, before trkMax filter",NPtBins,ptMin,ptMax,110,0.0,1.1);
    h_jetTrkMaxFractionRaw_rawJetPt = new TH2D("h_jetTrkMaxFractionRaw_rawJetPt","jetTrkMax/raw p_{T}^{jet} vs raw p_{T}^{jet}, before trkMax filter",NPtBins,ptMin,ptMax,110,0.0,1.1);
    h_muTaggedRecoJetPt = new TH1D("h_muTaggedRecoJetPt","#mu-tagged reco p_{T}^{jet}",NPtBins,ptMin,ptMax);
    h_muTaggedRecoJetPt_triggerOn = new TH1D("h_muTaggedRecoJetPt_triggerOn","#mu-tagged reco p_{T}^{jet}, trigger ON",NPtBins,ptMin,ptMax);
    // eta axes follow the jet acceptance (config_pp.h jetEtaMaxOverride), same 0.02 bin width as NEtaBins over etaMin-etaMax
    const int nEtaBinsJet = TMath::Nint(NEtaBins * 2. * jetEtaMaxUsed() / (etaMax - etaMin));
    h_inclRecoJetEta = new TH1D("h_inclRecoJetEta","incl. reco #eta^{jet}",nEtaBinsJet,-jetEtaMaxUsed(),jetEtaMaxUsed());
    h_inclRecoJetPhi = new TH1D("h_inclRecoJetPhi","incl. reco #phi^{jet}",NPhiBins,phiMin,phiMax);
    h_inclRecoJetPt_inclRecoJetEta = new TH2D("h_inclRecoJetPt_inclRecoJetEta","incl. reco #eta^{jet} vs. incl. reco p_{T}^{jet}",NPtBins,ptMin,ptMax,nEtaBinsJet,-jetEtaMaxUsed(),jetEtaMaxUsed());
    h_inclRecoJetPt_inclRecoJetPhi = new TH2D("h_inclRecoJetPt_inclRecoJetPhi","incl. reco #phi^{jet} vs. incl. reco p_{T}^{jet}",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);
    // ------------------------------ incl. reco jets + incl. reco muon tag ----
    h_inclRecoJetPt_inclRecoMuonTag = new TH1D("h_inclRecoJetPt_inclRecoMuonTag","incl. reco p_{T}^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax);
    h_inclRecoJetEta_inclRecoMuonTag = new TH1D("h_inclRecoJetEta_inclRecoMuonTag","incl. reco #eta^{jet}, tagged with incl. reco muon",nEtaBinsJet,-jetEtaMaxUsed(),jetEtaMaxUsed());
    h_inclRecoJetPhi_inclRecoMuonTag = new TH1D("h_inclRecoJetPhi_inclRecoMuonTag","incl. reco #phi^{jet}, tagged with incl. reco muon",NPhiBins,phiMin,phiMax);
    h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag = new TH2D("h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag","incl. reco #eta^{jet} vs. incl. reco p_{T}^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax,nEtaBinsJet,-jetEtaMaxUsed(),jetEtaMaxUsed());
    h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag = new TH2D("h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag","incl. reco #phi^{jet} vs. incl. reco p_{T}^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);
    // ---------- events w/ incl. reco jet + incl. reco muon tag + trigger on --
    h_inclRecoJetPt_inclRecoMuonTag_triggerOn = new TH1D("h_inclRecoJetPt_inclRecoMuonTag_triggerOn","incl. reco p_{T}^{jet}, tagged with incl. reco muon, trigger ON",NPtBins,ptMin,ptMax);
    h_inclRecoJetEta_inclRecoMuonTag_triggerOn = new TH1D("h_inclRecoJetEta_inclRecoMuonTag_triggerOn","incl. reco #eta^{jet}, tagged with incl. reco muon, trigger ON",nEtaBinsJet,-jetEtaMaxUsed(),jetEtaMaxUsed());
    h_inclRecoJetPhi_inclRecoMuonTag_triggerOn = new TH1D("h_inclRecoJetPhi_inclRecoMuonTag_triggerOn","incl. reco #phi^{jet}, tagged with incl. reco muon, trigger ON",NPhiBins,phiMin,phiMax);
    h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn = new TH2D("h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn","incl. reco #eta^{jet} vs. incl. reco p_{T}^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax,nEtaBinsJet,-jetEtaMaxUsed(),jetEtaMaxUsed());
    h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn = new TH2D("h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn","incl. reco #phi^{jet} vs. incl. reco p_{T}^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);
    h_dimuonMass = new TH1D("h_dimuonMass","dimuon mass (opposite sign); m_{#mu#mu} [GeV]; Entries",NDimuonMassBins,dimuonMassMin,dimuonMassMax);
    h_dimuonMass_sameSign = new TH1D("h_dimuonMass_sameSign","dimuon mass (same sign); m_{#mu#mu} [GeV]; Entries",NDimuonMassBins,dimuonMassMin,dimuonMassMax);
    h_inclMuPt = new TH1D("h_inclMuPt","incl. muon p_{T}; muon p_{T}; Entries",NMuPtBins,muPtMin,muPtMax);



    // muon-based 2d histograms
    h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn = new TH2D("h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn","muon #it{p}_{T}^{rel} vs jet #it{p}_{T}",NMuRelPtBins,muRelPtMin,muRelPtMax,NPtBins,ptMin,ptMax);
    h_mupt_recoJetPt_inclRecoMuonTag_triggerOn = new TH2D("h_mupt_recoJetPt_inclRecoMuonTag_triggerOn","muon #it{p}_{T} vs jet #it{p}_{T}",NMuPtBins,muPtMin,muPtMax,NPtBins,ptMin,ptMax);
    h_mueta_recoJetPt_inclRecoMuonTag_triggerOn = new TH2D("h_mueta_recoJetPt_inclRecoMuonTag_triggerOn","muon #it{#eta} vs jet #it{p}_{T}",NTrkEtaBins,trkEtaMin,trkEtaMax,NPtBins,ptMin,ptMax);
    h_muphi_recoJetPt_inclRecoMuonTag_triggerOn = new TH2D("h_muphi_recoJetPt_inclRecoMuonTag_triggerOn","muon #it{#phi} vs jet #it{p}_{T}",NPhiBins,phiMin,phiMax,NPtBins,ptMin,ptMax);
    h_muJetDr_recoJetPt = new TH2D("h_muJetDr_recoJetPt","#it{#Delta r}(muon,jet) vs jet #it{p}_{T}",NdRBins,dRBinMin,dRBinMax,NPtBins,ptMin,ptMax);
    h_muTrigEff_all = new TH2D("h_muTrigEff_all","tight probe muons, mu12 prescale 1, no other #mu above 10 GeV; muon p_{T} [GeV]; muon #eta",200,0,200,48,-2.4,2.4);
    h_muTrigEff_pass = new TH2D("h_muTrigEff_pass","tight probe muons, mu12 prescale 1, no other #mu above 10 GeV, mu12 fired; muon p_{T} [GeV]; muon #eta",200,0,200,48,-2.4,2.4);
    h_muTrigEff_all_noVeto = new TH2D("h_muTrigEff_all_noVeto","tight probe muons, mu12 prescale 1; muon p_{T} [GeV]; muon #eta",200,0,200,48,-2.4,2.4);
    h_muTrigEff_pass_noVeto = new TH2D("h_muTrigEff_pass_noVeto","tight probe muons, mu12 prescale 1, mu12 fired; muon p_{T} [GeV]; muon #eta",200,0,200,48,-2.4,2.4);
    h_muTrigEff_mu12Prescale = new TH1D("h_muTrigEff_mu12Prescale","HLT_HIL3Mu12 prescale",20,0,20);
  

    // Sumw2 commands
    h_eventsBeforeSelection->Sumw2();
    h_eventsAfterSelection->Sumw2();
    h_hiBin->Sumw2();
    h_hiBin_triggerOn->Sumw2();
    h_hiBin_jet15->Sumw2();
    h_hiBin_jet30->Sumw2();
    h_hiBin_jet40->Sumw2();
    h_hiBin_jet60->Sumw2();
    h_hiBin_jet80->Sumw2();
    h_hiBin_jet100->Sumw2();
    h_hiBin_jet->Sumw2();
    h_hiBin_inclRecoMuonTag->Sumw2();
    h_hiBin_inclRecoMuonTag_triggerOn->Sumw2();
    h_vz->Sumw2();
    h_vz_triggerOn->Sumw2();
    h_vz_jet15->Sumw2();
    h_vz_jet30->Sumw2();
    h_vz_jet40->Sumw2();
    h_vz_jet60->Sumw2();
    h_vz_jet80->Sumw2();
    h_vz_jet100->Sumw2();
    h_vz_jet100_mu12->Sumw2();
    h_vz_jet->Sumw2();
    h_vz_inclRecoMuonTag->Sumw2();
    h_vz_inclRecoMuonTag_triggerOn->Sumw2();

    h_inclRecoJetPt->Sumw2();
    h_inclRawJetPt->Sumw2();
    h_caloJetDr_inclRecoJetPt->Sumw2();
    h_caloJetDr_inclRecoJetPt_inclRecoMuonTag_triggerOn->Sumw2();
    h_caloJetRawPt_inclRecoJetPt->Sumw2();
    h_inclRecoJetPt_preTrkMaxFilter->Sumw2();
    h_inclRecoJetPt_postTrkMaxFilter->Sumw2();
    h_jetTrkMaxFraction_jetPt->Sumw2();
    h_jetTrkMaxFractionRaw_rawJetPt->Sumw2();
    h_muTaggedRecoJetPt->Sumw2();
    h_muTaggedRecoJetPt_triggerOn->Sumw2();
    h_inclRecoJetEta->Sumw2();
    h_inclRecoJetPhi->Sumw2();
    h_inclRecoJetPt_inclRecoJetEta->Sumw2();
    h_inclRecoJetPt_inclRecoJetPhi->Sumw2();
  
    h_inclRecoJetPt_inclRecoMuonTag->Sumw2();
    h_inclRecoJetEta_inclRecoMuonTag->Sumw2();
    h_inclRecoJetPhi_inclRecoMuonTag->Sumw2();
    h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag->Sumw2();
    h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag->Sumw2();

    h_inclRecoJetPt_inclRecoMuonTag_triggerOn->Sumw2();
    h_inclRecoJetEta_inclRecoMuonTag_triggerOn->Sumw2();
    h_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Sumw2();
    h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn->Sumw2();
    h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Sumw2();
    h_inclMuPt->Sumw2();

    h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn->Sumw2();
    h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn = bookPtRelMuPt3D("h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn", "muon p_{T}^{rel} x muon p_{T} x jet p_{T}", muPtCut);
    if(doCSVv2Map) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn = bookPtRelJetPtCSVv2_3D("h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn", "muon p_{T}^{rel} x jet p_{T} x CSVv2");
    if(doZJetBalance){ h_zJetXjz_zPt = zjb::bookXjz("h_zJetXjz_zPt", "Z+jet balance"); h_zPt_zJet = zjb::bookZPt("h_zPt_zJet", "Z candidates"); }
    if(doDeepCSVMap) h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn = bookPtRelJetPtDeepCSV3D("h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn", "muon p_{T}^{rel} x jet p_{T} x DeepCSV");
    if(doMuonIP3DMaps){ h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn = bookMuIP3DMap("h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn", "muon IP3D, muon-tagged jets"); h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn = bookMuPtRelIP3DMap("h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn", "muon ptRel x IP3D, muon-tagged jets"); }
    if(doSystem8Maps){ h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn = bookS8Map("h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn", "System8 n: muon jets with an away jet", "CSVv2"); h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn = bookS8Map("h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn", "System8 p: away jet b-tagged", "CSVv2"); }
    h_mupt_recoJetPt_inclRecoMuonTag_triggerOn->Sumw2();
    h_mueta_recoJetPt_inclRecoMuonTag_triggerOn->Sumw2();
    h_muphi_recoJetPt_inclRecoMuonTag_triggerOn->Sumw2();
    h_muJetDr_recoJetPt->Sumw2();
    h_muTrigEff_all->Sumw2();
    h_muTrigEff_pass->Sumw2();
    h_muTrigEff_all_noVeto->Sumw2();
    h_muTrigEff_pass_noVeto->Sumw2();
    h_muTrigEff_mu12Prescale->Sumw2();
				 
				 





    TFile *f = TFile::Open(input.c_str());
    cout << "	File opened!" << endl;
    auto em = new eventMap(f);
    em->isMC = isMC_status;
    em->AASetup = AASetup_status;
    cout << "	Initializing variables ... " << endl;
    em->init();
    cout << "	Loading jet..." << endl;
    if(useCaloJetsOverride) em->loadJet("ak4CaloJetAnalyzer/t");
    else em->loadJet("ak4PFJetAnalyzer/t");
    if(doCSVv2Map) em->loadCSVv2();   // discr_csvV2 of the same jet collection (-99 if the tree has none)
    if(doDeepCSVMap) em->loadDeepCSV();   // discr_deepCSV of the same jet collection (-1 = not evaluated, -99 if the tree has none)
    if((doSystem8Maps || doMuonIP3DMaps) && !doCSVv2Map) em->loadCSVv2();   // system8.h, muonIP3D.h need discr_csvV2
    // calo jets for the PF-jet calo-match ID (scan_calo_jet_match.h)
    g_caloTree = nullptr;
    if(!useCaloJetsOverride){
      if(!attachCaloJetMatchTree(f, em->evtTree->GetEntries(), caloJetTreeNamePP) && requireCaloJetMatch){
        std::cout << "\033[1;31m requireCaloJetMatch is set but the calo jets cannot be read; aborting \033[0m" << std::endl;
        return;
      }
    }
    cout << "	Loading muon..." << endl;
    if(!doMinBiasSample) em->loadMuon("ggHiNtuplizerGED/EventTree");
    else em->loadMuon("ggHiNtuplizer/EventTree");
    if(doMuonIP3DMaps && !em->loadMuonIP3D()){ std::cout << "\033[1;31m doMuonIP3DMaps is set but the muon tree has no muIP3D; aborting \033[0m" << std::endl; return; }
    cout << "	Loading muon triggers..." << endl;
    em->loadHLT("hltanalysis/HltTree");
    //cout << "	Loading tracks..." << endl;
    //em->loadTrack();
    // cout << "	Loading gen particles..." << endl;
    // em->loadGenParticle();
    cout << "	Variables initilized!" << endl << endl ;
    int NEvents = em->evtTree->GetEntries();
    cout << "	Number of events = " << NEvents << endl;


    // define event filters
    if(doSingleMuonSample || doHighEGJetSample){
      em->regEventFilter(NeventFilters_SingleMuon, eventFilters_SingleMuon);
    }

    else if(doMinBiasSample){
      em->regEventFilter(NeventFilters_MinBias, eventFilters_MinBias);
      //em->regEventFilter(NeventFilters_SingleMuon, eventFilters_SingleMuon);
    }

    loadFitFxn_PYTHIA_JERCorrection();
    loadFitFxn_pp_HLT();
  
    TRandom *randomGenerator = new TRandom2();

    TF1 *JER_fxn = new TF1("JER_fxn","sqrt([0]*[0] + [1]*[1]/x + [2]*[2]/(x*x))",50,300);
    JER_fxn->SetParameter(0,1.26585e-01);
    JER_fxn->SetParameter(1,-9.72986e-01);
    JER_fxn->SetParameter(2,3.67352e-04);
  
  
    TFile *f_neutrino_energy_fraction_map = TFile::Open("/eos/cms/store/group/phys_heavyions/cbennett/maps/neutrino_energy_fraction_map.root");
    TH2D *neutrino_energy_fraction_map;
    TH1D *neutrino_energy_fraction_map_proj;
    f_neutrino_energy_fraction_map->GetObject("neutrino_energy_fraction_map",neutrino_energy_fraction_map);

    TFile *f_neutrino_energy_map = TFile::Open("/eos/cms/store/group/phys_heavyions/cbennett/maps/neutrino_energy_map.root");
    TH2D *neutrino_energy_map;
    f_neutrino_energy_map->GetObject("neutrino_energy_map",neutrino_energy_map);

    TFile *f_neutrino_tag_fraction = TFile::Open("/eos/cms/store/group/phys_heavyions/cbennett/maps/neutrino_tag_fraction.root");
    TH1D *neutrino_tag_fraction;
    f_neutrino_tag_fraction->GetObject("neutrino_tag_fraction",neutrino_tag_fraction);

    // define JES correction function
    TF1 *fxn_JES_Corr = new TF1("fxn_JES_Corr","[0] + [1]*x",80,500);
    fxn_JES_Corr->SetParameter(0,0.907383);
    fxn_JES_Corr->SetParameter(1,0.000114088);
  
  
    // event loop
    int evi_frac = 0;
    for(int evi = 0; evi < NEvents; evi++){

      if(evi == 0) cout << "Processing events..." << endl;

      em->getEvent(evi); // load event info from eventMap
      loadCaloJetMatchEntry(evi);
      // em->muonTriggerTree->GetEntry(evi);
      // em->jetEvtTree->GetEntry(evi);
      // if(em->njet > 0){
      //   em->recoJetTree->GetEntry(evi);
      // }
      // em->muonEvtTree->GetEntry(evi);
      // if(em->nMu > 0){
      //   em->muonTree->GetEntry(evi);
      // }

      if((100*evi / NEvents) % 5 == 0 && (100*evi / NEvents) > evi_frac){

	cout << "evt frac: " << evi_frac << "%" << endl;

      }

      evi_frac = 100*evi / NEvents;

      h_eventsBeforeSelection->Fill(1);

      // global event cuts
      if(fabs(em->vz) > 15.0) continue;

      // event filters
      if(em->checkEventFilter()) continue; // comment out for local skims (already applied)

      h_eventsAfterSelection->Fill(1);
       
      // In data, event weight = 1
      double w = 1.0;

      h_vz->Fill(em->vz,w);
      h_hiBin->Fill(em->hiBin,w);
    
      if(em->HLT_HIAK4PFJet60_v1 == 1){
	h_vz_jet60->Fill(em->vz,w);
	h_hiBin_jet60->Fill(em->hiBin,w);
      }

      if(em->HLT_HIAK4PFJet80_v1 == 1){
	h_vz_jet80->Fill(em->vz,w);
	h_hiBin_jet80->Fill(em->hiBin,w);
      }

      if(em->HLT_HIAK4PFJet100_v1 == 1){
	h_vz_jet100->Fill(em->vz,w);
	h_hiBin_jet100->Fill(em->hiBin,w);
      }

      // in both HighEGJet and SingleMuon; see the declaration
      if(em->HLT_HIAK4PFJet100_v1 == 1 && em->HLT_HIL3Mu12_v1 == 1){
	h_vz_jet100_mu12->Fill(em->vz,w);
	h_run_jet100_mu12->Fill(em->runNumber);
      }

    
   
      int matchFlag[10] = {0,0,0,0,0,0,0,0,0,0};
      int matchFlagR[10] = {0,0,0,0,0,0,0,0,0,0};
      bool evtTriggerDecision = false;
      int triggerDecision_mu5 = em->HLT_HIL3Mu5_NHitQ10_v1;
      int triggerDecision_mu5_Prescl = em->HLT_HIL3Mu5_NHitQ10_v1_Prescl;
      int triggerDecision_mu7 = em->HLT_HIL3Mu7_v1;
      int triggerDecision_mu7_Prescl = em->HLT_HIL3Mu7_v1_Prescl;
      int triggerDecision_mu12 = em->HLT_HIL3Mu12_v1;
      int triggerDecision_mu12_Prescl = em->HLT_HIL3Mu12_v1_Prescl;

      // Mu5 prescale weight (config_pp.h: weightMu5Prescale): every trigger-gated fill, h_vz_triggerOn
      // included, counts a fired event as its HLT prescale (3 or 5), so the triggered sample stands
      // for the full luminosity. Untriggered histograms (h_vz, inclusive jets) are not weighted.
      const double w_prescale = (fillMu5 && weightMu5Prescale && triggerDecision_mu5_Prescl > 0) ? (double) triggerDecision_mu5_Prescl : 1.;

      if(fillMu5){
	if(triggerIsOn(triggerDecision_mu5,triggerDecision_mu5_Prescl)){
	  evtTriggerDecision = true;
	  h_vz_triggerOn->Fill(em->vz,w*w_prescale);
	  h_hiBin_triggerOn->Fill(em->hiBin,w*w_prescale);
	}
      }
      else if(fillMu7){
	if(triggerIsOn(triggerDecision_mu7,triggerDecision_mu7_Prescl)){
	  evtTriggerDecision = true;
	  h_vz_triggerOn->Fill(em->vz,w);
	  h_hiBin_triggerOn->Fill(em->hiBin,w);
	}
      }
      else if(fillMu12){
	if(triggerIsOn(triggerDecision_mu12,triggerDecision_mu12_Prescl)){
	  evtTriggerDecision = true;
	  h_vz_triggerOn->Fill(em->vz,w);
	  h_hiBin_triggerOn->Fill(em->hiBin,w);
	}
      }
      else{};

      // apply trigger if activated in config
      if(applyJet15Trigger){
	if(useCaloJetsOverride){
	  if(em->HLT_HIAK4CaloJet15_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
	else{
	  if(em->HLT_HIAK4PFJet15_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
      }
      if(applyJet30Trigger){
	if(useCaloJetsOverride){
	  if(em->HLT_HIAK4CaloJet30_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
	else{
	  if(em->HLT_HIAK4PFJet30_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
      }
      if(applyJet40Trigger){
	if(useCaloJetsOverride){
	  if(em->HLT_HIAK4CaloJet40_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
	else{
	  if(em->HLT_HIAK4PFJet40_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
      }
      if(applyJet60Trigger){
	if(useCaloJetsOverride){
	  if(em->HLT_HIAK4CaloJet60_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
	else{
	  if(em->HLT_HIAK4PFJet60_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
      }
      if(applyJet80Trigger){
	if(useCaloJetsOverride){
	  if(em->HLT_HIAK4CaloJet80_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
	else{
	  if(em->HLT_HIAK4PFJet80_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
      }
      if(applyJet100Trigger){
	if(useCaloJetsOverride){
	  if(em->HLT_HIAK4CaloJet100_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
	else{
	  if(em->HLT_HIAK4PFJet100_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
	}
      }
      if(applyAntiMu5Jet30Trigger){
	if(em->HLT_HIL3Mu5_AK4PFJet30_v1 == 1) continue; // 1 because its an anti-trigger
      }
      if(applyAntiMu5Jet40Trigger){
	if(em->HLT_HIL3Mu5_AK4PFJet40_v1 == 1) continue; // 1 because its an anti-trigger
      }
      if(applyAntiMu5Jet60Trigger){
	if(em->HLT_HIL3Mu5_AK4PFJet60_v1 == 1) continue; // 1 because its an anti-trigger
      }

      // MUON TRIGGER EFFICIENCY: after every event-level cut, before any jet
      // or muon-tag requirement (see declaration of h_muTrigEff_all)
      h_muTrigEff_mu12Prescale->Fill(em->HLT_HIL3Mu12_v1_Prescl,w);

      if(em->HLT_HIL3Mu12_v1_Prescl == 1){
	for(int m = 0; m < em->nMu; m++){

	  double muPt_m = em->muPt->at(m);
	  double muEta_m = em->muEta->at(m);

	  if(fabs(muEta_m) > 2.4) continue;
	  if(!isQualityMuon_tight(em->muChi2NDF->at(m),
				  em->muInnerD0->at(m),
				  em->muInnerDz->at(m),
				  em->muMuonHits->at(m),
				  em->muPixelHits->at(m),
				  em->muIsGlobal->at(m),
				  em->muIsPF->at(m),
				  em->muStations->at(m),
				  em->muTrkLayers->at(m))) continue;

	  // another muon that could have fired the trigger
	  bool hasOtherMuon = false;
	  for(int k = 0; k < em->nMu; k++){
	    if(k != m && em->muPt->at(k) > 10.0) hasOtherMuon = true;
	  }

	  h_muTrigEff_all_noVeto->Fill(muPt_m,muEta_m,w);
	  if(em->HLT_HIL3Mu12_v1 == 1) h_muTrigEff_pass_noVeto->Fill(muPt_m,muEta_m,w);

	  if(hasOtherMuon) continue;

	  h_muTrigEff_all->Fill(muPt_m,muEta_m,w);
	  if(em->HLT_HIL3Mu12_v1 == 1) h_muTrigEff_pass->Fill(muPt_m,muEta_m,w);
	}
      }
    


      // set the weight equal to the "gluing" parameter
   
      // if(triggerDecision_Prescl == 0){ continue;}
      // else if(triggerDecision_Prescl == 1){
      //   w = 1.0 ;
      // }
      // else if(triggerDecision_Prescl == 3){
      //   w = 1.0 / 6.04088 ;
      // }
      // else if(triggerDecision_Prescl == 5){
      //   w = 1.0 / 8.68813 ;
      // }
      // else{ continue ;}
 
      double w_trig = w*w_prescale;
   
      bool eventHasGoodJet = false;
      bool eventHasInclRecoMuonTag = false;
      bool eventHasInclRecoMuonTagPlusTrigger = false;
      bool eventHasMatchedRecoMuonTag = false;
      bool eventHasMatchedRecoMuonTagPlusTrigger = false;


    



      double leadingRecoJetPt = 0.0;
      // raw pT OF THE corrected-pT leading jet (not an independently-found
      // raw leader), so the two trigger-efficiency axes describe one jet.
      double leadingRawJetPtOfLeader = 0.0;
      //cout << "event " << evi << endl;
      // RECO JET LOOP
      for(int i = 0; i < em->njet ; i++){

	// JET VARIABLES
	
	JEC.SetJetPT(em->rawpt[i]);
	JEC.SetJetEta(em->jeteta[i]);
	JEC.SetJetPhi(em->jetphi[i]);

	//double x = em->rawpt[i];  // use manual JEC
	//double x = JEC.GetCorrectedPT();  // use manual JEC
	double rawJetPt_i = em->rawpt[i]; // uncorrected pT, for h_inclRawJetPt
	// manual JEC on rawpt, or the forest jtpt (config_pp.h: useManualJEC)
	double x = useManualJEC ? JEC.GetCorrectedPT() : em->jetpt[i];
	double y = em->jeteta[i]; // recoJetEta
	double z = em->jetphi[i]; // recoJetPhi

	// calo-match jet ID, ahead of every reco-jet histogram and the muon tag
	double caloRawPtMatched = -1.0;
	double caloDrMin = closestCaloJetDr(y, z, caloRawPtMatched);
	bool caloMatched = (caloDrMin < caloMatchDr);
	if(requireCaloJetMatch && !caloMatched) continue;

	double jetTrkMax_i = em->jetTrkMax[i];
	double inJetMuPt_i = em->mupt[i];
	double inJetMuEta_i = em->mueta[i];
	double inJetMuPhi_i = em->muphi[i];
	double inJetMuPtRel_i = em->muptrel[i];

	// trkMax filter diagnostics: pre/post pair with NOTHING between them
	// except the filter itself. See the declarations above.
	h_inclRecoJetPt_preTrkMaxFilter->Fill(x,w);
	if(x > 0.) h_jetTrkMaxFraction_jetPt->Fill(x, jetTrkMax_i/x, w);
	if(rawJetPt_i > 0.) h_jetTrkMaxFractionRaw_rawJetPt->Fill(rawJetPt_i, jetTrkMax_i/rawJetPt_i, w);

	if(doJetTrkMaxFilter){
	  if(!passesJetTrkMaxFilter(jetTrkMax_i,x)) continue;
	}

	h_inclRecoJetPt_postTrkMaxFilter->Fill(x,w);

	if(doEtaPhiMask){
	  if(etaPhiMask(y,z)) continue;
	}

	if(doJESCorrection){
	  x = x * fxn_JES_Corr->Eval(x);
	}


	x = applyJEU_JER(x, JEU, JER_fxn, randomGenerator,
	                 fitFxn_PYTHIA_JERCorrection,
	                 neutrino_tag_fraction, neutrino_energy_map);
	if(x < 0) continue;

	//cout << "x" << endl;
     
	double muPtRel = -1.0;
	double muPt = -1.0;
	double muEta = -99.0;
	double muPhi = -99.0;
	double muJetDr = -99.0;
	int muIdx = -1;   // index of the tagging muon (muonIP3D.h maps)

	// jet kinematic cuts
	if(TMath::Abs(y) > jetEtaMaxUsed() || x < jetPtCut) continue;

	eventHasGoodJet = true;
	if(x > leadingRecoJetPt){
	  leadingRecoJetPt = x;
	  leadingRawJetPtOfLeader = rawJetPt_i;
	}

	int jetPtIndex = getJetPtBin(x);

	// look for recoMuon match to recoJet
	bool hasInclRecoMuonTag = findRecoMuonTag(em, x, y, z, matchFlagR,
	                                          muPtRel, muPt, muEta, muPhi, muJetDr, &muIdx);
     
	if(applyMu12TriggerEfficiencyCorrection){
	  w_trig = w*w_prescale / fitFxn_pp_HLT->Eval(muPt);
	}

      
	// Fill the jet/event histograms
	h_inclRecoJetPt->Fill(x,w);
	h_inclRawJetPt->Fill(rawJetPt_i,w);

	// calo-match diagnostics
	if(g_caloTree){
	  h_caloJetDr_inclRecoJetPt->Fill(x,caloDrMin,w);
	  if(caloMatched) h_caloJetRawPt_inclRecoJetPt->Fill(x,caloRawPtMatched,w);
	}

	if(inJetMuPt_i > 14. && fabs(inJetMuEta_i) < 2.){
	  h_muTaggedRecoJetPt->Fill(x,w);
	  if(evtTriggerDecision) h_muTaggedRecoJetPt_triggerOn->Fill(x,w);	  
	}

      
	h_inclRecoJetEta->Fill(y,w);
	h_inclRecoJetPhi->Fill(z,w);
	h_inclRecoJetPt_inclRecoJetEta->Fill(x,y,w);
	h_inclRecoJetPt_inclRecoJetPhi->Fill(x,z,w);
     
	if(hasInclRecoMuonTag){

	  eventHasInclRecoMuonTag = true;

	  h_inclRecoJetPt_inclRecoMuonTag->Fill(x,w);
	  h_inclRecoJetEta_inclRecoMuonTag->Fill(y,w);
	  h_inclRecoJetPhi_inclRecoMuonTag->Fill(z,w);
	  h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag->Fill(x,y,w);
	  h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag->Fill(x,z,w);

       
	  if(evtTriggerDecision){
	 
	    eventHasInclRecoMuonTagPlusTrigger = true;

	    h_inclRecoJetPt_inclRecoMuonTag_triggerOn->Fill(x,w_trig);
	    if(g_caloTree) h_caloJetDr_inclRecoJetPt_inclRecoMuonTag_triggerOn->Fill(x,caloDrMin,w_trig);
	    h_inclRecoJetEta_inclRecoMuonTag_triggerOn->Fill(y,w_trig);
	    h_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Fill(z,w_trig);
	    h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn->Fill(x,y,w_trig);
	    h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Fill(x,z,w_trig);
	 
	    h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn->Fill(muPtRel,x,w_trig);
	    h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn->Fill(muPtRel,muPt,x,w_trig);
	    if(doCSVv2Map) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn->Fill(muPtRel,x,em->disc_csvV2[i],w_trig);
	    if(doDeepCSVMap) h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn->Fill(muPtRel,x,em->disc_deepCSV[i],w_trig);
	    if(doSystem8Maps){ const int s8 = s8AwayState(em, i); if(s8 > 0) h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn->Fill(muPtRel,x,em->disc_csvV2[i],w_trig); if(s8 > 1) h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn->Fill(muPtRel,x,em->disc_csvV2[i],w_trig); }
	    if(doMuonIP3DMaps){ const double lip = muLnIP3D(em, muIdx); h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn->Fill(lip,x,em->disc_csvV2[i],w_trig); h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn->Fill(muPtRel,lip,x,w_trig); }
	    h_mupt_recoJetPt_inclRecoMuonTag_triggerOn->Fill(muPt,x,w_trig);
	    h_mueta_recoJetPt_inclRecoMuonTag_triggerOn->Fill(muEta,x,w_trig);
	    h_muphi_recoJetPt_inclRecoMuonTag_triggerOn->Fill(muPhi,x,w_trig);
	    h_muJetDr_recoJetPt->Fill(muJetDr,x,w_trig);

	  
	  } 

	}

      }
      // END recoJet LOOP
    
      // fill leading jet pT once per event for each trigger bit that fired
      if(eventHasGoodJet){
	if(em->HLT_HIAK4PFJet15_v1  == 1) h_leadJetPt_jet15 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet30_v1  == 1) h_leadJetPt_jet30 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet40_v1  == 1) h_leadJetPt_jet40 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet60_v1  == 1) h_leadJetPt_jet60 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet80_v1  == 1) h_leadJetPt_jet80 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet100_v1 == 1) h_leadJetPt_jet100->Fill(leadingRecoJetPt,w);

	// ---- jet trigger efficiency ----
	// Unbiased denominator. Only meaningful if NO applyJetNNTrigger is set
	// -- those are hard `continue`s upstream, so with one enabled this
	// becomes the triggered sample and every efficiency comes out ~1.
	bool anyJetTrigSelApplied = (applyJet15Trigger || applyJet30Trigger ||
	                             applyJet40Trigger || applyJet60Trigger ||
	                             applyJet80Trigger || applyJet100Trigger);
	h_nEventsNoJetTrigSel->Fill(anyJetTrigSelApplied ? 1 : 0, w);

	h_leadJetPt_all   ->Fill(leadingRecoJetPt,w);
	h_leadRawJetPt_all->Fill(leadingRawJetPtOfLeader,w);

	if(em->HLT_HIAK4PFJet15_v1  == 1) h_leadRawJetPt_jet15 ->Fill(leadingRawJetPtOfLeader,w);
	if(em->HLT_HIAK4PFJet30_v1  == 1) h_leadRawJetPt_jet30 ->Fill(leadingRawJetPtOfLeader,w);
	if(em->HLT_HIAK4PFJet40_v1  == 1) h_leadRawJetPt_jet40 ->Fill(leadingRawJetPtOfLeader,w);
	if(em->HLT_HIAK4PFJet60_v1  == 1) h_leadRawJetPt_jet60 ->Fill(leadingRawJetPtOfLeader,w);
	if(em->HLT_HIAK4PFJet80_v1  == 1) h_leadRawJetPt_jet80 ->Fill(leadingRawJetPtOfLeader,w);
	if(em->HLT_HIAK4PFJet100_v1 == 1) h_leadRawJetPt_jet100->Fill(leadingRawJetPtOfLeader,w);

	// Bootstrap pairs: numerator for eff(JetB | JetA). Denominator is the
	// existing single-trigger h_leadJetPt_jetA.
	if(em->HLT_HIAK4PFJet15_v1 == 1 && em->HLT_HIAK4PFJet30_v1  == 1) h_leadJetPt_jet15_and_jet30 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet30_v1 == 1 && em->HLT_HIAK4PFJet40_v1  == 1) h_leadJetPt_jet30_and_jet40 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet40_v1 == 1 && em->HLT_HIAK4PFJet60_v1  == 1) h_leadJetPt_jet40_and_jet60 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet60_v1 == 1 && em->HLT_HIAK4PFJet80_v1  == 1) h_leadJetPt_jet60_and_jet80 ->Fill(leadingRecoJetPt,w);
	if(em->HLT_HIAK4PFJet80_v1 == 1 && em->HLT_HIAK4PFJet100_v1 == 1) h_leadJetPt_jet80_and_jet100->Fill(leadingRecoJetPt,w);

	// Prescale values actually seen, so the plateau normalization (which
	// sits at 1/prescale, not 1) can be checked rather than assumed.
	if(em->HLT_HIAK4PFJet15_v1  == 1) h_prescale_jet15 ->Fill(em->HLT_HIAK4PFJet15_v1_Prescl);
	if(em->HLT_HIAK4PFJet30_v1  == 1) h_prescale_jet30 ->Fill(em->HLT_HIAK4PFJet30_v1_Prescl);
	if(em->HLT_HIAK4PFJet40_v1  == 1) h_prescale_jet40 ->Fill(em->HLT_HIAK4PFJet40_v1_Prescl);
	if(em->HLT_HIAK4PFJet60_v1  == 1) h_prescale_jet60 ->Fill(em->HLT_HIAK4PFJet60_v1_Prescl);
	if(em->HLT_HIAK4PFJet80_v1  == 1) h_prescale_jet80 ->Fill(em->HLT_HIAK4PFJet80_v1_Prescl);
	if(em->HLT_HIAK4PFJet100_v1 == 1) h_prescale_jet100->Fill(em->HLT_HIAK4PFJet100_v1_Prescl);
      }

      if(eventHasGoodJet && leadingRecoJetPt > 80){

	h_vz_jet->Fill(em->vz,w);
	h_hiBin_jet->Fill(em->hiBin,w);
      
	if(eventHasInclRecoMuonTag){

	  h_vz_inclRecoMuonTag->Fill(em->vz,w);
	  h_hiBin_inclRecoMuonTag->Fill(em->hiBin,w);

	  if(eventHasInclRecoMuonTagPlusTrigger){

	    h_vz_inclRecoMuonTag_triggerOn->Fill(em->vz,w_trig);
	    h_hiBin_inclRecoMuonTag_triggerOn->Fill(em->hiBin,w_trig);
	 
	  }
       
	}

      }

    
      int loopMuonTrigger = 0;
      int loopJetTrigger = 0;
    
      double loopMuonPtCut = 0.0;
      double loopJetPtCut = 0.0;

      if(applyJet60Trigger){

	loopJetTrigger = em->HLT_HIAK4PFJet60_v1;
	loopJetPtCut = 100.0;

      }
      else if(applyJet80Trigger){

	loopJetTrigger = em->HLT_HIAK4PFJet80_v1;
	loopJetPtCut = 130.0;

      }
      else if(applyJet100Trigger){

	loopJetTrigger = em->HLT_HIAK4PFJet100_v1;
	loopJetPtCut = 150.0;

      }
      else{
	loopJetTrigger = 1;
	loopJetPtCut = 0.;
      }

      if(fillMu5) loopMuonTrigger = triggerDecision_mu5;
      else if(fillMu7) loopMuonTrigger = triggerDecision_mu7;
      else if(fillMu12) loopMuonTrigger = triggerDecision_mu12;
      else loopMuonTrigger = 1;
    
      // RECO MUON LOOP
      double leadingMuonPt = 0.0;
      double etaCut_Zloop = 2.4;
      zjb::ZCand zCand;   // Z+jet balance (zJetBalance.h): highest-pT OS pair in 70-110 GeV
      //if(triggerIsOn(loopTrigger,1) && eventHasGoodJet && leadingRecoJetPt > loopJetPtCut){
      if(triggerIsOn(loopMuonTrigger,1)){
	for(int m = 0; m < em->nMu; m++){

	  double muPt_m = em->muPt->at(m);
	  double muEta_m = em->muEta->at(m);
	  double muPhi_m = em->muPhi->at(m);

	  //cout << "(muPt, muEta, muPhi) = (" << muPt_m << ", " << muEta_m << ", " << muPhi_m << ")" << endl;

	  // skip if muon has already been matched to a jet in this event
	  // muon kinematic cuts
	  if(muPt_m < muPtCut || muPt_m > muPtMaxCut || fabs(muEta_m) > etaCut_Zloop) continue;
	  // muon quality cuts
	  if(fillMu12){
	    if(!isQualityMuon_tight(em->muChi2NDF->at(m),
				    em->muInnerD0->at(m),
				    em->muInnerDz->at(m),
				    em->muMuonHits->at(m),
				    em->muPixelHits->at(m),
				    em->muIsGlobal->at(m),
				    em->muIsPF->at(m),
				    em->muStations->at(m),
				    em->muTrkLayers->at(m))) continue; // skip if muon doesnt pass quality cuts
	  }

	  else if(fillMu5 || fillMu7){
	    if(!isQualityMuon_hybridSoft(em->muChi2NDF->at(m),
					 em->muInnerD0->at(m),
					 em->muInnerDz->at(m),
					 em->muPixelHits->at(m),
					 em->muIsTracker->at(m),
					 em->muIsGlobal->at(m),
					 em->muTrkLayers->at(m))) continue; // skip if muon doesnt pass quality cuts
	  }
	  else{};

	  if(muPt_m > leadingMuonPt) leadingMuonPt = muPt_m;

	  h_inclMuPt->Fill(muPt_m,w);

	  for(int k = m+1; k < em->nMu; k++){

	    double muPt_k = em->muPt->at(k);
	    double muEta_k = em->muEta->at(k);
	    double muPhi_k = em->muPhi->at(k);

	    if(muPt_k < muPtCut || muPt_k > muPtMaxCut || fabs(muEta_k) > 2.4) continue;

	    // muon quality cuts
	    if(fillMu12){
	      if(!isQualityMuon_tight(em->muChi2NDF->at(k),
				      em->muInnerD0->at(k),
				      em->muInnerDz->at(k),
				      em->muMuonHits->at(k),
				      em->muPixelHits->at(k),
				      em->muIsGlobal->at(k),
				      em->muIsPF->at(k),
				      em->muStations->at(k),
				      em->muTrkLayers->at(k))) continue; // skip if muon doesnt pass quality cuts
	    }

	    else if(fillMu5 || fillMu7){
	      if(!isQualityMuon_hybridSoft(em->muChi2NDF->at(k),
					   em->muInnerD0->at(k),
					   em->muInnerDz->at(k),
					   em->muPixelHits->at(k),
					   em->muIsTracker->at(k),
					   em->muIsGlobal->at(k),
					   em->muTrkLayers->at(k))) continue; // skip if muon doesnt pass quality cuts
	    }
	    else{};

	    double w_mk = w / (1. - (1. - fitFxn_pp_HLT->Eval(muPt_m))*(1. - fitFxn_pp_HLT->Eval(muPt_k)));
	    //double w_mk = w;
	  
	    if(em->muCharge->at(m)*em->muCharge->at(k) == -1){

	      h_dimuonMass->Fill(calculateDimuonMass(muPt_m,muEta_m,muPhi_m,muPt_k,muEta_k,muPhi_k),w_mk);
	      if(doZJetBalance) zjb::consider(zCand, muPt_m, muEta_m, muPhi_m, muPt_k, muEta_k, muPhi_k, w_mk);
	  
	    }

	    else if(em->muCharge->at(m)*em->muCharge->at(k) == 1){

	      h_dimuonMass_sameSign->Fill(calculateDimuonMass(muPt_m,muEta_m,muPhi_m,muPt_k,muEta_k,muPhi_k),w_mk);
	  
	    }
	
	  }

	}

	// Z+jet balance: leading back-to-back jet of the reco-jet loop's own selection
	if(doZJetBalance && zCand.ok){
	  h_zPt_zJet->Fill(zCand.pt, zCand.w);
	  double zjLead = -1.0;
	  for(int i = 0; i < em->njet; i++){
	    JEC.SetJetPT(em->rawpt[i]);
	    JEC.SetJetEta(em->jeteta[i]);
	    JEC.SetJetPhi(em->jetphi[i]);
	    double xz = useManualJEC ? JEC.GetCorrectedPT() : em->jetpt[i];
	    double yz = em->jeteta[i], phz = em->jetphi[i];
	    double cRaw = -1.0;
	    if(requireCaloJetMatch && !(closestCaloJetDr(yz, phz, cRaw) < caloMatchDr)) continue;
	    if(doJetTrkMaxFilter && !passesJetTrkMaxFilter(em->jetTrkMax[i], xz)) continue;
	    if(doEtaPhiMask && etaPhiMask(yz, phz)) continue;
	    if(doJESCorrection) xz = xz * fxn_JES_Corr->Eval(xz);
	    xz = applyJEU_JER(xz, JEU, JER_fxn, randomGenerator, fitFxn_PYTHIA_JERCorrection, neutrino_tag_fraction, neutrino_energy_map);
	    if(xz < 0 || TMath::Abs(yz) > jetEtaMaxUsed() || xz < jetPtCut) continue;
	    if(zjb::nearZMuon(zCand, yz, phz) || !zjb::backToBack(zCand, phz)) continue;
	    if(xz > zjLead) zjLead = xz;
	  }
	  if(zjLead > 0) h_zJetXjz_zPt->Fill(zjLead/zCand.pt, zCand.pt, zCand.w);
	}
      }


    


   

    } // end event loop


 
    delete f;
    // WRITE
    auto wf = TFile::Open(output,"recreate");

    h_eventsBeforeSelection->Write();
    h_eventsAfterSelection->Write();
    h_hiBin->Write();
    h_hiBin_triggerOn->Write();
    h_hiBin_jet15->Write();
    h_hiBin_jet30->Write();
    h_hiBin_jet40->Write();
    h_hiBin_jet60->Write();
    h_hiBin_jet80->Write();
    h_hiBin_jet100->Write();
    h_hiBin_jet->Write();
    h_hiBin_inclRecoMuonTag->Write();
    h_hiBin_inclRecoMuonTag_triggerOn->Write();

    h_vz->Write();
    h_vz_triggerOn->Write();
    h_vz_jet15->Write();
    h_vz_jet30->Write();
    h_vz_jet40->Write();
    h_vz_jet60->Write();
    h_vz_jet80->Write();
    h_vz_jet100->Write();
    h_vz_jet100_mu12->Write();
    h_run_jet100_mu12->Write();
    h_vz_jet->Write();
    h_vz_inclRecoMuonTag->Write();
    h_vz_inclRecoMuonTag_triggerOn->Write();
   
    h_inclRecoJetPt->Write();
    h_inclRawJetPt->Write();
    h_caloJetDr_inclRecoJetPt->Write();
    h_caloJetRawPt_inclRecoJetPt->Write();
    h_caloJetDr_inclRecoJetPt_inclRecoMuonTag_triggerOn->Write();
    h_inclRecoJetPt_preTrkMaxFilter->Write();
    h_inclRecoJetPt_postTrkMaxFilter->Write();
    h_jetTrkMaxFraction_jetPt->Write();
    h_jetTrkMaxFractionRaw_rawJetPt->Write();
    h_muTaggedRecoJetPt->Write();
    h_muTaggedRecoJetPt_triggerOn->Write();
    h_inclRecoJetEta->Write();
    h_inclRecoJetPhi->Write();
    h_inclRecoJetPt_inclRecoJetEta->Write();
    h_inclRecoJetPt_inclRecoJetPhi->Write();
   
    h_inclRecoJetPt_inclRecoMuonTag->Write();
    h_inclRecoJetEta_inclRecoMuonTag->Write();
    h_inclRecoJetPhi_inclRecoMuonTag->Write();
    h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag->Write();
    h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag->Write();
   
    h_inclRecoJetPt_inclRecoMuonTag_triggerOn->Write();
    h_inclRecoJetEta_inclRecoMuonTag_triggerOn->Write();
    h_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Write();
    h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn->Write();
    h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Write();

    h_dimuonMass->Write();
    h_dimuonMass_sameSign->Write();
    h_inclMuPt->Write();
  

    h_leadJetPt_jet15 ->Write();
    h_leadJetPt_jet30 ->Write();
    h_leadJetPt_jet40 ->Write();
    h_leadJetPt_jet60 ->Write();
    h_leadJetPt_jet80 ->Write();
    h_leadJetPt_jet100->Write();

    h_leadJetPt_all             ->Write();
    h_leadJetPt_jet15_and_jet30 ->Write();
    h_leadJetPt_jet30_and_jet40 ->Write();
    h_leadJetPt_jet40_and_jet60 ->Write();
    h_leadJetPt_jet60_and_jet80 ->Write();
    h_leadJetPt_jet80_and_jet100->Write();

    h_leadRawJetPt_all  ->Write();
    h_leadRawJetPt_jet15->Write();
    h_leadRawJetPt_jet30->Write();
    h_leadRawJetPt_jet40->Write();
    h_leadRawJetPt_jet60->Write();
    h_leadRawJetPt_jet80->Write();
    h_leadRawJetPt_jet100->Write();

    h_prescale_jet15->Write();
    h_prescale_jet30->Write();
    h_prescale_jet40->Write();
    h_prescale_jet60->Write();
    h_prescale_jet80->Write();
    h_prescale_jet100->Write();

    h_nEventsNoJetTrigSel->Write();

    h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn->Write();
    h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn->Write();
    if(doCSVv2Map) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn->Write();
    if(doDeepCSVMap) h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn->Write();
    if(doZJetBalance){ h_zJetXjz_zPt->Write(); h_zPt_zJet->Write(); }
    if(doSystem8Maps){ h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn->Write(); h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn->Write(); }
    if(doMuonIP3DMaps){ h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn->Write(); h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn->Write(); }
    h_mupt_recoJetPt_inclRecoMuonTag_triggerOn->Write();
    h_mueta_recoJetPt_inclRecoMuonTag_triggerOn->Write();
    h_muphi_recoJetPt_inclRecoMuonTag_triggerOn->Write();
    h_muJetDr_recoJetPt->Write();
    h_muTrigEff_all->Write();
    h_muTrigEff_pass->Write();
    h_muTrigEff_all_noVeto->Write();
    h_muTrigEff_pass_noVeto->Write();
    h_muTrigEff_mu12Prescale->Write();

    wf->Close();
    return;
    // END WRITE

  }

}
