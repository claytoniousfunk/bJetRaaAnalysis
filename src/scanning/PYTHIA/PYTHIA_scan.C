// general ROOT/C includes
#include <iostream>
#include "TFile.h"
#include "TSystem.h"
#include "TRandom2.h"
#include "TRandom3.h"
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
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

// User includes

// event map
#include "../../../eventMap/eventMap.h"
#include "../../../headers/AnalysisSetup/ptRelMuPt3D.h"   // ptRel x muon pT x jet pT (2026-10-09)
#include "../../../headers/AnalysisSetup/ptRelDeepCSV3D.h" // ptRel x jet pT x CSVv2 (2026-10-22; DeepCSV until the same day)
#include "../../../headers/AnalysisSetup/system8.h"      // System8 away-jet and negative-tag maps (2026-10-26)
#include "../../../headers/AnalysisSetup/muonIP3D.h"     // muon ln|IP3D| maps for the IP3D template fit (2026-10-27)
// jet corrector
#include "../../../JetEnergyCorrections/JetCorrector.h"
// jet uncertainty
#include "../../../JetEnergyCorrections/JetUncertainty.h"
// general analysis variables
//#include "../../../headers/AnalysisSetupV2p2.h"
#include "../../../headers/AnalysisSetupV2p3.h"
// vz-fit parameters
//#include "../../../headers/fitParameters/vzFitParams_PYTHIA_mu5.h"
//#include "../../../headers/fitParameters/vzFitParams_PYTHIA_mu7.h"
//#include "../../../headers/fitParameters/vzFitParams_PYTHIA_mu12.h"
#include "../../../headers/fitParameters/vzFitParams_PYTHIA.h"
#include "../JetFlavorIdx.h"
// jetPt-fit parameters
//#include "../../../headers/fitParameters/jetPtFitParams_PYTHIA_mu5.h"
//#include "../../../headers/fitParameters/jetPtFitParams_PYTHIA_mu7.h"
#include "../../../headers/fitParameters/jetPtFitParams_PYTHIA_mu12.h"
// JESb fit params
//#include "../../../headers/fitParameters/JESbFitParams_PYTHIA_mu7.h"
//#include "../../../headers/fitParameters/JESbFitParams_PYTHIA_mu12.h"
//#include "../../../headers/fitParameters/JESbFitParams_PYTHIA_mu12_useMax.h"
#include "../../../headers/fitParameters/JESbFitParams_PYTHIA_mu12_newFitMethod.h"
// bJetNeutrinoEnergy fit params
#include "../../../headers/fitParameters/bJetNeutrinoEnergyFitParams_PYTHIA_mu12.h"
// muptrel fit parameters
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C0J1.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C0J2.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C0J3.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C0J4.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C0J5.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C0J6.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C1J1.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C1J2.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C1J3.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C1J4.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C1J5.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C1J6.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C2J1.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C2J2.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C2J3.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C2J4.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C2J5.h"
#include "../../../headers/fitParameters/muptrelFitParams/muptrelFitParams_C2J6.h"
// dR fit parameters
#include "../../../headers/fitParameters/dRFitParams/dRFitParams.h"
// hadronPtRel parameters
#include "../../../headers/fitParameters/hadronPtRelFitParams.h"
// muon pTrel weight to the pp data (doPtRelReweightToData)
#include "../../../headers/fitParameters/muPtRelReweight_PYTHIA_PF.h"

TF1 *fitFxn_hiBin, *fitFxn_vz, *fitFxn_jetPt, *fitFxn_PYTHIA_JESb, *fitFxn_PYTHIA_bJetNeutrinoEnergy, *fitFxn_dR, *fitFxn_hadronPtRel;
TF1 *fitFxn_muptrel_C0J1, *fitFxn_muptrel_C0J2, *fitFxn_muptrel_C0J3, *fitFxn_muptrel_C0J4, *fitFxn_muptrel_C0J5, *fitFxn_muptrel_C0J6;
TF1 *fitFxn_muptrel_C1J1, *fitFxn_muptrel_C1J2, *fitFxn_muptrel_C1J3, *fitFxn_muptrel_C1J4, *fitFxn_muptrel_C1J5, *fitFxn_muptrel_C1J6;
TF1 *fitFxn_muptrel_C2J1, *fitFxn_muptrel_C2J2, *fitFxn_muptrel_C2J3, *fitFxn_muptrel_C2J4, *fitFxn_muptrel_C2J5, *fitFxn_muptrel_C2J6;
// dR fit function
#include "../../../headers/fitFunctions/fitFxn_dR.h"
// hadronPtRel parameters
#include "../../../headers/fitFunctions/fitFxn_hadronPtRel.h"
// muptrel fit functions
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C0J1.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C0J2.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C0J3.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C0J4.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C0J5.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C0J6.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C1J1.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C1J2.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C1J3.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C1J4.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C1J5.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C1J6.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C2J1.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C2J2.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C2J3.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C2J4.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C2J5.h"
#include "../../../headers/fitFunctions/fitFxn_muptrel/fitFxn_muptrel_C2J6.h"
// vz-fit function
#include "../../../headers/fitFunctions/fitFxn_vz_PYTHIA.h"
// jetPt-fit function
#include "../../../headers/fitFunctions/fitFxn_jetPt.h"
// JESb-fit function
#include "../../../headers/fitFunctions/fitFxn_PYTHIA_JESb.h"
// bJetNeutrinoEnergy-fit function
#include "../../../headers/fitFunctions/fitFxn_PYTHIA_bJetNeutrinoEnergy.h"
// HLT fit params/fxn
#include "../../../headers/fitParameters/HLTFitParams_PYTHIA.h"
TF1 *fitFxn_PYTHIA_HLT;
#include "../../../headers/fitFunctions/fitFxn_PYTHIA_HLT.h"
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
// getPtRelFromDR function (pTrel from the muon-jet dR, leading correction)
#include "../../../headers/functions/getPtRelFromDR.h"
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
#include "../../../headers/introductions/printIntroduction_PYTHIA_scan_V3p7.h"
// analysis config
#include "../../../headers/config/config_PYTHIA.h"
// read config
#include "../../../headers/config/readConfig.h"
// remove HYDJET jets function
#include "../../../headers/functions/jet_filter/remove_HYDJET_jet.h"
// dataset naming functions
#include "../../../headers/functions/configureOutputDatasetName/configureOutputDatasetName_PYTHIA.h"
// dimuon mass calculation
#include "../../../headers/functions/calculateDimuonMass.h"
#include "../scan_mc_jet_variants.h"
#include "../scan_mc_muon_tag.h"
#include "../scan_calo_pf_match.h"
// calo-jet match jet ID for PF jets (config_PYTHIA.h: requireCaloJetMatch)
#include "../scan_calo_jet_match.h"

//~~~~~~~~~~~  initialize histograms ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// >>>>>>>>>> Reco jets
// ----------------------------------------- event histograms -----------------
TH1D *h_vz;
TH1D *h_vz_inclRecoMuonTag;
TH1D *h_vz_inclRecoMuonTag_triggerOn;
// ------------------------------- incl. reco jets per flavor -----------------
TH2D *h_inclRecoJetPt_flavor;
// jet pT with the nominal / JER-smear / JEU-up / JEU-down variants (templateIndexNames);
// [0] duplicates h_inclRecoJetPt_flavor. Selection and weights follow the nominal jet pT.
TH2D *h_inclRecoJetPt_flavor_var[NTemplateIndices];
TH2D *h_inclRecoJetPt_inclRecoMuonTag_flavor_var[NTemplateIndices];
TH2D *h_inclRecoJetEta_flavor;
TH2D *h_inclRecoJetPhi_flavor;
TH2D *h_inclRecoJetPt_inclRecoJetEta;
TH2D *h_inclRecoJetPt_inclRecoJetPhi;
TH2D *h_inclRecoJetEta_inclRecoJetPhi[NJetPtIndices];
// ------------------- incl. reco jets tagged to gen muon by flavor -----------
TH2D *h_inclRecoJetPt_inclGenMuonTag_flavor;
TH2D *h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_flavor;
TH2D *h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_genNeutrinoPt;
TH2D *h_inclRecoJetEta_inclGenMuonTag_flavor;
TH2D *h_inclRecoJetPhi_inclGenMuonTag_flavor;
TH2D *h_inclRecoJetPt_inclRecoJetEta_inclGenMuonTag;
TH2D *h_inclRecoJetPt_inclRecoJetPhi_inclGenMuonTag;
TH2D *h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag[NJetPtIndices];
// ------------------- incl. reco jets tagged to incl. reco muon by flavor -----
TH2D *h_inclRecoJetPt_inclRecoMuonTag_flavor;
TH2D *h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_flavor;
TH2D *h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_genNeutrinoPt;
TH2D *h_inclRecoJetEta_inclRecoMuonTag_flavor;
TH2D *h_inclRecoJetPhi_inclRecoMuonTag_flavor;
TH2D *h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag;
TH2D *h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag;
TH2D *h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[NJetPtIndices];
// ------------------- incl. reco jets tagged to incl. reco muon w/ trigger by flavor ----
TH2D *h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor;
TH2D *h_inclRecoJetEta_inclRecoMuonTag_triggerOn_flavor;
TH2D *h_inclRecoJetPhi_inclRecoMuonTag_triggerOn_flavor;
TH2D *h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn;
TH2D *h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn;
TH2D *h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_triggerOn[NJetPtIndices];
// ----------------- incl. reco jets tagged to matched reco muon by flavor ----
TH2D *h_inclRecoJetPt_matchedRecoMuonTag_flavor;
TH2D *h_inclRecoJetEta_matchedRecoMuonTag_flavor;
TH2D *h_inclRecoJetPhi_matchedRecoMuonTag_flavor;
TH2D *h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag;
TH2D *h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag;
TH2D *h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag[NJetPtIndices];
// ----- incl. reco jets tagged to matched reco muon by flavor, trigger on ----
TH2D *h_inclRecoJetPt_matchedRecoMuonTag_triggerOn_flavor;
TH2D *h_inclRecoJetEta_matchedRecoMuonTag_triggerOn_flavor;
TH2D *h_inclRecoJetPhi_matchedRecoMuonTag_triggerOn_flavor;
TH2D *h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag_triggerOn;
TH2D *h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag_triggerOn;
TH2D *h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn[NJetPtIndices];
// ----- leading reco jets tagged to matched reco muon by flavor, trigger on ----
TH2D *h_leadingRecoJetPt_inclRecoMuonTag_triggerOn_flavor;
// ------------------------------- in-jet reco muons by flavor, trigger on ----
// per-flavor template histograms [NTemplateIndices][kNJetFlavors]
TH2D *h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn[NTemplateIndices][kNJetFlavors];
TH2D *h_muptrel_recoJetPt_matchedRecoMuonTag_triggerOn[NTemplateIndices][kNJetFlavors];
TH2D *h_muptrel_recoJetPt_unmatchedRecoMuonTag_triggerOn[NTemplateIndices][kNJetFlavors];
TH2D *h_mupt_recoJetPt_inclRecoMuonTag_triggerOn[NTemplateIndices][kNJetFlavors];
TH3D *h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn[kNJetFlavors];   // ptRelMuPt3D.h, nominal jet pT only
TH3D *h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kNJetFlavors] = {nullptr};   // ptRelDeepCSV3D.h, nominal jet pT only, doCSVv2Map
TH3D *h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_var[NTemplateIndices][kNJetFlavors] = {{nullptr}};   // same map at the T1 (JER) / T2, T3 (JES) jet pT, doCSVv2JetVarMaps (2026-11-17)
TH3D *h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_even[2][kNJetFlavors] = {{nullptr}};   // T0 and T1 maps of the even-indexed events only, doCSVv2EvenOdd (2026-11-17)
TH3D *h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn[kNJetFlavors] = {nullptr};   // ptRelDeepCSV3D.h, doDeepCSVMap (2026-11-16)
// pTrel computed from the muon-jet dR (getPtRelFromDR.h) instead of getPtRel, same jets, weights and axes as the maps without FromDR; doPtRelFromDRMaps (2026-12-30)
TH2D *h_muptrelFromDR_recoJetPt_inclRecoMuonTag_triggerOn[NTemplateIndices][kNJetFlavors] = {{nullptr}};
TH3D *h_muptrelFromDR_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kNJetFlavors] = {nullptr};   // nominal jet pT only, needs doCSVv2Map
TH3D *h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kNJetFlavors] = {nullptr}, *h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kNJetFlavors] = {nullptr};   // system8.h, nominal jet pT, doSystem8Maps
TH3D *h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kNJetFlavors] = {nullptr}, *h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn[kNJetFlavors] = {nullptr};   // muonIP3D.h, nominal jet pT, doMuonIP3DMaps
TH2D *h_mueta_recoJetPt_inclRecoMuonTag_triggerOn[NTemplateIndices][kNJetFlavors];
TH2D *h_muphi_recoJetPt_inclRecoMuonTag_triggerOn[NTemplateIndices][kNJetFlavors];
TH2D *h_muJetDr_recoJetPt[NTemplateIndices][kNJetFlavors];
// ptRel templates with the jet axis smeared by axisSmearSigma[k] (config_PYTHIA.h),
// nominal jet pT; filled only with doAxisSmearScan
TH2D *h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_axisSmear[NAxisSmear][kNJetFlavors];
TH1D *h_axisSmearSigma;

// >>>>>>>>>> Gen jets
// ------------------------------- incl. gen jets per flavor ------------------
TH2D *h_inclGenJetPt_flavor;
// ------------------- incl. gen jets tagged to incl. gen muon by flavor ------
TH2D *h_inclGenJetPt_inclGenMuonTag_flavor;
// ------------------- incl. gen jets tagged to incl. reco muon by flavor -----
TH2D *h_inclGenJetPt_inclRecoMuonTag_flavor;
// ------- incl. gen jets tagged to incl. reco muon by flavor, trigger on -----
TH2D *h_inclGenJetPt_inclRecoMuonTag_triggerOn_flavor;
// ----------------- incl. gen jets tagged to matched reco muon by flavor -----
TH2D *h_inclGenJetPt_matchedRecoMuonTag_flavor;
// ----- incl. gen jets tagged to matched reco muon by flavor, trigger on -----
TH2D *h_inclGenJetPt_matchedRecoMuonTag_triggerOn_flavor;
// ------------------------------- in-jet reco muons by flavor, trigger on ----
TH2D *h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor[NJetPtIndices];
TH2D *h_recoJetPt_pthat;
TH2D *h_genJetPt_pthat;
// ---------------------------- Analysis histograms ---------------------------
TH2D *h_recoGenDr_flavor[NJetPtIndices];
TH2D *h_recoGenDpt_flavor[NJetPtIndices];
TH2D *h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[NJetPtIndices][7];
TH2D *h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[NJetPtIndices][7];
TH2D *h_muJetDr_flavor[NJetPtIndices];
TH1D *h_muptrel_proper_allJets[NJetPtIndices];
TH1D *h_muptrel_spillFromBelow_allJets[NJetPtIndices];
TH1D *h_muptrel_spillFromAbove_allJets[NJetPtIndices];
TH1D *h_dimuonMass;
TH1D *h_dimuonMass_sameSign;
TH1D *h_inclMuPt;


// Flavour for calo jets. ak4CaloJetAnalyzer/t has no jtPartonFlavor,
// jtHadronFlavor or bHadronNumber (checked on the PYTHIA withGS forest,
// 2026-09-15), so calo jets fall back to refparton_flavor. That branch marks a
// jet with no matched parton as -999, where jtPartonFlavor uses 0; map it to 0
// so those jets still land in xJets rather than in no category at all.
inline int caloJetPartonFlavor(int refpartonFlavor)
{
  return refpartonFlavor < -900 ? 0 : refpartonFlavor;
}

// Flavor and bHadronNumber for calo jets from the nearest ak4PF jet
// (scan_calo_pf_match.h), as PYTHIA_scan_response.C does for the flavor.
//
// Flavor: refparton_flavor keeps only ~35-45% of the jets PF calls b; most of
// the rest it calls g or x (plotCaloPFFlavorMatch_PYTHIA.C). The calo->PF match
// itself is clean (median dR ~ 0.02, ~100% of pairs on one gen jet above
// 50 GeV, plotCaloPFMatching_PYTHIA.C), so the PF jet's jtPartonFlavor is the
// better label and puts calo jets on the same definition as the PF scan. A calo
// jet with no PF jet within caloPFMatchDR keeps refparton_flavor.
//
// bHadronNumber: without it no calo jet can be bGS (17). A jet is bGS only if
// its flavor is also |5|, so it needs the PF flavor alongside: with
// refparton_flavor only 7 of the 289 PF bGS jets above 50 GeV were calo b. A
// calo jet with no PF match keeps 0.
bool   caloFlavorFromPFMatch        = true;
bool   caloBHadronNumberFromPFMatch = true;
double caloPFMatchDR                = 0.2;   // as PYTHIA_scan_response.C; see plotCaloPFMatching_PYTHIA.C

inline int caloJetFlavor(int idx, eventMap *em)
{
  const int fallback = caloJetPartonFlavor(em->refparton_flavor[idx]);
  if(!caloFlavorFromPFMatch) return fallback;
  return caloFlavorByPFMatch(em->jeteta[idx], em->jetphi[idx], caloPFMatchDR, fallback);
}

inline int caloJetBHadronNumber(int idx, eventMap *em)
{
  if(!caloBHadronNumberFromPFMatch) return 0;
  return caloBHadronNumberByPFMatch(em->jeteta[idx], em->jetphi[idx], caloPFMatchDR);
}

///////////////////////  start the program
void PYTHIA_scan(TString inputFile, TString outputFile); // forward declaration

// standalone entry point: PYTHIA_scan(N) reads forest N from the list and writes to EOS
// parity (2026-11-06): -1 = onlyEvenEvents / onlyOddEvents from the config; 0 = even-indexed events
// only, 1 = odd only, overriding it. The two halves are statistically independent template and
// pseudo-data samples for the b-purity closure; _evenEvents / _oddEvents in the output name.
void PYTHIA_scan(int group = 1, int parity = -1){

  if(parity == 0){ onlyEvenEvents = true;  onlyOddEvents = false; }
  else if(parity == 1){ onlyEvenEvents = false; onlyOddEvents = true; }
  else if(parity != -1){ std::cout << "\033[1;31m parity must be -1 (config), 0 (even) or 1 (odd) \033[0m" << std::endl; return; }
  if(onlyEvenEvents && onlyOddEvents){ std::cout << "\033[1;31m onlyEvenEvents and onlyOddEvents are both set \033[0m" << std::endl; return; }

  // full HiForest, not the skims -- the same list PYTHIA_skim_simple.C read from
  std::string inputFileList = "../../../fileNames/fileNames_PYTHIA_DiJet_withGS.txt";

  std::ifstream instr(inputFileList.c_str(), std::ifstream::in);
  if(!instr.is_open()){ cout << "filelist not found!! Exiting..." << endl; return; }
  std::string filename; Int_t ifile = 0;
  while(instr >> filename){ ifile++; if(ifile == group) break; }
  if(ifile < group){
    cout << "File index " << group << " out of range (list has " << ifile << " files). Exiting." << endl;
    return;
  }
  TString inputFile = TString(filename.c_str());

  if(requireCaloJetMatch && useCaloJetsOverride){
    std::cout << "\033[1;31m requireCaloJetMatch is a PF-jet ID; it cannot be combined with useCaloJetsOverride \033[0m" << std::endl;
    return;
  }

  if(doPtRelReweightToData && (!fillMu12 || fillMu5 || fillMu7 || useCaloJetsOverride)){
    std::cout << "\033[1;31m doPtRelReweightToData was derived for mu12 PF jets; it cannot be used with mu5 / mu7 or useCaloJetsOverride \033[0m" << std::endl;
    return;
  }

  TString outputBaseDir = "/eos/cms/store/group/phys_heavyions/cbennett/scanningOutput/";

  TString outputDatasetName = "";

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
    muPtMaxCut = 999.0;
  }
  else{};
  
  outputDatasetName = configureOutputDatasetName(generator,
						 doDiJetSample,
						 pthatcut,
						 doPThatWeight,
						 doVzReweight,
						 doJetPtReweight,
						 doGenJetPthatFilter,
						 doLeadingXjetDumpFilter,
						 doXdumpReweight,
						 doJetTrkMaxFilter,
						 doRemoveHYDJETjet,
						 doEtaPhiMask,
						 doDRReweight,
						 doWeightCut,
						 doJetAxisSmearing,
						 doWDecayFilter,
						 mu_phi,
						 sigma_phi,
						 mu_eta,
						 sigma_eta,
						 doHadronPtRelReweight,
						 doHadronPtRelReweightToMuon,
						 doBJetEnergyShift,
						 doBJetNeutrinoEnergyShift,
						 doJERCorrection,
						 doJESCorrection,				   
						 apply_JER_smear,
						 apply_JEU_shift_up,
						 apply_JEU_shift_down,
						 applyJet60Trigger,
						 applyJet80Trigger,
						 applyJet100Trigger,
						 applyMu12TriggerEfficiencyCorrection,
						 applyMu5Jet30Trigger,
						 applyMu5Jet40Trigger,
						 applyMu5Jet60Trigger,
						 muPtCut,
						 muPtMaxCut,
						 fillMu5,
						 fillMu7,
						 fillMu12,
						 useCaloJetsOverride,
						 useManualJEC,
						 caloFlavorFromPFMatch,
						 caloBHadronNumberFromPFMatch,
						 doAxisSmearScan,
						 requireCaloJetMatch,
						 doPtRelReweightToData);
  TString outputDir = Form("%s%s",outputBaseDir.Data(),outputDatasetName.Data());

  if(group == 0){ // query mode for condor submit scripts
    cout << "INPUTFILELIST=" << inputFileList << endl;
    cout << "OUTPUTDIR=" << outputDir << endl;
    return;
  }

  TString outputFile = Form("%s/PYTHIA_scan_output_%i.root",outputDir.Data(),group);

  if(gSystem->AccessPathName(outputDir)){
    std::cout << "\033[1;31m Output directory not found: \033[0m " << outputDir << std::endl;
    return;
  }

  PYTHIA_scan(inputFile, outputFile);
}

// condor entry point: called by jobManager with explicit file paths
void PYTHIA_scan(TString inputFile, TString outputFile){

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
    muPtMaxCut = 999.0;
  }
  else{};

  TString input = inputFile;
  std::cout << "input dataset = " << input << std::endl;

  TString output = outputFile;
  std::cout << "output dataset = " << output << std::endl;
  
  // TString input = Form("/eos/user/c/cbennett/skims/output_PYTHIA_DiJet_withGS/PYTHIA_DiJet_skim_output_%i.root",group);
  // // TString input = Form("/eos/cms/store/group/phys_heavyions/cbennett/skims/output_skim_testForest_PYTHIA_DiJet/PYTHIA_DiJet_skim_output_%i.root",group);
  // TString output = Form("/eos/cms/store/group/phys_heavyions/cbennett/scanningOutput/output_PYTHIA_DiJet_withGS_mu12_tight_pTmu-14_pThat-20_removeHYDJETjet0p45_jetTrkMaxFilter_vzReweight_jetPtReweight_projectableTemplates_2025-06-18/PYTHIA_DiJet_scan_output_%i.root",group);


  printIntroduction_PYTHIA_scan_V3p7();
  readConfig();

  // JET ENERGY CORRECTIONS
  vector<string> Files;
  // Calo jets need the AK4Calo payload: the forest corrects them with AK4PF,
  // which leaves them 22% low against gen. There is no Spring18 MC AK4Calo
  // file; the DATA L2Relative closes calo at 1.014 on PYTHIA. L2L3Residual is
  // data-only and is not applied to MC (it would overshoot to 1.05).
  if(useCaloJetsOverride){
    Files.push_back("../../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_L2Relative_AK4Calo.txt");
  }
  else{
    Files.push_back("../../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_L2Relative_AK4PF.txt"); // LXPLUS
  }
  JetCorrector JEC(Files);


  JetUncertainty JEU("../../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_Uncertainty_AK4PF.txt");


  
  h_vz = new TH1D("h_vz","vz, events with inclRecoJets",NVzBins,vzMin,vzMax);
  h_vz_inclRecoMuonTag = new TH1D("h_vz_inclRecoMuonTag","vz, events with inclRecoJets-inclRecoMuonTag",NVzBins,vzMin,vzMax);
  h_vz_inclRecoMuonTag_triggerOn = new TH1D("h_vz_inclRecoMuonTag_triggerOn","vz, events with inclRecoJets-inclRecoMuonTag-triggerOn",NVzBins,vzMin,vzMax);
  
	
  // Define histograms
  h_inclRecoJetPt_flavor = new TH2D("h_inclRecoJetPt_flavor","JetFlavorID vs incl. reco p_{T}^{jet}",NPtBins,ptMin,ptMax,27,-5,22);
  for(int t = 0; t < NTemplateIndices; t++){
    h_inclRecoJetPt_flavor_var[t] = new TH2D(Form("h_inclRecoJetPt_flavor_%s",templateIndexNames[t].c_str()),Form("JetFlavorID vs incl. reco p_{T}^{jet}, %s",templateIndexNames[t].c_str()),NPtBins,ptMin,ptMax,27,-5,22);
    h_inclRecoJetPt_inclRecoMuonTag_flavor_var[t] = new TH2D(Form("h_inclRecoJetPt_inclRecoMuonTag_flavor_%s",templateIndexNames[t].c_str()),Form("JetFlavorID vs incl. reco p_{T}^{jet}, tagged with incl. reco muon, %s",templateIndexNames[t].c_str()),NPtBins,ptMin,ptMax,27,-5,22);
    h_inclRecoJetPt_flavor_var[t]->Sumw2();
    h_inclRecoJetPt_inclRecoMuonTag_flavor_var[t]->Sumw2();
  }
  h_inclRecoJetEta_flavor = new TH2D("h_inclRecoJetEta_flavor","JetFlavorID vs incl. reco #eta^{jet}",NEtaBins,etaMin,etaMax,27,-5,22);
  h_inclRecoJetPhi_flavor = new TH2D("h_inclRecoJetPhi_flavor","JetFlavorID vs incl. reco #phi^{jet}",NPhiBins,phiMin,phiMax,27,-5,22);
  h_inclRecoJetPt_inclRecoJetEta = new TH2D("h_inclRecoJetPt_inclRecoJetEta","incl. reco p_{T}^{jet} vs. incl. reco #eta^{jet}",NPtBins,ptMin,ptMax,NEtaBins,etaMin,etaMax);
  h_inclRecoJetPt_inclRecoJetPhi = new TH2D("h_inclRecoJetPt_inclRecoJetPhi","incl. reco p_{T}^{jet} vs. incl. reco #phi^{jet}",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);

  h_inclRecoJetPt_inclGenMuonTag_flavor = new TH2D("h_inclRecoJetPt_inclGenMuonTag_flavor","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with incl. gen muon",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_flavor = new TH2D("h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_flavor","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with incl. gen muon & gen neutrino",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_genNeutrinoPt = new TH2D("h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_genNeutrinoPt","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with incl. gen muon & gen neutrino",NPtBins,ptMin,ptMax,100,0,100);
  h_inclRecoJetEta_inclGenMuonTag_flavor = new TH2D("h_inclRecoJetEta_inclGenMuonTag_flavor","JetFlavorID vs incl. reco #eta^{jet}, tagged with incl. gen muon",NEtaBins,etaMin,etaMax,27,-5,22);
  h_inclRecoJetPhi_inclGenMuonTag_flavor = new TH2D("h_inclRecoJetPhi_inclGenMuonTag_flavor","JetFlavorID vs incl. reco #phi^{jet}, tagged with incl. gen muon",NPhiBins,phiMin,phiMax,27,-5,22);
  h_inclRecoJetPt_inclRecoJetEta_inclGenMuonTag = new TH2D("h_inclRecoJetPt_inclRecoJetEta_inclGenMuonTag","incl. reco p_{T}^{jet} vs. incl. reco #eta^{jet}, tagged with incl. gen muon",NPtBins,ptMin,ptMax,NEtaBins,etaMin,etaMax);
  h_inclRecoJetPt_inclRecoJetPhi_inclGenMuonTag = new TH2D("h_inclRecoJetPt_inclRecoJetPhi_inclGenMuonTag","incl. reco p_{T}^{jet} vs. incl. reco #phi^{jet}, tagged with incl. gen muon",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);
  
  h_inclRecoJetPt_inclRecoMuonTag_flavor = new TH2D("h_inclRecoJetPt_inclRecoMuonTag_flavor","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_flavor = new TH2D("h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_flavor","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with incl. reco muon & gen neutrino",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_genNeutrinoPt = new TH2D("h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_genNeutrinoPt","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with incl. gen muon & gen neutrino",NPtBins,ptMin,ptMax,100,0,100);
  h_inclRecoJetEta_inclRecoMuonTag_flavor = new TH2D("h_inclRecoJetEta_inclRecoMuonTag_flavor","JetFlavorID vs incl. reco #eta^{jet}, tagged with incl. reco muon",NEtaBins,etaMin,etaMax,27,-5,22);
  h_inclRecoJetPhi_inclRecoMuonTag_flavor = new TH2D("h_inclRecoJetPhi_inclRecoMuonTag_flavor","JetFlavorID vs incl. reco #phi^{jet}, tagged with incl. reco muon",NPhiBins,phiMin,phiMax,27,-5,22);
  h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag = new TH2D("h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag","incl. reco p_{T}^{jet} vs. incl. reco #eta^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax,NEtaBins,etaMin,etaMax);
  h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag = new TH2D("h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag","incl. reco p_{T}^{jet} vs. incl. reco #phi^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);

  h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor = new TH2D("h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with incl. reco muon, trigger ON",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclRecoJetEta_inclRecoMuonTag_triggerOn_flavor = new TH2D("h_inclRecoJetEta_inclRecoMuonTag_triggerOn_flavor","JetFlavorID vs incl. reco #eta^{jet}, tagged with incl. reco muon, trigger ON",NEtaBins,etaMin,etaMax,27,-5,22);
  h_inclRecoJetPhi_inclRecoMuonTag_triggerOn_flavor = new TH2D("h_inclRecoJetPhi_inclRecoMuonTag_triggerOn_flavor","JetFlavorID vs incl. reco #phi^{jet}, tagged with incl. reco muon, trigger ON",NPhiBins,phiMin,phiMax,27,-5,22);
  h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn = new TH2D("h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn","incl. reco p_{T}^{jet} vs. incl. reco #eta^{jet}, tagged with incl. reco muon, trigger ON",NPtBins,ptMin,ptMax,NEtaBins,etaMin,etaMax);
  h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn = new TH2D("h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn","incl. reco p_{T}^{jet} vs. incl. reco #phi^{jet}, tagged with incl. reco muon, trigger ON",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);
  
  h_inclRecoJetPt_matchedRecoMuonTag_flavor = new TH2D("h_inclRecoJetPt_matchedRecoMuonTag_flavor","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with matched reco muon",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclRecoJetEta_matchedRecoMuonTag_flavor = new TH2D("h_inclRecoJetEta_matchedRecoMuonTag_flavor","JetFlavorID vs incl. reco #eta^{jet}, tagged with matched reco muon",NEtaBins,etaMin,etaMax,27,-5,22);
  h_inclRecoJetPhi_matchedRecoMuonTag_flavor = new TH2D("h_inclRecoJetPhi_matchedRecoMuonTag_flavor","JetFlavorID vs incl. reco #phi^{jet}, tagged with matched. reco muon",NPhiBins,phiMin,phiMax,27,-5,22);
  h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag = new TH2D("h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag","incl. reco p_{T}^{jet} vs. incl. reco #eta^{jet}, tagged with matched reco muon",NPtBins,ptMin,ptMax,NEtaBins,etaMin,etaMax);
  h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag = new TH2D("h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag","incl. reco p_{T}^{jet} vs. incl. reco #phi^{jet}, tagged with matched reco muon",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);

  h_inclRecoJetPt_matchedRecoMuonTag_triggerOn_flavor = new TH2D("h_inclRecoJetPt_matchedRecoMuonTag_triggerOn_flavor","JetFlavorID vs incl. reco p_{T}^{jet}, tagged with matched reco muon, trigger ON",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclRecoJetEta_matchedRecoMuonTag_triggerOn_flavor = new TH2D("h_inclRecoJetEta_matchedRecoMuonTag_triggerOn_flavor","JetFlavorID vs incl. reco #eta^{jet}, tagged with matched reco muon, trigger ON",NEtaBins,etaMin,etaMax,27,-5,22);
  h_inclRecoJetPhi_matchedRecoMuonTag_triggerOn_flavor = new TH2D("h_inclRecoJetPhi_matchedRecoMuonTag_triggerOn_flavor","JetFlavorID vs incl. reco #phi^{jet}, tagged with matched. reco muon, trigger ON",NPhiBins,phiMin,phiMax,27,-5,22);
  h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag_triggerOn = new TH2D("h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag_triggerOn","incl. reco p_{T}^{jet} vs. incl. reco #eta^{jet}, tagged with matched reco muon, trigger ON",NPtBins,ptMin,ptMax,NEtaBins,etaMin,etaMax);
  h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag_triggerOn = new TH2D("h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag_triggerOn","incl. reco p_{T}^{jet} vs. incl. reco #phi^{jet}, tagged with matched reco muon, trigger ON",NPtBins,ptMin,ptMax,NPhiBins,phiMin,phiMax);
  
  h_leadingRecoJetPt_inclRecoMuonTag_triggerOn_flavor = new TH2D("h_leadingRecoJetPt_inclRecoMuonTag_triggerOn_flavor","JetFlavorID vs leading reco p_{T}^{jet}, tagged with incl. reco muon, trigger ON",NPtBins,ptMin,ptMax,27,-5,22);
  
  
  h_inclGenJetPt_flavor = new TH2D("h_inclGenJetPt_flavor","JetFlavorID vs incl. gen p_{T}^{jet}",NPtBins,ptMin,ptMax,27,-5,22);

  h_inclGenJetPt_inclGenMuonTag_flavor = new TH2D("h_inclGenJetPt_inclGenMuonTag_flavor","JetFlavorID vs incl. gen p_{T}^{jet}, tagged with incl. gen muon",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclGenJetPt_inclRecoMuonTag_flavor = new TH2D("h_inclGenJetPt_inclRecoMuonTag_flavor","JetFlavorID vs incl. gen p_{T}^{jet}, tagged with incl. reco muon",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclGenJetPt_inclRecoMuonTag_triggerOn_flavor = new TH2D("h_inclGenJetPt_inclRecoMuonTag_triggerOn_flavor","JetFlavorID vs incl. gen p_{T}^{jet}, tagged with incl. reco muon, trigger ON",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclGenJetPt_matchedRecoMuonTag_flavor = new TH2D("h_inclGenJetPt_matchedRecoMuonTag_flavor","JetFlavorID vs incl. gen p_{T}^{jet}, tagged with matched reco muon",NPtBins,ptMin,ptMax,27,-5,22);
  h_inclGenJetPt_matchedRecoMuonTag_triggerOn_flavor = new TH2D("h_inclGenJetPt_matchedRecoMuonTag_triggerOn_flavor","JetFlavorID vs incl. gen p_{T}^{jet}, tagged with matched reco muon, trigger ON",NPtBins,ptMin,ptMax,27,-5,22);

  h_recoJetPt_pthat = new TH2D("h_recoJetPt_pthat","reco p_{T}^{jet} vs. #hat{p}_{T}, PYTHIA; reco p_{T}^{jet} [GeV]; #hat{p}_{T} [GeV]",NPtBins,ptMin,ptMax,NPtBins,ptMin,ptMax);
  h_genJetPt_pthat = new TH2D("h_genJetPt_pthat","gen p_{T}^{jet} vs. #hat{p}_{T}, PYTHIA; gen p_{T}^{jet} [GeV]; #hat{p}_{T} [GeV]",NPtBins,ptMin,ptMax,NPtBins,ptMin,ptMax);

  h_dimuonMass = new TH1D("h_dimuonMass","dimuon mass (opposite sign); m_{#mu#mu} [GeV]; Entries",NDimuonMassBins,dimuonMassMin,dimuonMassMax);
  h_dimuonMass_sameSign = new TH1D("h_dimuonMass_sameSign","dimuon mass (same sign); m_{#mu#mu} [GeV]; Entries",NDimuonMassBins,dimuonMassMin,dimuonMassMax);
  h_inclMuPt = new TH1D("h_inclMuPt","incl. muon p_{T}; muon p_{T}; Entries",NMuPtBins,muPtMin,muPtMax);

  // muon-based 2d histograms
  if(doAxisSmearScan){
    h_axisSmearSigma = new TH1D("h_axisSmearSigma","jet-axis smearing #sigma (#eta and #phi) of each axisSmear index;index;#sigma",NAxisSmear,-0.5,NAxisSmear-0.5);
    for(int k = 0; k < NAxisSmear; k++){
      h_axisSmearSigma->SetBinContent(k+1, axisSmearSigma[k]);
      for(int f = 0; f < kNJetFlavors; f++){
        h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_axisSmear[k][f] = new TH2D(Form("h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_%s_axisSmear%i",kFlavorNames[f],k),Form("muon #it{p}_{T}^{rel} vs jet #it{p}_{T}, %s, jet axis smeared #sigma = %.3f",kFlavorNames[f],axisSmearSigma[k]),NMuRelPtBins,muRelPtMin,muRelPtMax,NPtBins,ptMin,ptMax);
        h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_axisSmear[k][f]->Sumw2();
      }
    }
  }
  for(int t = 0; t < NTemplateIndices; t++) for(int f = 0; f < kNJetFlavors; f++){
    h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn[t][f] = new TH2D(Form("h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_%s_T%i",kFlavorNames[f],t),Form("muon #it{p}_{T}^{rel} vs jet #it{p}_{T}, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()),NMuRelPtBins,muRelPtMin,muRelPtMax,NPtBins,ptMin,ptMax);
    h_muptrel_recoJetPt_matchedRecoMuonTag_triggerOn[t][f] = new TH2D(Form("h_muptrel_recoJetPt_matchedRecoMuonTag_triggerOn_%s_T%i",kFlavorNames[f],t),Form("muon #it{p}_{T}^{rel} vs jet #it{p}_{T}, matched muons, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()),NMuRelPtBins,muRelPtMin,muRelPtMax,NPtBins,ptMin,ptMax);
    h_muptrel_recoJetPt_unmatchedRecoMuonTag_triggerOn[t][f] = new TH2D(Form("h_muptrel_recoJetPt_unmatchedRecoMuonTag_triggerOn_%s_T%i",kFlavorNames[f],t),Form("muon #it{p}_{T}^{rel} vs jet #it{p}_{T}, unmatched muons, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()),NMuRelPtBins,muRelPtMin,muRelPtMax,NPtBins,ptMin,ptMax);
    h_mupt_recoJetPt_inclRecoMuonTag_triggerOn[t][f] = new TH2D(Form("h_mupt_recoJetPt_inclRecoMuonTag_triggerOn_%s_T%i",kFlavorNames[f],t),Form("muon #it{p}_{T} vs jet #it{p}_{T}, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()),NMuPtBins,muPtMin,muPtMax,NPtBins,ptMin,ptMax);
    h_mueta_recoJetPt_inclRecoMuonTag_triggerOn[t][f] = new TH2D(Form("h_mueta_recoJetPt_inclRecoMuonTag_triggerOn_%s_T%i",kFlavorNames[f],t),Form("muon #it{#eta} vs jet #it{p}_{T}, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()),NTrkEtaBins,trkEtaMin,trkEtaMax,NPtBins,ptMin,ptMax);
    h_muphi_recoJetPt_inclRecoMuonTag_triggerOn[t][f] = new TH2D(Form("h_muphi_recoJetPt_inclRecoMuonTag_triggerOn_%s_T%i",kFlavorNames[f],t),Form("muon #it{#phi} vs jet #it{p}_{T}, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()),NPhiBins,phiMin,phiMax,NPtBins,ptMin,ptMax);
    h_muJetDr_recoJetPt[t][f] = new TH2D(Form("h_muJetDr_recoJetPt_%s_T%i",kFlavorNames[f],t),Form("#it{#Delta r}(muon,jet) vs jet #it{p}_{T}, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()),NdRBins,dRBinMin,dRBinMax,NPtBins,ptMin,ptMax);
  }
  
  /////////////  Sumw2 commands
  h_vz->Sumw2();
  h_vz_inclRecoMuonTag->Sumw2();
  h_vz_inclRecoMuonTag_triggerOn->Sumw2();

  h_inclRecoJetPt_flavor->Sumw2();
  h_inclRecoJetEta_flavor->Sumw2();
  h_inclRecoJetPhi_flavor->Sumw2();
  h_inclRecoJetPt_inclRecoJetEta->Sumw2();
  h_inclRecoJetPt_inclRecoJetPhi->Sumw2();

  h_inclRecoJetPt_inclGenMuonTag_flavor->Sumw2();
  h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_flavor->Sumw2();
  h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_genNeutrinoPt->Sumw2();
  h_inclRecoJetEta_inclGenMuonTag_flavor->Sumw2();
  h_inclRecoJetPhi_inclGenMuonTag_flavor->Sumw2();
  h_inclRecoJetPt_inclRecoJetEta_inclGenMuonTag->Sumw2();
  h_inclRecoJetPt_inclRecoJetPhi_inclGenMuonTag->Sumw2();
  
  h_inclRecoJetPt_inclRecoMuonTag_flavor->Sumw2();
  h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_flavor->Sumw2();
  h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_genNeutrinoPt->Sumw2();
  h_inclRecoJetEta_inclRecoMuonTag_flavor->Sumw2();
  h_inclRecoJetPhi_inclRecoMuonTag_flavor->Sumw2();
  h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag->Sumw2();
  h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag->Sumw2();

  h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor->Sumw2();
  h_inclRecoJetEta_inclRecoMuonTag_triggerOn_flavor->Sumw2();
  h_inclRecoJetPhi_inclRecoMuonTag_triggerOn_flavor->Sumw2();
  h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn->Sumw2();
  h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Sumw2();

  h_inclRecoJetPt_matchedRecoMuonTag_flavor->Sumw2();
  h_inclRecoJetEta_matchedRecoMuonTag_flavor->Sumw2();
  h_inclRecoJetPhi_matchedRecoMuonTag_flavor->Sumw2();
  h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag->Sumw2();
  h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag->Sumw2();
  
  h_inclRecoJetPt_matchedRecoMuonTag_triggerOn_flavor->Sumw2();
  h_inclRecoJetEta_matchedRecoMuonTag_triggerOn_flavor->Sumw2();
  h_inclRecoJetPhi_matchedRecoMuonTag_triggerOn_flavor->Sumw2();
  h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag_triggerOn->Sumw2();
  h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag_triggerOn->Sumw2();

  h_leadingRecoJetPt_inclRecoMuonTag_triggerOn_flavor->Sumw2();

  h_inclGenJetPt_flavor->Sumw2();
  h_inclGenJetPt_inclGenMuonTag_flavor->Sumw2();
  h_inclGenJetPt_inclRecoMuonTag_flavor->Sumw2();
  h_inclGenJetPt_inclRecoMuonTag_triggerOn_flavor->Sumw2();
  h_inclGenJetPt_matchedRecoMuonTag_flavor->Sumw2();
  h_inclGenJetPt_matchedRecoMuonTag_triggerOn_flavor->Sumw2();

  h_recoJetPt_pthat->Sumw2();	
  h_genJetPt_pthat->Sumw2();

  h_dimuonMass->Sumw2();
  h_dimuonMass_sameSign->Sumw2();
  h_inclMuPt->Sumw2();

  for(int t = 0; t < NTemplateIndices; t++) for(int f = 0; f < kNJetFlavors; f++){
    h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Sumw2();
    if(t == 0) h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn[f] = bookPtRelMuPt3D(Form("h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn_%s",kFlavorNames[f]), Form("muon p_{T}^{rel} x muon p_{T} x jet p_{T}, %s",kFlavorNames[f]), muPtCut);
    if(t == 0 && doCSVv2Map) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f] = bookPtRelJetPtCSVv2_3D(Form("h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_%s",kFlavorNames[f]), Form("muon p_{T}^{rel} x jet p_{T} x CSVv2, %s",kFlavorNames[f]));
    if(t > 0 && doCSVv2JetVarMaps) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_var[t][f] = bookPtRelJetPtCSVv2_3D(Form("h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_%s_T%i",kFlavorNames[f],t), Form("muon p_{T}^{rel} x jet p_{T} x CSVv2, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()));
    if(t < 2 && doCSVv2EvenOdd) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_even[t][f] = bookPtRelJetPtCSVv2_3D(Form("h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_%s_T%i_even",kFlavorNames[f],t), Form("muon p_{T}^{rel} x jet p_{T} x CSVv2, %s,%s, even events",kFlavorNames[f],templateIndexNames[t].c_str()));
    if(t == 0 && doDeepCSVMap) h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn[f] = bookPtRelJetPtDeepCSV3D(Form("h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn_%s",kFlavorNames[f]), Form("muon p_{T}^{rel} x jet p_{T} x DeepCSV, %s",kFlavorNames[f]));
    if(doPtRelFromDRMaps){
      h_muptrelFromDR_recoJetPt_inclRecoMuonTag_triggerOn[t][f] = new TH2D(Form("h_muptrelFromDR_recoJetPt_inclRecoMuonTag_triggerOn_%s_T%i",kFlavorNames[f],t),Form("muon #it{p}_{T}^{rel} (from #Delta r) vs jet #it{p}_{T}, %s,%s",kFlavorNames[f],templateIndexNames[t].c_str()),NMuRelPtBins,muRelPtMin,muRelPtMax,NPtBins,ptMin,ptMax);
      h_muptrelFromDR_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Sumw2();
      if(t == 0 && doCSVv2Map) h_muptrelFromDR_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f] = bookPtRelJetPtCSVv2_3D(Form("h_muptrelFromDR_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_%s",kFlavorNames[f]), Form("muon p_{T}^{rel} (from #Delta r) x jet p_{T} x CSVv2, %s",kFlavorNames[f]));
    }
    if(t == 0 && doMuonIP3DMaps){ h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f] = bookMuIP3DMap(Form("h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_%s",kFlavorNames[f]), Form("muon IP3D, %s",kFlavorNames[f])); h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn[f] = bookMuPtRelIP3DMap(Form("h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn_%s",kFlavorNames[f]), Form("muon ptRel x IP3D, %s",kFlavorNames[f])); }
    if(t == 0 && doSystem8Maps){ h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f] = bookS8Map(Form("h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_%s",kFlavorNames[f]), Form("System8 n, %s",kFlavorNames[f]), "CSVv2"); h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f] = bookS8Map(Form("h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_%s",kFlavorNames[f]), Form("System8 p, %s",kFlavorNames[f]), "CSVv2"); }
    h_muptrel_recoJetPt_matchedRecoMuonTag_triggerOn[t][f]->Sumw2();
    h_muptrel_recoJetPt_unmatchedRecoMuonTag_triggerOn[t][f]->Sumw2();
    h_mupt_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Sumw2();
    h_mueta_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Sumw2();
    h_muphi_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Sumw2();
    h_muJetDr_recoJetPt[t][f]->Sumw2();
  }
  
  for(int j = 0; j < NJetPtIndices; j++){
	
    //
    if(j==0) {
      
      h_inclRecoJetEta_inclRecoJetPhi[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with incl. gen muon, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with incl. reco muon, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_triggerOn[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_triggerOn_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with incl. reco muon, trigger ON,  p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with matched reco muon, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with matched reco muon, trigger ON, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_recoGenDr_flavor[j] = new TH2D(Form("h_recoGenDr_J%i",j),Form("JetFlavorID vs #Delta r(recoJet,genJet), p_{T}^{jet} %3.0f - %3.0f ",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,1,27,-5,22); 
      h_recoGenDpt_flavor[j] = new TH2D(Form("h_recoGenDpt_J%i",j),Form("JetFlavorID vs #Delta p_{T}/p_{T}(recoJet,genJet), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,5,27,-5,22);

      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][0] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_allJets_J%i",j),Form("allJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][1] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_bJets_J%i",j),Form("bJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][2] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_cJets_J%i",j),Form("cJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][3] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_udJets_J%i",j),Form("udJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][4] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_sJets_J%i",j),Form("sJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][5] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_gJets_J%i",j),Form("gJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][6] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_xJets_J%i",j),Form("xJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][0] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_allJets_J%i",j),Form("allJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][1] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_bJets_J%i",j),Form("bJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][2] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_cJets_J%i",j),Form("cJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][3] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_udJets_J%i",j),Form("udJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][4] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_sJets_J%i",j),Form("sJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][5] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_gJets_J%i",j),Form("gJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][6] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_xJets_J%i",j),Form("xJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      

    }
    else {
      
      h_inclRecoJetEta_inclRecoJetPhi[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with incl. gen muon, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with incl. reco muon, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_triggerOn[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_triggerOn_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with incl. reco muon, trigger ON,  p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with matched reco muon, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn[j] = new TH2D(Form("h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn_J%i",j),Form("incl. reco #phi^{jet} vs. incl. reco #eta^{jet}, tagged with matched reco muon, trigger ON, p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NEtaBins,etaMin,etaMax,NPhiBins,phiMin,phiMax);
      h_recoGenDr_flavor[j] = new TH2D(Form("h_recoGenDr_J%i",j),Form("JetFlavorID vs #Delta r(recoJet,genJet), p_{T}^{jet} %3.0f - %3.0f ",jetPtEdges[j-1],jetPtEdges[j]),100,0,1,27,-5,22); 
      h_recoGenDpt_flavor[j] = new TH2D(Form("h_recoGenDpt_J%i",j),Form("JetFlavorID vs #Delta p_{T}/p_{T}(recoJet,genJet), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),100,0,5,27,-5,22);
      // new response matrices
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][0] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_allJets_J%i",j),Form("allJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][1] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_bJets_J%i",j),Form("bJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][2] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_cJets_J%i",j),Form("cJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][3] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_udJets_J%i",j),Form("udJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][4] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_sJets_J%i",j),Form("sJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][5] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_gJets_J%i",j),Form("gJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][6] = new TH2D(Form("h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon_xJets_J%i",j),Form("xJets, muon pTrel (genJet,genMuon) vs. muon pTrel(recoJet,matchedRecoMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax,NMuRelPtBins,muRelPtMin,muRelPtMax);
      
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][0] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_allJets_J%i",j),Form("allJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][1] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_bJets_J%i",j),Form("bJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][2] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_cJets_J%i",j),Form("cJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][3] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_udJets_J%i",j),Form("udJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][4] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_sJets_J%i",j),Form("sJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][5] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_gJets_J%i",j),Form("gJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][6] = new TH2D(Form("h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon_xJets_J%i",j),Form("xJets, muon pTrel(recoJet,matchedRecoMuon) / muon pTrel (genJet,genMuon) vs. muon pTrel (genJet,genMuon), p_{T}^{jet} %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),100,0,5,NMuRelPtBins,muRelPtMin,muRelPtMax);
      
      
    }


    h_inclRecoJetEta_inclRecoJetPhi[j]->Sumw2();
    h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag[j]->Sumw2();
    h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[j]->Sumw2();
    h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_triggerOn[j]->Sumw2();
    h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag[j]->Sumw2();
    h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn[j]->Sumw2();
    h_recoGenDr_flavor[j]->Sumw2();
    h_recoGenDpt_flavor[j]->Sumw2();
    for(int k = 0; k < NJetPtIndices; k++){
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][k]->Sumw2();
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][k]->Sumw2();
    }

    
    if(j==0){
      h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor[j] = new TH2D(Form("h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor_J%i",j),Form("JetFlavorID vs. p_{T}^{rel} (w.r.t. genJet), p_{T}^{jet} %3.0f - %3.0f", jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax,27,-5,22);
    }
    else{
      h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor[j] = new TH2D(Form("h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor_J%i",j),Form("JetFlavorID vs. p_{T}^{rel} (w.r.t. genJet), p_{T}^{jet} %3.0f - %3.0f", jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax,27,-5,22);
    }

    h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor[j]->Sumw2();

  }

  // new debug histograms
  for(int j = 0; j < NJetPtIndices; j++){
    if(j==0){
      h_muptrel_proper_allJets[j] = new TH1D(Form("h_muptrel_proper_allJets_J%i",j),Form("muptrel, proper, pTjet %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrel_spillFromBelow_allJets[j] = new TH1D(Form("h_muptrel_spillFromBelow_allJets_J%i",j),Form("muptrel, spillFromBelow, pTjet %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrel_spillFromAbove_allJets[j] = new TH1D(Form("h_muptrel_spillFromAbove_allJets_J%i",j),Form("muptrel, spillFromAbove, pTjet %3.0f - %3.0f",jetPtEdges[0],jetPtEdges[NJetPtIndices-1]),NMuRelPtBins,muRelPtMin,muRelPtMax);
    }
    else{
      h_muptrel_proper_allJets[j] = new TH1D(Form("h_muptrel_proper_allJets_J%i",j),Form("muptrel, proper, pTjet %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrel_spillFromBelow_allJets[j] = new TH1D(Form("h_muptrel_spillFromBelow_allJets_J%i",j),Form("muptrel, spillFromBelow, pTjet %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax);
      h_muptrel_spillFromAbove_allJets[j] = new TH1D(Form("h_muptrel_spillFromAbove_allJets_J%i",j),Form("muptrel, spillFromAbove, pTjet %3.0f - %3.0f",jetPtEdges[j-1],jetPtEdges[j]),NMuRelPtBins,muRelPtMin,muRelPtMax);
    }

    h_muptrel_proper_allJets[j]->Sumw2();
    h_muptrel_spillFromBelow_allJets[j]->Sumw2();
    h_muptrel_spillFromAbove_allJets[j]->Sumw2();
  }

  
  

  TFile *f = TFile::Open(input);
  cout << "File opened!" << endl;
  auto em = new eventMap(f);
  em->isMC = isMC_status;
  em->AASetup = AASetup_status;
  cout << "Initializing variables ... " << endl;
  em->init();
  cout << "Loading jet..." << endl;
  if(useCaloJetsOverride) em->loadJet("ak4CaloJetAnalyzer/t");
  else em->loadJet("ak4PFJetAnalyzer/t");
  if(doCSVv2Map) em->loadCSVv2();   // discr_csvV2 of the same jet collection (-99 if the tree has none)
  if(doDeepCSVMap) em->loadDeepCSV();   // discr_deepCSV of the same jet collection (-1 = not evaluated, -99 if the tree has none)
  if((doSystem8Maps || doMuonIP3DMaps) && !doCSVv2Map) em->loadCSVv2();   // system8.h, muonIP3D.h need discr_csvV2
  // second, un-friended read of the PF jet tree for calo bHadronNumber
  if(useCaloJetsOverride){
    attachCaloPFMatchTree(f, "ak4PFJetAnalyzer/t", caloFlavorFromPFMatch, caloBHadronNumberFromPFMatch);
    if(g_pfHasFlav) cout << "calo flavor from the PF jet within dR < " << caloPFMatchDR << endl;
    if(g_pfHasBHad) cout << "calo bHadronNumber from the PF jet within dR < " << caloPFMatchDR << endl;
  }
  else g_pfTree = nullptr;
  // calo jets for the PF-jet calo-match ID (scan_calo_jet_match.h)
  g_caloTree = nullptr;
  if(!useCaloJetsOverride){
    if(!attachCaloJetMatchTree(f, em->evtTree->GetEntries(), caloJetTreeNamePP) && requireCaloJetMatch){
      cout << "\033[1;31m requireCaloJetMatch is set but the calo jets cannot be read; aborting \033[0m" << endl;
      return;
    }
  }
  // with requireCaloJetMatch, a PF jet with no calo jet inside caloMatchDr is
  // invisible to every reco-jet loop below
  auto failsCaloJetMatch = [&](int k){
    if(!requireCaloJetMatch) return false;
    double caloRawPt_k;
    return closestCaloJetDr(em->jeteta[k], em->jetphi[k], caloRawPt_k) >= caloMatchDr;
  };
  cout << "Loading muon..." << endl;
  em->loadMuon("ggHiNtuplizerGED/EventTree");
  if(doMuonIP3DMaps && !em->loadMuonIP3D()){ std::cout << "\033[1;31m doMuonIP3DMaps is set but the muon tree has no muIP3D; aborting \033[0m" << std::endl; return; }
  cout << "Loading muon triggers..." << endl;
  em->loadHLT("hltanalysis/HltTree");
  //cout << "Loading tracks..." << endl;
  //em->loadTrack();
  cout << "Loading gen particles..." << endl;
  em->loadGenParticle("HiGenParticleAna/hi");
  cout << "Variables initilized!" << endl << endl ;

  int NEvents = em->evtTree->GetEntries();
  cout << "Number of events = " << NEvents << endl;


  // define event filters
  em->regEventFilter(NeventFilters, eventFilters);


  
  TRandom *randomGenerator = new TRandom2();
  // separate, fixed-seed generator for the multi-sigma axis-smearing scan, so
  // turning it on does not shift randomGenerator's sequence (JER-smeared templates)
  TRandom3 axisSmearRandom(20261005);

  // jet-energy resolution fit function
  TF1 *JER_fxn = new TF1("JER_fxn","sqrt([0]*[0] + [1]*[1]/x + [2]*[2]/(x*x))",50,300);
  JER_fxn->SetParameter(0,1.26585e-01);
  JER_fxn->SetParameter(1,-9.72986e-01);
  JER_fxn->SetParameter(2,3.67352e-04);

  if(fillMu5){
    loadFitFxn_vz_mu5();
  }
  else if(fillMu7){
    loadFitFxn_vz_mu7();
  }
  else if(fillMu12){
    loadFitFxn_vz_mu12();
  }
  else{};
  
  loadFitFxn_jetPt();
  loadFitFxn_PYTHIA_JESb();
  loadFitFxn_PYTHIA_bJetNeutrinoEnergy();
  loadFitFxn_dR();
  loadFitFxn_hadronPtRel();
  // load muptrel fix fxns
  loadFitFxn_muptrel_C0J1();
  loadFitFxn_muptrel_C0J2();
  loadFitFxn_muptrel_C0J3();
  loadFitFxn_muptrel_C0J4();
  loadFitFxn_muptrel_C0J5();
  loadFitFxn_muptrel_C0J6();
  loadFitFxn_muptrel_C1J1();
  loadFitFxn_muptrel_C1J2();
  loadFitFxn_muptrel_C1J3();
  loadFitFxn_muptrel_C1J4();
  loadFitFxn_muptrel_C1J5();
  loadFitFxn_muptrel_C1J6();
  loadFitFxn_muptrel_C2J1();
  loadFitFxn_muptrel_C2J2();
  loadFitFxn_muptrel_C2J3();
  loadFitFxn_muptrel_C2J4();
  loadFitFxn_muptrel_C2J5();
  loadFitFxn_muptrel_C2J6();

  loadFitFxn_PYTHIA_HLT();

  TFile *f_neutrino_energy_fraction_map = TFile::Open("/eos/cms/store/group/phys_heavyions/cbennett/maps/neutrino_energy_fraction_map.root");
  TH2D *neutrino_energy_fraction_map;
  TH1D *neutrino_energy_fraction_map_proj;
  f_neutrino_energy_fraction_map->GetObject("neutrino_energy_fraction_map",neutrino_energy_fraction_map);

  TFile *f_neutrino_energy_map = TFile::Open("/eos/cms/store/group/phys_heavyions/cbennett/maps/neutrino_energy_map.root");
  TH2D *neutrino_energy_map;
  TH1D *neutrino_energy_map_proj;
  f_neutrino_energy_map->GetObject("neutrino_energy_map",neutrino_energy_map);

  TFile *f_neutrino_tag_fraction = TFile::Open("/eos/cms/store/group/phys_heavyions/cbennett/maps/neutrino_tag_fraction.root");
  TH1D *neutrino_tag_fraction;
  f_neutrino_tag_fraction->GetObject("neutrino_tag_fraction",neutrino_tag_fraction);
  
  //f_neutrino_energy_fraction_map->Close();

  cout << "map entries = " << neutrino_energy_fraction_map->GetEntries() << endl;

  TF1 *fxn_JES_Corr = new TF1("fxn_JES_Corr","[0] + [1]*x",80,500);
  fxn_JES_Corr->SetParameter(0,0.907383);
  fxn_JES_Corr->SetParameter(1,0.000114088);

  // event loop
  int evi_frac = 0;
  for(int evi = 0; evi < NEvents ; evi++){
    
    if(evi==0) cout << "Processing events..." << endl;
    if(onlyEvenEvents && evi % 2 == 1) continue;   // event parity, see PYTHIA_scan(int, int)
    if(onlyOddEvents  && evi % 2 == 0) continue;
    
    em->getEvent(evi);
    if(g_pfTree) g_pfTree->GetEntry(evi);
    loadCaloJetMatchEntry(evi);

    if((100*evi / NEvents) % 5 == 0 && 100*evi / NEvents > evi_frac) cout << "evt frac: " << evi_frac << "%" << endl;
    evi_frac = 100 * evi/NEvents;

    // global event cuts
    //cout << "Applying global event cuts..." << endl;
    if(em->pthat <= pthatcut) continue;
    if(fabs(em->vz) > 15.0) continue;
    if(em->checkEventFilter()) continue;
    //cout << "Event #" << evi << " passed the global cuts!" << endl;
    // apply jet-trigger if activated in config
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
    if(applyMu5Jet30Trigger){
      if(em->HLT_HIL3Mu5_AK4PFJet30_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
    }
    if(applyMu5Jet40Trigger){
      if(em->HLT_HIL3Mu5_AK4PFJet40_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
    }
    if(applyMu5Jet60Trigger){
      if(em->HLT_HIL3Mu5_AK4PFJet60_v1 != 1) continue; // != 1, not == 0: hltanalysis writes -1 for a path not in the menu
    }


    

    double w_reweight_vz = 1.0;
    if(doVzReweight){
      w_reweight_vz = fitFxn_vz->Eval(em->vz);
    }
    

    // pThat cross-section weight, or 1 when doPThatWeight is off (config_PYTHIA.h)
    double w_pthat = 1.0;
    if(doPThatWeight){
      w_pthat = em->weight;
    }

    double w = w_pthat * w_reweight_vz;

	
    // One flag per gen particle (indexed by the running gen-muon count, which is
    // never larger): matchFlag for the reco-jet loop, matchFlagGen for the
    // gen-jet loop. Until 2026-10-04 both loops shared one 10-slot array that was
    // never reset between them, so a gen muon that had already tagged a reco jet
    // could not tag its gen jet: the gen-jet gen-muon tag fraction of b jets came
    // out ~0.05-1% instead of ~5-10%. Events with more than 10 gen muons also
    // wrote past the end of the array.
    const size_t nGenPart = (!skipGenParticles && em->gpptp) ? em->gpptp->size() : 0;
    std::vector<int> matchFlag(nGenPart, 0), matchFlagGen(nGenPart, 0);
    int matchFlag_nu[10] = {0,0,0,0,0,0,0,0,0,0};

    int matchFlagR[10] = {0,0,0,0,0,0,0,0,0,0};

    bool evtTriggerDecision = false;
    bool evtHasGoodJet = false;
    bool evtHasGoodMuonTaggedJet = false;
    bool evtHasGoodMuonTaggedJetTriggerOn = false;
    
    int triggerDecision_mu5 = em->HLT_HIL3Mu5_NHitQ10_v1;
    int triggerDecision_mu5_Prescl = em->HLT_HIL3Mu5_NHitQ10_v1_Prescl;

    int triggerDecision_mu7 = em->HLT_HIL3Mu7_v1;
    int triggerDecision_mu7_Prescl = em->HLT_HIL3Mu7_v1_Prescl;

    int triggerDecision_mu12 = em->HLT_HIL3Mu12_v1;
    int triggerDecision_mu12_Prescl = em->HLT_HIL3Mu12_v1_Prescl;


    if(fillMu5){
      if(triggerIsOn(triggerDecision_mu5,triggerDecision_mu5_Prescl)) evtTriggerDecision = true;
    }
    else if(fillMu7){
      if(triggerIsOn(triggerDecision_mu7,triggerDecision_mu7_Prescl)) evtTriggerDecision = true;
    }
    else if(fillMu12){
      if(triggerIsOn(triggerDecision_mu12,triggerDecision_mu12_Prescl)) evtTriggerDecision = true;
    }
    else{};

    // RECO MUON LOOP
    double leadingMuonPt = 0.0;
    int loopMuonTrigger = 0;
    if(fillMu5) loopMuonTrigger = triggerDecision_mu5;
    else if(fillMu7) loopMuonTrigger = triggerDecision_mu7;
    else if(fillMu12) loopMuonTrigger = triggerDecision_mu12;
    else loopMuonTrigger = 1;
    double etaCut_Zloop = 2.4;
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

	  if(muPt_k < muPtCut || muPt_k > muPtMaxCut || fabs(muEta_k) > etaCut_Zloop) continue;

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

	  if(em->muCharge->at(m)*em->muCharge->at(k) == -1){

	    h_dimuonMass->Fill(calculateDimuonMass(muPt_m,muEta_m,muPhi_m,muPt_k,muEta_k,muPhi_k),w);

	  }

	  else if(em->muCharge->at(m)*em->muCharge->at(k) == 1){

	    h_dimuonMass_sameSign->Fill(calculateDimuonMass(muPt_m,muEta_m,muPhi_m,muPt_k,muEta_k,muPhi_k),w);

	  }

	}

      }
    }

    
    double leadingRecoJetPt = -1.0;
    double leadingGenJetPt = -1.0;

    double leadingGenJetPt_i = 0.0;
    double leadingGenJetEta_i = 0.0;
    double leadingGenJetPhi_i = 0.0;

    // quick genJet loop to get leadingGenJetPt
    
    for(int j = 0; j < em->ngj ; j++){

      double genJetPt_j = em->genjetpt[j];  // genJetPt
      double genJetEta_j = em->genjeteta[j]; // genJetEta
      double genJetPhi_j = em->genjetphi[j]; // genJetPhi

      if(fabs(genJetEta_j) > etaMax) continue;
	
	
      if(genJetPt_j > leadingGenJetPt_i){

	leadingGenJetPt_i = genJetPt_j;
	  
      }	

    }
    
    // pthat filter cut
    if(doGenJetPthatFilter){
      if(!passesLeadingGenJetPthatFilter(leadingGenJetPt_i,em->pthat)) continue;
    }

    // quick recoJet loop to get leadingRecoJetPt
    double leadingRecoJetPt_i = 0.0;
    double leadingRecoJetEta_i = 0.0;
    double leadingRecoJetPhi_i = 0.0;
    int leadingRecoJetFlavor_i = -100;

    // find leadingRecoJet
    for(int j = 0; j < em->njet ; j++){

      if(failsCaloJetMatch(j)) continue;

      JEC.SetJetPT(em->rawpt[j]);
      JEC.SetJetEta(em->jeteta[j]);
      JEC.SetJetPhi(em->jetphi[j]);
      
      double testJetPt_j = useManualJEC ? JEC.GetCorrectedPT() : em->jetpt[j];
      double testJetEta_j = em->jeteta[j];
      double testJetPhi_j = em->jetphi[j];
      int testJetFlavor_j = em->matchedPartonFlavor[j];

      if(fabs(testJetEta_j) > etaMax) continue;
      
      if(testJetPt_j > leadingRecoJetPt_i){
	leadingRecoJetPt_i = testJetPt_j;
	leadingRecoJetFlavor_i = testJetFlavor_j;
      }

    }

    bool leadingXjetDump = false;
    double xDumpPthatScalar = 1.0;

    if(doLeadingXjetDumpFilter){
      for(int j = 0; j < em->njet ; j++){

	if(failsCaloJetMatch(j)) continue;

	JEC.SetJetPT(em->rawpt[j]);
	JEC.SetJetEta(em->jeteta[j]);
	JEC.SetJetPhi(em->jetphi[j]);
      
	double testJetPt_j = useManualJEC ? JEC.GetCorrectedPT() : em->jetpt[j];
	double testJetEta_j = em->jeteta[j];
	double testJetPhi_j = em->jetphi[j];
	int testJetFlavor_j = em->matchedPartonFlavor[j];

	if(fabs(testJetEta_j) > etaMax) continue;
      
	if(testJetPt_j > leadingRecoJetPt_i){
	  leadingRecoJetPt_i = testJetPt_j;
	  leadingRecoJetFlavor_i = testJetFlavor_j;
	}

      }

    
    
      // dump event if flavor==x && pT > pThat
      if(leadingRecoJetFlavor_i == 0 && leadingRecoJetPt_i > xDumpPthatScalar * em->pthat){
	leadingXjetDump = true;
	continue; // dump event
      }
    }
    // reweight if we didn't dump the event.


    

    

    

    //double xDump_reweight_subFactor = h_xDump->GetBinContent(h_xDump->FindBin(leadingGenJetPt_i));
    double xDump_reweight_subFactor = 0.0; // ignore xDump reweight for now
    double xDump_reweight_factor = 1. / (1. - xDump_reweight_subFactor);

    //cout << "xDump_reweight_factor = " << xDump_reweight_factor << endl;

    if(doXdumpReweight){
      w = w * xDump_reweight_factor ;
    }


    // RECO JET LOOP
    for(int i = 0; i < em->njet ; i++){

      // calo-match jet ID, ahead of every reco-jet histogram and the muon tag
      if(failsCaloJetMatch(i)) continue;

      // JET VARIABLES
		
      JEC.SetJetPT(em->rawpt[i]);
      JEC.SetJetEta(em->jeteta[i]);
      JEC.SetJetPhi(em->jetphi[i]);

      // manual JEC on rawpt (AK4Calo or AK4PF, matching the collection), or the
      // forest jtpt (config_PYTHIA.h: useManualJEC)
      double recoJetPt_i = useManualJEC ? JEC.GetCorrectedPT() : em->jetpt[i];
      double recoJetPt_JERSmear_i = recoJetPt_i;
      double recoJetPt_JEUShiftUp_i = recoJetPt_i;
      double recoJetPt_JEUShiftDown_i = recoJetPt_i;
      double recoJetEta_i = em->jeteta[i]; // recoJetEta
      double recoJetPhi_i = em->jetphi[i]; // recoJetPhi

      // multi-sigma axis-smearing scan: one standard-normal offset per jet, from
      // its own generator so the existing random sequence (JER smear) is unchanged
      const double axisSmearUnitEta_i = doAxisSmearScan ? axisSmearRandom.Gaus(0.,1.) : 0.;
      const double axisSmearUnitPhi_i = doAxisSmearScan ? axisSmearRandom.Gaus(0.,1.) : 0.;

      // experimental jet-axis smearing
      double val_etaSmear = randomGenerator->Gaus(mu_eta,sigma_eta);
      double val_phiSmear = randomGenerator->Gaus(mu_phi,sigma_phi);
      double recoJetEtaSmear_i = recoJetEta_i + val_etaSmear;
      double recoJetPhiSmear_i = recoJetPhi_i + val_phiSmear;
      if(doJetAxisSmearing){
	recoJetEta_i = recoJetEtaSmear_i;
	recoJetPhi_i = recoJetPhiSmear_i;
      }

      
      double jetTrkMax_i = em->jetTrkMax[i];
      double nuPtShift_i = 0.0;

      double matchedGenJetPt_i = -999.0;
      double matchedGenJetEta_i = -999.0;
      double matchedGenJetPhi_i = -999.0;

      double recoJetRecoMuonPtRel_i = -999.0;
      double genJetGenMuonPtRel_i = -999.0;
      
      double w_jetPt = 1.0;
      
      JEU.SetJetPT(recoJetPt_i);
      JEU.SetJetEta(recoJetEta_i);
      JEU.SetJetPhi(recoJetPhi_i);
      computeJetPtVariants(recoJetPt_i, JEU, randomGenerator, JER_fxn,
                            recoJetPt_JEUShiftUp_i, recoJetPt_JEUShiftDown_i, recoJetPt_JERSmear_i);

      double jetPtArray[NTemplateIndices] = {recoJetPt_i,recoJetPt_JERSmear_i,recoJetPt_JEUShiftUp_i,recoJetPt_JEUShiftDown_i};


      if(doJetTrkMaxFilter){
	if(!passesJetTrkMaxFilter(jetTrkMax_i,recoJetPt_i)) continue;
      }

      if(doEtaPhiMask){
	if(etaPhiMask(recoJetEta_i,recoJetPhi_i)) continue;
      }

      // if(doRemoveHYDJETjet){
      // 	if(remove_HYDJET_jet(em->pthat, recoJetPt_i)) continue;
      // }

      if(doJESCorrection){
	recoJetPt_i = recoJetPt_i * fxn_JES_Corr->Eval(recoJetPt_i);
      }


      // in-jet muon variables
      double muPtRel_i = -1.0;
      double muPt_i = -1.0;
      double muEta_i = -99.0;
      double muPhi_i = -99.0;
      double muJetDr_i = -1.0;
      int muIdx_i = -1;   // index of the tagging muon (muonIP3D.h maps)

      // in-jet neutrino variables
      double nuPt_i = 0.0;
      double nuEta_i = -99.0;
      double nuPhi_i = -99.0;

      bool hasGenJetMatch = false;
      
      if(TMath::Abs(recoJetEta_i) > etaMax || recoJetPt_i < jetPtCut) continue;
		
      int jetPtIndex = getJetPtBin(recoJetPt_i);
      int jetPtSmearIndex = getJetPtBin(recoJetPt_JERSmear_i);
      int matchedGenJetPtIndex = 0;

      if(recoJetPt_i > leadingRecoJetPt) leadingRecoJetPt = recoJetPt_i;

      // Calo jets have no flavour branches of their own; both come from the
      // matched PF jet (caloJetFlavor, caloJetBHadronNumber).
      int partonFlavor  = useCaloJetsOverride ? caloJetFlavor(i, em) : (int) em->partonFlavor[i];
      int jetFlavorInt  = partonFlavor;
      int bHadronNumber = useCaloJetsOverride ? caloJetBHadronNumber(i, em) : em->bHadronNumber[i];

      if(fabs(jetFlavorInt) == 5 && bHadronNumber == 2) jetFlavorInt = 17; // 17 = bJet from gluon-splitting
  

      int genMuIndex = -1;
      int genNuIndex = -1;
      bool hasInclGenMuonTag = false;
      bool hasMatchedGenMuonTag = false;
      bool hasGenNeutrinoTag = false;

      bool hasInclRecoMuonTag = false;
      bool hasMatchedRecoMuonTag = false;

      double dR_recoGen_min = 100.0;
      double dPt_recoGen_min = 100.0;
      double dR_min;

      // look for a genJet match

      for(int j = 0; j < em->ngj ; j++){

	if(recoJetPt_i < jetPtCut) continue;	

	double genJetPt_j = em->genjetpt[j];  // genJetPt
	double genJetEta_j = em->genjeteta[j]; // genJetEta
	double genJetPhi_j = em->genjetphi[j]; // genJetPhi

	double dR_j = getDr(genJetEta_j,genJetPhi_j,recoJetEta_i,recoJetPhi_i);
	double dPt_j = recoJetPt_i/genJetPt_j;

		
	if(dR_j < dR_recoGen_min){

	  
	  dR_recoGen_min = dR_j;
	  dPt_recoGen_min = dPt_j;

	  if(dR_recoGen_min < epsilon_mm){
	    hasGenJetMatch = true;
	    matchedGenJetPt_i = genJetPt_j;
	    matchedGenJetEta_i = genJetEta_j;
	    matchedGenJetPhi_i = genJetPhi_j;
	  }

	}	

      }

      if(hasGenJetMatch){

	matchedGenJetPtIndex = getJetPtBin(matchedGenJetPt_i);

	h_recoGenDr_flavor[0]->Fill(dR_recoGen_min,jetFlavorInt,w);
	if(jetPtIndex > 0) h_recoGenDr_flavor[jetPtIndex]->Fill(dR_recoGen_min,jetFlavorInt,w);
	h_recoGenDpt_flavor[0]->Fill(dPt_recoGen_min,jetFlavorInt,w);
	if(jetPtIndex > 0) h_recoGenDpt_flavor[jetPtIndex]->Fill(dPt_recoGen_min,jetFlavorInt,w);
	

      }

      if(doRemoveHYDJETjet && hasGenJetMatch){
	if(remove_HYDJET_jet(em->pthat, matchedGenJetPt_i)) continue;
      }


      if(!skipGenParticles){
	// look for a genNeutrino match
	for(int j = 0; j < em->gpptp->size(); j++){

	  if(TMath::Abs(em->gppdgIDp->at(j)) != 12 && TMath::Abs(em->gppdgIDp->at(j)) != 14 && TMath::Abs(em->gppdgIDp->at(j)) != 16 && TMath::Abs(em->gppdgIDp->at(j)) != 18) continue;

	  genNuIndex++;

	  if(matchFlag_nu[genNuIndex] == 1) continue; // skip if neutrino has been matched to a jet already

	  double genNeutrinoPt_j = em->gpptp->at(j);
	  double genNeutrinoEta_j = em->gpetap->at(j);
	  double genNeutrinoPhi_j = em->gpphip->at(j);
	  
	  if(genNeutrinoPt_j < nuPtCut || genNeutrinoPt_j > nuPtMaxCut || fabs(genNeutrinoEta_j) > 2.0) continue;  

	  if(getDr(genNeutrinoEta_j,genNeutrinoPhi_j,recoJetEta_i,recoJetPhi_i) < deltaRCut){

	    matchFlag_nu[genNuIndex] = 1;
	    hasGenNeutrinoTag = true;
	    nuPt_i = genNeutrinoPt_j;
	    nuEta_i = genNeutrinoEta_j;
	    nuPhi_i = genNeutrinoPhi_j;

	  } 

	} // end gen neutrino loop

	// NEUTRINO DIRECT ENERGY ADDITION CORRECTION 
	if(doNeutrinoEnergyAddition){
	  if(hasGenNeutrinoTag){
	    //cout << "old pT = " << recoJetPt_i << endl;
	    recoJetPt_i += nuPt_i; // add neutrino energy directly
	    //cout << "new pT = " << recoJetPt_i << endl;
	  }
	}

	// // OLGAS SUGGESTED METHOD
	double skipInclNeutrinoEnergySubtraction_diceRoll = 0.0;
	double smear_InclNeutrinoEnergySubtraction = 0.0;
	if(doInclNeutrinoEnergySubtraction){
	  skipInclNeutrinoEnergySubtraction_diceRoll = randomGenerator->Rndm(); // roll the dice to see if we alter the energy or not
	  if(skipInclNeutrinoEnergySubtraction_diceRoll > neutrino_tag_fraction->GetBinContent(neutrino_tag_fraction->FindBin(recoJetPt_i))) continue;
	  neutrino_energy_fraction_map_proj = (TH1D*) neutrino_energy_fraction_map->ProjectionX("neutrino_energy_fraction_map_proj", neutrino_energy_fraction_map->GetYaxis()->FindBin(recoJetPt_i),neutrino_energy_fraction_map->GetYaxis()->FindBin(recoJetPt_i)+1);
	  smear_InclNeutrinoEnergySubtraction = recoJetPt_i * neutrino_energy_fraction_map_proj->GetRandom();
	  //cout << "pT-pre-smear = " << recoJetPt_i << endl;
	  recoJetPt_i -= smear_InclNeutrinoEnergySubtraction;
	  //cout << "pT-post-nu-smear = " << recoJetPt_i << endl;
	  
	}
	
	// look for a genMuon match
	for(int j = 0; j < em->gpptp->size(); j++){
                        
	  bool isMatchedGenMuon = false;

	  if(TMath::Abs(em->gppdgIDp->at(j)) != 13) continue;

	  genMuIndex++;

	  if(matchFlag[genMuIndex] == 1) continue; // skip if muon has been matched to a jet already

	  if(isWDecayMuon(em->gpptp->at(j),recoJetPt_i)) continue; // skip if "WDecay" muon (has majority of jet pt)
		
	  double genMuonPt_j = em->gpptp->at(j);
	  double genMuonPt_matched_j = -1.0;
	  double genMuonEta_j = em->gpetap->at(j);
	  double genMuonEta_matched_j = -1.0;
	  double genMuonPhi_j = em->gpphip->at(j);
	  double genMuonPhi_matched_j = -1.0;
	  double genMuonPtRel_j = -999.0;
	  double genMuonPtRel_matched_j = -999.0;


	  if(genMuonPt_j < muPtCut || genMuonPt_j > muPtMaxCut || fabs(genMuonEta_j) > 2.0) continue;                        

	  for(int l = 0; l < em->nMu; l++){

	    if(em->muPt->at(l) < muPtCut || fabs(em->muEta->at(l)) > 2.0) continue;
	 
	    if(fillMu12){
	      if(!isQualityMuon_tight(em->muChi2NDF->at(l),
				      em->muInnerD0->at(l),
				      em->muInnerDz->at(l),
				      em->muMuonHits->at(l),
				      em->muPixelHits->at(l),
				      em->muIsGlobal->at(l),
				      em->muIsPF->at(l),
				      em->muStations->at(l),
				      em->muTrkLayers->at(l))) continue; // skip if muon doesnt pass quality cuts
	    }

	    else if(fillMu5 || fillMu7){
	      if(!isQualityMuon_hybridSoft(em->muChi2NDF->at(l),
					   em->muInnerD0->at(l),
					   em->muInnerDz->at(l),
					   em->muPixelHits->at(l),
					   em->muIsTracker->at(l),
					   em->muIsGlobal->at(l),
					   em->muTrkLayers->at(l))) continue; // skip if muon doesnt pass quality cuts
	    }
	    else{};


	    if(isWDecayMuon(em->muPt->at(l),recoJetPt_i)) continue; // skip if "WDecay" muon (has majority of jet pt)	
			
	    double recoMuonPt_l = em->muPt->at(l);
	    double recoMuonEta_l = em->muEta->at(l);
	    double recoMuonPhi_l = em->muPhi->at(l);

	    if(getDr(genMuonEta_j,genMuonPhi_j,recoMuonEta_l,recoMuonPhi_l) < epsilon){
				
	      isMatchedGenMuon = true;
	      genMuonPt_matched_j = recoMuonPt_l;
	      genMuonEta_matched_j = recoMuonEta_l;
	      genMuonPhi_matched_j = recoMuonPhi_l;
			
	    }

	  }

	  if(getDr(genMuonEta_j,genMuonPhi_j,recoJetEta_i,recoJetPhi_i) < deltaRCut){
				
	    matchFlag[genMuIndex] = 1;
	    hasInclGenMuonTag = true;
	    
	    if(isMatchedGenMuon){
	      hasMatchedGenMuonTag = true;
	      if(hasGenJetMatch){
		recoJetRecoMuonPtRel_i = getPtRel(genMuonPt_matched_j,genMuonEta_matched_j,genMuonPhi_matched_j,recoJetPt_i,recoJetEta_i,recoJetPhi_i);
		genJetGenMuonPtRel_i   = getPtRel(genMuonPt_j,genMuonEta_j,genMuonPhi_j,matchedGenJetPt_i,matchedGenJetEta_i,matchedGenJetPhi_i);
	      }
	    }
	    

	  } 

	} // end genMuon loop
      }

	

      // look for recoMuon match		
		
      for(int m = 0; m < em->nMu; m++){

	if(!passesRecoMuonCuts(em, m, matchFlagR)) continue;

	if(doBJetEnergyShift){
	  recoJetPt_i = recoJetPt_i * (1.0 / fitFxn_PYTHIA_JESb->Eval(recoJetPt_i));
	}
	
	double skipDoBJetNeutrinoEnergyShift_diceRoll = 0.0;
	if(doBJetNeutrinoEnergyShift){
          skipDoBJetNeutrinoEnergyShift_diceRoll = randomGenerator->Rndm(); // roll the dice to see if we alter the energy or not
          //cout << "dice roll = " << skipDoBJetNeutrinoEnergyShift_diceRoll << " | " << neutrino_tag_fraction->GetBinContent(neutrino_tag_fraction->FindBin(recoJetPt_i)) << endl;

	  if(skipDoBJetNeutrinoEnergyShift_diceRoll > neutrino_tag_fraction->GetBinContent(neutrino_tag_fraction->FindBin(recoJetPt_i))) continue;

	  neutrino_energy_map_proj = (TH1D*) neutrino_energy_map->ProjectionX("neutrino_energy_map_proj", neutrino_energy_map->GetYaxis()->FindBin(recoJetPt_i),neutrino_energy_map->GetYaxis()->FindBin(recoJetPt_i)+1);
          nuPtShift_i = neutrino_energy_map_proj->GetRandom();
          //cout << "pT-nu = " << nuPtShift_i << endl;
          //cout << "pT-nu-smear = " << recoJetPt_i * nuPtShift_i << endl;
          recoJetPt_i = recoJetPt_i + nuPtShift_i;
          //cout << "pT-post-nu-smear = " << recoJetPt_i << endl;
	}
	
	
	if(doWDecayFilter && isWDecayMuon(em->muPt->at(m),recoJetPt_i)) continue;

	bool isMatchedRecoMuon = findGenMuonMatch(em, em->muEta->at(m), em->muPhi->at(m),
	                                           muPtCut, muPtMaxCut, trkEtaMax);
	// match to recoJets
	if(getDr(em->muEta->at(m),em->muPhi->at(m),recoJetEta_i,recoJetPhi_i) < epsilon_mm){

	  matchFlagR[m] = 1;
				
	  hasInclRecoMuonTag = true;

	  muPtRel_i = getPtRel(em->muPt->at(m),em->muEta->at(m),em->muPhi->at(m),recoJetPt_i,recoJetEta_i,recoJetPhi_i);
	  muPt_i = em->muPt->at(m);
	  muEta_i = em->muEta->at(m);
	  muPhi_i = em->muPhi->at(m);
	  muJetDr_i = getDr(em->muEta->at(m),em->muPhi->at(m),recoJetEta_i,recoJetPhi_i);
	  muIdx_i = m;
	  
	  if(isMatchedRecoMuon) hasMatchedRecoMuonTag = true;

	}
						


      }

      double w_jet = w;
      if(doJetPtReweight){
	if(hasInclRecoMuonTag && evtTriggerDecision) w_jet = w_pthat * w_reweight_vz * fitFxn_jetPt->Eval(recoJetPt_i);
      }

      if(doDRReweight){
	if(hasInclRecoMuonTag && evtTriggerDecision) w_jet = w_pthat * w_reweight_vz * fitFxn_jetPt->Eval(recoJetPt_i) * fitFxn_dR->Eval(muJetDr_i);
      }

      if(doHadronPtRelReweight){
	if(hasInclRecoMuonTag && evtTriggerDecision) w_jet = w_pthat * w_reweight_vz * fitFxn_jetPt->Eval(recoJetPt_i) * fitFxn_hadronPtRel->Eval(muPtRel_i);
      }

      if(applyMu12TriggerEfficiencyCorrection){
	if(hasInclRecoMuonTag && evtTriggerDecision) w_jet = w_pthat * w_reweight_vz / fitFxn_PYTHIA_HLT->Eval(muPt_i);
      }
      
      // muon pTrel spectrum of the muon-tagged jets reweighted to the pp data
      if(doPtRelReweightToData){
	if(hasInclRecoMuonTag && evtTriggerDecision) w_jet *= muPtRelReweightPP(muPtRel_i, recoJetPt_i);
      }

      double w_muptrel = w_jet;
      if(doMuPtRelReweight){
	if(hasInclRecoMuonTag && evtTriggerDecision && jetPtIndex > 0){

	  if(jetPtIndex == 1) w_muptrel = w_jet * fitFxn_muptrel_C0J1->Eval(muPtRel_i);
	  else if(jetPtIndex == 2) w_muptrel = w_jet * fitFxn_muptrel_C0J2->Eval(muPtRel_i);
	  else if(jetPtIndex == 3) w_muptrel = w_jet * fitFxn_muptrel_C0J3->Eval(muPtRel_i);
	  else if(jetPtIndex == 4) w_muptrel = w_jet * fitFxn_muptrel_C0J4->Eval(muPtRel_i);
	  else if(jetPtIndex == 5) w_muptrel = w_jet * fitFxn_muptrel_C0J5->Eval(muPtRel_i);
	  else if(jetPtIndex == 6) w_muptrel = w_jet * fitFxn_muptrel_C0J6->Eval(muPtRel_i);
	  else{};
	  
	  // if(jetPtIndex == 1) w_muptrel = w_jet * fitFxn_muptrel_C1J1->Eval(muPtRel_i);
	  // else if(jetPtIndex == 2) w_muptrel = w_jet * fitFxn_muptrel_C1J2->Eval(muPtRel_i);
	  // else if(jetPtIndex == 3) w_muptrel = w_jet * fitFxn_muptrel_C1J3->Eval(muPtRel_i);
	  // else if(jetPtIndex == 4) w_muptrel = w_jet * fitFxn_muptrel_C1J4->Eval(muPtRel_i);
	  // else if(jetPtIndex == 5) w_muptrel = w_jet * fitFxn_muptrel_C1J5->Eval(muPtRel_i);
	  // else if(jetPtIndex == 6) w_muptrel = w_jet * fitFxn_muptrel_C1J6->Eval(muPtRel_i);
	  // else{};

	  // if(jetPtIndex == 1) w_muptrel = w_jet * fitFxn_muptrel_C2J1->Eval(muPtRel_i);
	  // else if(jetPtIndex == 2) w_muptrel = w_jet * fitFxn_muptrel_C2J2->Eval(muPtRel_i);
	  // else if(jetPtIndex == 3) w_muptrel = w_jet * fitFxn_muptrel_C2J3->Eval(muPtRel_i);
	  // else if(jetPtIndex == 4) w_muptrel = w_jet * fitFxn_muptrel_C2J4->Eval(muPtRel_i);
	  // else if(jetPtIndex == 5) w_muptrel = w_jet * fitFxn_muptrel_C2J5->Eval(muPtRel_i);
	  // else if(jetPtIndex == 6) w_muptrel = w_jet * fitFxn_muptrel_C2J6->Eval(muPtRel_i);
	  // else{};

	}
      }

      if(hasMatchedGenMuonTag && hasGenJetMatch){
	h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[0][0]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[0][0]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	// fill by flavor
	if(fabs(jetFlavorInt) == 5 || jetFlavorInt == 17){
	  h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[0][1]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	  h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[0][1]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	}
	else if(fabs(jetFlavorInt) == 4){
	  h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[0][2]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	  h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[0][2]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	}
	else if(fabs(jetFlavorInt) == 3){
	  h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[0][3]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	  h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[0][3]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	}
	else if(fabs(jetFlavorInt) == 1 || fabs(jetFlavorInt) == 2){
	  h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[0][4]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	  h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[0][4]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	}
	else if(jetFlavorInt == 21){
	  h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[0][5]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	  h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[0][5]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	}
	else if(jetFlavorInt == 0){
	  h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[0][6]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	  h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[0][6]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	}
	else{};
	
	if(jetPtIndex > 0){
	  h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[jetPtIndex][0]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	  h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[jetPtIndex][0]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);

	  // fill by flavor
	  if(fabs(jetFlavorInt) == 5 || jetFlavorInt == 17){
	    h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[jetPtIndex][1]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	    h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[jetPtIndex][1]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	  }
	  else if(fabs(jetFlavorInt) == 4){
	    h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[jetPtIndex][2]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	    h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[jetPtIndex][2]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	  }
	  else if(fabs(jetFlavorInt) == 3){
	    h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[jetPtIndex][3]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	    h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[jetPtIndex][3]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	  }
	  else if(fabs(jetFlavorInt) == 1 || fabs(jetFlavorInt) == 2){
	    h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[jetPtIndex][4]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	    h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[jetPtIndex][4]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	  }
	  else if(jetFlavorInt == 21){
	    h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[jetPtIndex][5]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	    h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[jetPtIndex][5]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	  }
	  else if(jetFlavorInt == 0){
	    h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[jetPtIndex][6]->Fill(genJetGenMuonPtRel_i,recoJetRecoMuonPtRel_i,w_jet);
	    h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[jetPtIndex][6]->Fill(recoJetRecoMuonPtRel_i/genJetGenMuonPtRel_i,genJetGenMuonPtRel_i,w_jet);
	  }
	  else{};

	  
	}
      }

      // Fill the jet histograms
      evtHasGoodJet = true;
      h_inclRecoJetPt_flavor->Fill(recoJetPt_i,jetFlavorInt,w_jet);
      for(int t = 0; t < NTemplateIndices; t++) h_inclRecoJetPt_flavor_var[t]->Fill(jetPtArray[t],jetFlavorInt,w_jet);
      h_inclRecoJetEta_flavor->Fill(recoJetEta_i,jetFlavorInt,w_jet);
      h_inclRecoJetPhi_flavor->Fill(recoJetPhi_i,jetFlavorInt,w_jet);
      h_inclRecoJetPt_inclRecoJetEta->Fill(recoJetPt_i,recoJetEta_i,w_jet);
      h_inclRecoJetPt_inclRecoJetPhi->Fill(recoJetPt_i,recoJetPhi_i,w_jet);
      h_inclRecoJetEta_inclRecoJetPhi[0]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);
      if(jetPtIndex > 0) h_inclRecoJetEta_inclRecoJetPhi[jetPtIndex]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);

      
		
      // FACTORIZATION CONFIG #1

      if(hasInclGenMuonTag){
		
	h_inclRecoJetPt_inclGenMuonTag_flavor->Fill(recoJetPt_i,jetFlavorInt,w_jet);
	h_inclRecoJetEta_inclGenMuonTag_flavor->Fill(recoJetEta_i,jetFlavorInt,w_jet);
	h_inclRecoJetPhi_inclGenMuonTag_flavor->Fill(recoJetPhi_i,jetFlavorInt,w_jet);
	h_inclRecoJetPt_inclRecoJetEta_inclGenMuonTag->Fill(recoJetPt_i,recoJetEta_i,w_jet);
	h_inclRecoJetPt_inclRecoJetPhi_inclGenMuonTag->Fill(recoJetPt_i,recoJetPhi_i,w_jet);
	h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag[0]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);
	if(jetPtIndex > 0) h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag[jetPtIndex]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);

	if(hasGenNeutrinoTag){
	  h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_flavor->Fill(recoJetPt_i,jetFlavorInt,w_jet);
	  h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_genNeutrinoPt->Fill(recoJetPt_i,nuPt_i,w_jet);
	}

      } 

      if(hasInclRecoMuonTag){

	evtHasGoodMuonTaggedJet = true;

	h_inclRecoJetPt_inclRecoMuonTag_flavor->Fill(recoJetPt_i,jetFlavorInt,w_jet);
	for(int t = 0; t < NTemplateIndices; t++) h_inclRecoJetPt_inclRecoMuonTag_flavor_var[t]->Fill(jetPtArray[t],jetFlavorInt,w_jet);
	h_inclRecoJetEta_inclRecoMuonTag_flavor->Fill(recoJetEta_i,jetFlavorInt,w_jet);
	h_inclRecoJetPhi_inclRecoMuonTag_flavor->Fill(recoJetPhi_i,jetFlavorInt,w_jet);
	h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag->Fill(recoJetPt_i,recoJetEta_i,w_jet);
	h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag->Fill(recoJetPt_i,recoJetPhi_i,w_jet);
	h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[0]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);
	if(jetPtIndex > 0) h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[jetPtIndex]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);

	if(hasGenNeutrinoTag){
	  h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_flavor->Fill(recoJetPt_i,jetFlavorInt,w_jet);
	  h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_genNeutrinoPt->Fill(recoJetPt_i,nuPt_i,w_jet);
	}
	
	
	if(evtTriggerDecision){

	  evtHasGoodMuonTaggedJetTriggerOn = true;
	  
	  h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor->Fill(recoJetPt_i,jetFlavorInt,w_jet);
	  h_inclRecoJetEta_inclRecoMuonTag_triggerOn_flavor->Fill(recoJetEta_i,jetFlavorInt,w_jet);
	  h_inclRecoJetPhi_inclRecoMuonTag_triggerOn_flavor->Fill(recoJetPhi_i,jetFlavorInt,w_jet);
	  h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn->Fill(recoJetPt_i,recoJetEta_i,w_jet);
	  h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Fill(recoJetPt_i,recoJetPhi_i,w_jet);
	  	  
	  h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[0]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);


	  // axis-smearing scan: same tagging muon, jet axis offset by sigma x the
	  // per-jet unit draw; ptRel does not depend on the jet pT scale
	  if(doAxisSmearScan){
	    const int fiS = getFlavorIdx(jetFlavorInt);
	    for(int k = 0; k < NAxisSmear; k++){
	      const double ptRelS = getPtRel(muPt_i, muEta_i, muPhi_i, recoJetPt_i,
	                                     recoJetEta_i + axisSmearSigma[k]*axisSmearUnitEta_i,
	                                     recoJetPhi_i + axisSmearSigma[k]*axisSmearUnitPhi_i);
	      h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_axisSmear[k][kAllJets]->Fill(ptRelS, recoJetPt_i, w_jet);
	      if(fiS > 0) h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_axisSmear[k][fiS]->Fill(ptRelS, recoJetPt_i, w_jet);
	    }
	  }

	  // fill templates
	  // pTrel from the muon-jet dR; pass a modified dR (and dEta) here to propagate a change of the dR distribution
	  const double muPtRelFromDR_i = getPtRelFromDR(muPt_i, muJetDr_i, muEta_i - recoJetEta_i, recoJetEta_i);
	  for(int t = 0; t < NTemplateIndices; t++){
	    h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn[t][kAllJets]->Fill(muPtRel_i,jetPtArray[t],w_jet);
	    if(t == 0) h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn[kAllJets]->Fill(muPtRel_i,muPt_i,jetPtArray[t],w_jet);
	    if(t == 0 && doCSVv2Map) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kAllJets]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet);
	    if(t > 0 && doCSVv2JetVarMaps) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_var[t][kAllJets]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet);
	    if(t < 2 && doCSVv2EvenOdd && evi % 2 == 0) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_even[t][kAllJets]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet);
	    if(t == 0 && doDeepCSVMap) h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn[kAllJets]->Fill(muPtRel_i,jetPtArray[t],em->disc_deepCSV[i],w_jet);
	    if(doPtRelFromDRMaps) h_muptrelFromDR_recoJetPt_inclRecoMuonTag_triggerOn[t][kAllJets]->Fill(muPtRelFromDR_i,jetPtArray[t],w_jet);
	    if(t == 0 && doPtRelFromDRMaps && doCSVv2Map) h_muptrelFromDR_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kAllJets]->Fill(muPtRelFromDR_i,jetPtArray[t],em->disc_csvV2[i],w_jet);
	    if(t == 0 && doSystem8Maps){ const int s8 = s8AwayState(em, i); if(s8 > 0) h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kAllJets]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet); if(s8 > 1) h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kAllJets]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet); }
	    if(t == 0 && doMuonIP3DMaps){ const double lip = muLnIP3D(em, muIdx_i); h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[kAllJets]->Fill(lip,jetPtArray[t],em->disc_csvV2[i],w_jet); h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn[kAllJets]->Fill(muPtRel_i,lip,jetPtArray[t],w_jet); }
	    if(hasMatchedRecoMuonTag) h_muptrel_recoJetPt_matchedRecoMuonTag_triggerOn[t][kAllJets]->Fill(muPtRel_i,jetPtArray[t],w_jet);
	    else h_muptrel_recoJetPt_unmatchedRecoMuonTag_triggerOn[t][kAllJets]->Fill(muPtRel_i,jetPtArray[t],w_jet);
	    h_mupt_recoJetPt_inclRecoMuonTag_triggerOn[t][kAllJets]->Fill(muPt_i,jetPtArray[t],w_jet);
	    h_mueta_recoJetPt_inclRecoMuonTag_triggerOn[t][kAllJets]->Fill(muEta_i,jetPtArray[t],w_jet);
	    h_muphi_recoJetPt_inclRecoMuonTag_triggerOn[t][kAllJets]->Fill(muPhi_i,jetPtArray[t],w_jet);
	    h_muJetDr_recoJetPt[t][kAllJets]->Fill(muJetDr_i,jetPtArray[t],w_jet);

	    int fi = getFlavorIdx(jetFlavorInt);
	    if(fi > 0){
	      h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn[t][fi]->Fill(muPtRel_i,jetPtArray[t],w_jet);
	      if(t == 0) h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn[fi]->Fill(muPtRel_i,muPt_i,jetPtArray[t],w_jet);
	      if(t == 0 && doCSVv2Map) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[fi]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet);
	      if(t > 0 && doCSVv2JetVarMaps) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_var[t][fi]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet);
	      if(t < 2 && doCSVv2EvenOdd && evi % 2 == 0) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_even[t][fi]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet);
	      if(t == 0 && doDeepCSVMap) h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn[fi]->Fill(muPtRel_i,jetPtArray[t],em->disc_deepCSV[i],w_jet);
	      if(doPtRelFromDRMaps) h_muptrelFromDR_recoJetPt_inclRecoMuonTag_triggerOn[t][fi]->Fill(muPtRelFromDR_i,jetPtArray[t],w_jet);
	      if(t == 0 && doPtRelFromDRMaps && doCSVv2Map) h_muptrelFromDR_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[fi]->Fill(muPtRelFromDR_i,jetPtArray[t],em->disc_csvV2[i],w_jet);
	      if(t == 0 && doSystem8Maps){ const int s8 = s8AwayState(em, i); if(s8 > 0) h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[fi]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet); if(s8 > 1) h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[fi]->Fill(muPtRel_i,jetPtArray[t],em->disc_csvV2[i],w_jet); }
	      if(t == 0 && doMuonIP3DMaps){ const double lip = muLnIP3D(em, muIdx_i); h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[fi]->Fill(lip,jetPtArray[t],em->disc_csvV2[i],w_jet); h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn[fi]->Fill(muPtRel_i,lip,jetPtArray[t],w_jet); }
	      if(hasMatchedRecoMuonTag) h_muptrel_recoJetPt_matchedRecoMuonTag_triggerOn[t][fi]->Fill(muPtRel_i,jetPtArray[t],w_jet);
	      else h_muptrel_recoJetPt_unmatchedRecoMuonTag_triggerOn[t][fi]->Fill(muPtRel_i,jetPtArray[t],w_jet);
	      h_mupt_recoJetPt_inclRecoMuonTag_triggerOn[t][fi]->Fill(muPt_i,jetPtArray[t],w_jet);
	      h_mueta_recoJetPt_inclRecoMuonTag_triggerOn[t][fi]->Fill(muEta_i,jetPtArray[t],w_jet);
	      h_muphi_recoJetPt_inclRecoMuonTag_triggerOn[t][fi]->Fill(muPhi_i,jetPtArray[t],w_jet);
	      h_muJetDr_recoJetPt[t][fi]->Fill(muJetDr_i,jetPtArray[t],w_jet);
	    }
	    else{};
	  }

	  
	  if(jetPtIndex > 0) {

	    h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[jetPtIndex]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);

	    if(hasGenJetMatch){
	      //if(jetPtIndex == matchedGenJetPtIndex){
	      if(jetPtSmearIndex == matchedGenJetPtIndex){
		h_muptrel_proper_allJets[0]->Fill(muPtRel_i,w_jet);
		h_muptrel_proper_allJets[jetPtIndex]->Fill(muPtRel_i,w_jet);
	      }
	      //else if(jetPtIndex < matchedGenJetPtIndex){
	      else if(jetPtSmearIndex < matchedGenJetPtIndex){
		h_muptrel_spillFromAbove_allJets[0]->Fill(muPtRel_i,w_jet);
		h_muptrel_spillFromAbove_allJets[jetPtIndex]->Fill(muPtRel_i,w_jet);
	      }
	      //else if(jetPtIndex > matchedGenJetPtIndex){
	      else if(jetPtSmearIndex > matchedGenJetPtIndex){
		h_muptrel_spillFromBelow_allJets[0]->Fill(muPtRel_i,w_jet);
		h_muptrel_spillFromBelow_allJets[jetPtIndex]->Fill(muPtRel_i,w_jet);
	      }
	      else{};
	    }
	    
	  }

	  
	    
	} 

	if(hasMatchedRecoMuonTag){

	  h_inclRecoJetPt_matchedRecoMuonTag_flavor->Fill(recoJetPt_i,jetFlavorInt,w_jet);
	  h_inclRecoJetEta_matchedRecoMuonTag_flavor->Fill(recoJetEta_i,jetFlavorInt,w_jet);
	  h_inclRecoJetPhi_matchedRecoMuonTag_flavor->Fill(recoJetPhi_i,jetFlavorInt,w_jet);
	  h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag->Fill(recoJetPt_i,recoJetEta_i,w_jet);
	  h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag->Fill(recoJetPt_i,recoJetPhi_i,w_jet);

	  h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag[0]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);
	  if(jetPtIndex > 0) h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag[jetPtIndex]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);

	  if(evtTriggerDecision) {

	    h_inclRecoJetPt_matchedRecoMuonTag_triggerOn_flavor->Fill(recoJetPt_i,jetFlavorInt,w_jet);
	    h_inclRecoJetEta_matchedRecoMuonTag_triggerOn_flavor->Fill(recoJetEta_i,jetFlavorInt,w_jet);
	    h_inclRecoJetPhi_matchedRecoMuonTag_triggerOn_flavor->Fill(recoJetPhi_i,jetFlavorInt,w_jet);
	    h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag_triggerOn->Fill(recoJetPt_i,recoJetEta_i,w_jet);
	    h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag_triggerOn->Fill(recoJetPt_i,recoJetPhi_i,w_jet);
	    h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn[0]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);
	    if(jetPtIndex > 0) {
	      h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn[jetPtIndex]->Fill(recoJetEta_i,recoJetPhi_i,w_jet);
	    }

	  }

	}

      }
	
      //}



      //}

    }
    // END recoJet LOOP

    h_vz->Fill(em->vz,w);
    
    // fill reco-based event histograms
    if(evtHasGoodJet && leadingRecoJetPt > 80){


      if(evtHasGoodMuonTaggedJet){

	h_vz_inclRecoMuonTag->Fill(em->vz,w);

	if(evtHasGoodMuonTaggedJetTriggerOn){

	  h_vz_inclRecoMuonTag_triggerOn->Fill(em->vz,w);
	  h_leadingRecoJetPt_inclRecoMuonTag_triggerOn_flavor->Fill(leadingRecoJetPt_i,leadingRecoJetFlavor_i,w);

	}

      }

    }
	
    if(leadingRecoJetPt > 0) h_recoJetPt_pthat->Fill(leadingRecoJetPt,em->pthat,w);

    // Reco-muon flags for the gen-jet loop, separate from the reco-jet loop's
    // matchFlagR for the same reason as matchFlagGen above (until 2026-10-04 the
    // gen-jet reco-muon tag reused matchFlagR as the reco-jet loop left it).
    std::vector<int> matchFlagRGen(em->nMu > 0 ? em->nMu : 1, 0);
    // GEN JET LOOP
    for(int i = 0; i < em->ngj ; i++){

      // JET VARIABLES
      double genJetPt_i = em->genjetpt[i];  // recoJetPt
      double genJetEta_i = em->genjeteta[i]; // recoJetEta
      double genJetPhi_i = em->genjetphi[i]; // recoJetPhi

      double muPtRel_i = -1.0;

      // apply gen-pT smear
      double mu = 1.0;
      double sigma = 0.2;
      double smear = 0.0;

      
      

      
      if(TMath::Abs(genJetEta_i) > etaMax || genJetPt_i < jetPtCut) continue;

      if(genJetPt_i > leadingGenJetPt) leadingGenJetPt = genJetPt_i;

      ////// get flavor from reco match
      bool hasRecoJetMatch = false;
      int recoJetFlavorFlag = 0;
      double minDr = 100.0;
      int jetFlavorInt = 19;
      int bHadronNumber = 0;

      
      for(int k = 0; k < em->njet; k++){
		
	if(failsCaloJetMatch(k)) continue;
	double dr = getDr(em->jeteta[k],em->jetphi[k],genJetEta_i,genJetPhi_i);

	if(dr < minDr){ 

	  minDr = dr;

	  if(minDr < epsilon_mm){

	    recoJetFlavorFlag = k;
	    hasRecoJetMatch = true;
			
	  }	
	}

      }

     
      if(hasRecoJetMatch) {
	jetFlavorInt = useCaloJetsOverride ? caloJetFlavor(recoJetFlavorFlag, em)
	                                   : (int) em->partonFlavor[recoJetFlavorFlag];
	bHadronNumber = useCaloJetsOverride ? caloJetBHadronNumber(recoJetFlavorFlag, em) : em->bHadronNumber[recoJetFlavorFlag];
	if(fabs(jetFlavorInt) == 5 && bHadronNumber == 2) jetFlavorInt = 17;
	//cout << "jetFlavorInt = " << jetFlavorInt << endl;
      }

      if(apply_genJetPt_smear && (fabs(jetFlavorInt) == 5 || fabs(jetFlavorInt) == 17)){
	sigma = 0.663*JER_fxn->Eval(genJetPt_i); // apply a 20% smear
	smear = randomGenerator->Gaus(mu,sigma);
	//cout << "pre-smear-pT = " << genJetPt_i << endl;
	genJetPt_i = genJetPt_i * smear;
	//cout << "post-smear-pT = " << genJetPt_i << endl;
      }

		        
      int jetPtIndex = getJetPtBin(genJetPt_i);

  		

      int genMuIndex = -1;
      bool hasInclGenMuonTag = false;
      bool hasMatchedGenMuonTag = false;

      bool hasInclRecoMuonTag = false;
      bool hasMatchedRecoMuonTag = false;


      if(!skipGenParticles){
	// look for a genMuon match
	for(int j = 0; j < em->gpptp->size(); j++){

                        
	  bool isMatchedGenMuon = false;

	  if(TMath::Abs(em->gppdgIDp->at(j)) != 13) continue;

	  genMuIndex++;

	  if(matchFlagGen[genMuIndex] == 1) continue; // skip if muon has been matched to a jet already

	  if(isWDecayMuon(em->gpptp->at(j),genJetPt_i)) continue; // skip if "WDecay" muon (has majority of jet pt)
		
	  double genMuonPt_j = em->gpptp->at(j);
	  double genMuonPt_matched_j = -1.0;
	  double genMuonEta_j = em->gpetap->at(j);
	  double genMuonEta_matched_j = -1.0;
	  double genMuonPhi_j = em->gpphip->at(j);
	  double genMuonPhi_matched_j = -1.0;

	  if(genMuonPt_j < muPtCut || fabs(genMuonEta_j) > trkEtaMax) continue;                        

	  for(int l = 0; l < em->nMu; l++){

	    if(em->muPt->at(l) < muPtCut || em->muPt->at(l) > muPtMaxCut || fabs(em->muEta->at(l)) > 2.0) continue;
	  
	    if(fillMu12){
	      if(!isQualityMuon_tight(em->muChi2NDF->at(l),
				      em->muInnerD0->at(l),
				      em->muInnerDz->at(l),
				      em->muMuonHits->at(l),
				      em->muPixelHits->at(l),
				      em->muIsGlobal->at(l),
				      em->muIsPF->at(l),
				      em->muStations->at(l),
				      em->muTrkLayers->at(l))) continue; // skip if muon doesnt pass quality cuts
	    }

	    else if(fillMu5 || fillMu7){
	      if(!isQualityMuon_hybridSoft(em->muChi2NDF->at(l),
					   em->muInnerD0->at(l),
					   em->muInnerDz->at(l),
					   em->muPixelHits->at(l),
					   em->muIsTracker->at(l),
					   em->muIsGlobal->at(l),
					   em->muTrkLayers->at(l))) continue; // skip if muon doesnt pass quality cuts
	    }
	    else{};


	    //if(isWDecayMuon(em->muPt->at(l),x)) continue; // skip if "WDecay" muon (has majority of jet pt)	
			

			
	    double recoMuonPt_l = em->muPt->at(l);
	    double recoMuonEta_l = em->muEta->at(l);
	    double recoMuonPhi_l = em->muPhi->at(l);

			

	    if(getDr(genMuonEta_j,genMuonPhi_j,recoMuonEta_l,recoMuonPhi_l) < epsilon){
				
	      isMatchedGenMuon = true;
	      genMuonPt_matched_j = recoMuonPt_l;
	      genMuonEta_matched_j = recoMuonEta_l;
	      genMuonPhi_matched_j = recoMuonPhi_l;
			
	    }

			

	  }

	  if(getDr(genMuonEta_j,genMuonPhi_j,genJetEta_i,genJetPhi_i) < deltaRCut){
				
	    matchFlagGen[genMuIndex] = 1;
	    hasInclGenMuonTag = true;
	    if(isMatchedGenMuon) hasMatchedGenMuonTag = true;
	
	  } 

	} // end genMuon loop
      }

      
	

      // look for recoMuon match		
		
      for(int m = 0; m < em->nMu; m++){

	if(!passesRecoMuonCuts(em, m, matchFlagRGen.data())) continue;

	if(doWDecayFilter && isWDecayMuon(em->muPt->at(m),genJetPt_i)) continue;

	bool isMatchedRecoMuon = findGenMuonMatch(em, em->muEta->at(m), em->muPhi->at(m),
	                                           muPtCut, 9999., 2.0, false);
	// match to recoJets
	if(getDr(em->muEta->at(m),em->muPhi->at(m),genJetEta_i,genJetPhi_i) < epsilon_mm){

	  matchFlagRGen[m] = 1;
				
	  hasInclRecoMuonTag = true;

	  muPtRel_i = getPtRel(em->muPt->at(m),em->muEta->at(m),em->muPhi->at(m),genJetPt_i,genJetEta_i,genJetPhi_i);
				
	  if(isMatchedRecoMuon) hasMatchedRecoMuonTag = true;

	}
						


      }


      
      
      // Fill the jet histograms

      h_inclGenJetPt_flavor->Fill(genJetPt_i,jetFlavorInt,w);



      // FACTORIZATION CONFIG #1

      if(hasInclGenMuonTag){
		
	h_inclGenJetPt_inclGenMuonTag_flavor->Fill(genJetPt_i,jetFlavorInt,w);

      } 

      if(hasInclRecoMuonTag){

	h_inclGenJetPt_inclRecoMuonTag_flavor->Fill(genJetPt_i,jetFlavorInt,w);
			
	if(evtTriggerDecision){
	  h_inclGenJetPt_inclRecoMuonTag_triggerOn_flavor->Fill(genJetPt_i,jetFlavorInt,w);
	  h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor[0]->Fill(muPtRel_i,jetFlavorInt,w);
	  if(jetPtIndex > 0) h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor[jetPtIndex]->Fill(muPtRel_i,jetFlavorInt,w);
	} 

	if(hasMatchedRecoMuonTag){

	  h_inclGenJetPt_matchedRecoMuonTag_flavor->Fill(genJetPt_i,jetFlavorInt,w);

	  if(evtTriggerDecision) h_inclGenJetPt_matchedRecoMuonTag_triggerOn_flavor->Fill(genJetPt_i,jetFlavorInt,w);


	}

      }
	
      //}



      //}

    }
    // END genJet LOOP
	
    if(leadingGenJetPt > 0) h_genJetPt_pthat->Fill(leadingGenJetPt,em->pthat,w);


	

  } // END EVENT LOOP
  if(useCaloJetsOverride) printCaloPFMatchSummary();
  delete f;
  // WRITE
  auto wf = TFile::Open(output,"recreate");

  h_vz->Write();
  h_vz_inclRecoMuonTag->Write();
  h_vz_inclRecoMuonTag_triggerOn->Write();
  
  h_inclRecoJetPt_flavor->Write();
  for(int t = 0; t < NTemplateIndices; t++){
    h_inclRecoJetPt_flavor_var[t]->Write();
    h_inclRecoJetPt_inclRecoMuonTag_flavor_var[t]->Write();
  }
  h_inclRecoJetEta_flavor->Write();
  h_inclRecoJetPhi_flavor->Write();
  h_inclRecoJetPt_inclRecoJetEta->Write();
  h_inclRecoJetPt_inclRecoJetPhi->Write();

  h_inclRecoJetPt_inclGenMuonTag_flavor->Write();
  h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_flavor->Write();
  h_inclRecoJetPt_inclGenMuonTag_genNeutrinoTag_genNeutrinoPt->Write();
  h_inclRecoJetEta_inclGenMuonTag_flavor->Write();
  h_inclRecoJetPhi_inclGenMuonTag_flavor->Write();
  h_inclRecoJetPt_inclRecoJetEta_inclGenMuonTag->Write();
  h_inclRecoJetPt_inclRecoJetPhi_inclGenMuonTag->Write();

  h_inclRecoJetPt_inclRecoMuonTag_flavor->Write();
  h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_flavor->Write();
  h_inclRecoJetPt_inclRecoMuonTag_genNeutrinoTag_genNeutrinoPt->Write();
  h_inclRecoJetEta_inclRecoMuonTag_flavor->Write();
  h_inclRecoJetPhi_inclRecoMuonTag_flavor->Write();
  h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag->Write();
  h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag->Write();

  h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor->Write();
  h_inclRecoJetEta_inclRecoMuonTag_triggerOn_flavor->Write();
  h_inclRecoJetPhi_inclRecoMuonTag_triggerOn_flavor->Write();
  h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn->Write();
  h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn->Write();
  
  h_inclRecoJetPt_matchedRecoMuonTag_flavor->Write();
  h_inclRecoJetEta_matchedRecoMuonTag_flavor->Write();
  h_inclRecoJetPhi_matchedRecoMuonTag_flavor->Write();
  h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag->Write();
  h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag->Write();

  h_inclRecoJetPt_matchedRecoMuonTag_triggerOn_flavor->Write();
  h_inclRecoJetEta_matchedRecoMuonTag_triggerOn_flavor->Write();
  h_inclRecoJetPhi_matchedRecoMuonTag_triggerOn_flavor->Write();
  h_inclRecoJetPt_inclRecoJetEta_matchedRecoMuonTag_triggerOn->Write();
  h_inclRecoJetPt_inclRecoJetPhi_matchedRecoMuonTag_triggerOn->Write();

  h_leadingRecoJetPt_inclRecoMuonTag_triggerOn_flavor->Write();

  h_inclGenJetPt_flavor->Write();
  h_inclGenJetPt_inclGenMuonTag_flavor->Write();
  h_inclGenJetPt_inclRecoMuonTag_flavor->Write();
  h_inclGenJetPt_inclRecoMuonTag_triggerOn_flavor->Write();
  h_inclGenJetPt_matchedRecoMuonTag_flavor->Write();
  h_inclGenJetPt_matchedRecoMuonTag_triggerOn_flavor->Write();

  h_dimuonMass->Write();
  h_dimuonMass_sameSign->Write();
  h_inclMuPt->Write();

  if(doAxisSmearScan){
    h_axisSmearSigma->Write();
    for(int k = 0; k < NAxisSmear; k++) for(int f = 0; f < kNJetFlavors; f++) h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_axisSmear[k][f]->Write();
  }
  for(int t = 0; t < NTemplateIndices; t++) for(int f = 0; f < kNJetFlavors; f++){
    h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Write();
    if(t == 0) h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn[f]->Write();
    if(t == 0 && doCSVv2Map) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f]->Write();
    if(t > 0 && doCSVv2JetVarMaps) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_var[t][f]->Write();
    if(t < 2 && doCSVv2EvenOdd) h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_even[t][f]->Write();
    if(t == 0 && doDeepCSVMap) h_muptrel_recoJetPt_deepCSV_inclRecoMuonTag_triggerOn[f]->Write();
    if(doPtRelFromDRMaps) h_muptrelFromDR_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Write();
    if(t == 0 && doPtRelFromDRMaps && doCSVv2Map) h_muptrelFromDR_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f]->Write();
    if(t == 0 && doSystem8Maps){ h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f]->Write(); h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f]->Write(); }
    if(t == 0 && doMuonIP3DMaps){ h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn[f]->Write(); h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn[f]->Write(); }
    h_muptrel_recoJetPt_matchedRecoMuonTag_triggerOn[t][f]->Write();
    h_muptrel_recoJetPt_unmatchedRecoMuonTag_triggerOn[t][f]->Write();
    h_mupt_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Write();
    h_mueta_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Write();
    h_muphi_recoJetPt_inclRecoMuonTag_triggerOn[t][f]->Write();
    h_muJetDr_recoJetPt[t][f]->Write();
  }
  
  for(int j = 0; j < NJetPtIndices; j++){

    h_inclRecoJetEta_inclRecoJetPhi[j]->Write();
    h_inclRecoJetEta_inclRecoJetPhi_inclGenMuonTag[j]->Write();
    h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag[j]->Write();
    h_inclRecoJetEta_inclRecoJetPhi_inclRecoMuonTag_triggerOn[j]->Write();
    h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag[j]->Write();
    h_inclRecoJetEta_inclRecoJetPhi_matchedRecoMuonTag_triggerOn[j]->Write();
    
    h_muptrelGenJet_inclRecoMuonTag_triggerOn_flavor[j]->Write();

    h_recoGenDr_flavor[j]->Write();
    h_recoGenDpt_flavor[j]->Write();

    for(int k = 0; k < NJetPtIndices; k++){
      h_muptrelGenJetGenMuon_muptrelRecoJetRecoMuon[j][k]->Write();
      h_muptrelRecoJetRecoMuonOverMuptrelGenJetGenMuon_muptrelGenJetGenMuon[j][k]->Write();
    }

    h_muptrel_proper_allJets[j]->Write();
    h_muptrel_spillFromBelow_allJets[j]->Write();
    h_muptrel_spillFromAbove_allJets[j]->Write();

    
  }


  h_recoJetPt_pthat->Write();	
  h_genJetPt_pthat->Write();	


  wf->Close();
  return;
  // END WRITE



}







