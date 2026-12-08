// Jet collection of the b-jet chain, and the scan inputs that depend on it.
//
// Every macro of the chain (b-purity fits, pp spectrum / unfolding /
// corrections, PbPb bJetChain) takes the collection as an argument (default
// "": the BJET_JETCOLL environment variable, else caloJets) and calls
// setJetCollection(), which points the active paths below at that
// collection's scans; the macros name their outputs with collTag().
//   caloJets        akPu4Calo (PbPb) / ak4Calo (pp), manual JEC            [default]
//   caloMatchedPF   akCs4PF / ak4PF with requireCaloJetMatch (a calo jet within
//                   dR < 0.2 of the PF jet), manual JEC. No axis-smeared
//                   template scan exists for it, so the pp templates are
//                   unsmeared (axisSigmaNominal = -1, caloJetBPurityFit_pp.h) and
//                   the PbPb light template is PYTHIA+HYDJET's own
//                   (lightSource = kLightPH, caloJetBPurityFit_PbPb.h).
//                   Caveat, pp: the SingleMuon forest stores calo jets only
//                   above ~35 GeV raw, and a muon-tagged b jet's calo partner
//                   carries ~0.7 of its PF pT, so the calo-matched muon-tagged
//                   PF spectrum is a turn-on up to ~125 GeV (data / PYTHIA shape:
//                   0.18 at 80-85, 0.52 at 95-100, 0.86 at 115-120 GeV).
//                   constructBJetSpectrum_caloJets_pp.C corrects it from the
//                   PYTHIA shape, so pp below 125 GeV is MC-shaped.
// Calling setJetCollection() again with the same collection is a no-op, so a
// driver that sets it and then overrides a macro's output paths keeps them.
// The fit headers (caloJetBPurityFit_pp.h / _PbPb.h) register hooks here for
// their own aliases (dataPath, mcPath, axisSigmaNominal; mcFilePH, lightSource).
#pragma once
#include <vector>
#include <string>
#include <functional>
#include <cstdlib>
#include <cstdio>
#include "TString.h"
#include "TSystem.h"

//   PFJets          ak4PF without the calo match: the pp reference of the
//                   calo-matched PbPb chain (user, 2026-10-06: "use whatever PF is
//                   available"). No current-generation plain-PF pp MC scans exist, so
//                   this MIXES generations, knowingly:
//                     data        pp SingleMuon 2026-10-06, plain PF, manual JEC
//                                 (current generation; replaced the 2026-05-04
//                                 sibling-repo scan on 2026-10-07, which it
//                                 matches to 0.15% in every muon-tagged window)
//                     templates   PYTHIA DiJet pThat-30 2026-02-25 (sibling repo),
//                                 unsmeared; has bGS and the T1-T3 variants
//                     tag freq.   from the plain-PF muon-tagged RESPONSE itself
//                                 (correctMuonTagFrequency_caloJets_pp.C,
//                                 "responseTagOverGen", 2026-10-07). The calo-matched
//                                 scan below (ppTagFreqPath) is kept for comparison
//                                 only: its gen-jet tag histograms count only gen jets
//                                 whose reco jet passes the calo match, so its f
//                                 is far too low at low pT (0.041 vs 0.067 at 80-100
//                                 GeV) and the pp b fraction came out 6.6% not 4%
//                     response    since 2026-11-11 the anaMuTag PYTHIA rescan, even + odd (ppRespFilesPFJets);
//                                 before: plain PF, muon-tagged: the sibling repo's
//                                 2026-02-18 muTaggedJetsNoTrigger PYTHIA response
//                                 (the onlyMuTaggedJets scan, so its plain
//                                 h_matchedRecoJetPt_genJetPt_bJets is muon-tagged
//                                 b only; the muon need not fire the trigger), the
//                                 response calculateBJetsPerZ.cc unfolds with. Was
//                                 the 2026-10-06 calo-matched one until 2026-10-07:
//                                 its reco axis lacks the muon-tagged b jets with no
//                                 calo partner (measureCaloMatchEff.C).
//                     turn-on     none: PF jets fill the spectrum from 30 GeV
//                   PbPb (user, 2026-10-07: "everything PF normal"): plain akCs4PF
//                     data        PbPb SingleMuon 2026-09-24 (manual JEC), WITHOUT
//                                 the mu12 trigger-efficiency correction (user's
//                                 choice: used uncorrected; the missing factor is
//                                 1.14/1.07/1.04/1.02 in 0-10/10-30/30-50/50-80%)
//                     templates   sibling repo 2026-02-12 PYTHIA+HYDJET DiJet/BJet/
//                                 MuJet pThat-30 weightCut scans (nominal C1..C4
//                                 classes, no pThat-15 counterpart: both pThat slots
//                                 open the pThat-30 file), as calculateBJetsPerZ.cc
//                     response    sibling repo 2026-02-18 muTaggedJetsNoTrigger
//                                 PYTHIA+HYDJET response, nominal classes
//                   Not for a final result; rescan when the plain-PF set exists.
enum JetColl { kCaloJets = 0, kCaloMatchedPF = 1, kPFJets = 2 };
JetColl jetColl = kCaloJets;
bool jetCollSet = false;
inline const char* collTag(){ return jetColl == kCaloMatchedPF ? "caloMatchedPF" : jetColl == kPFJets ? "PFJets" : "caloJets"; }
inline const char* collLabel(){ return jetColl == kCaloMatchedPF ? "calo-matched PF jets" : jetColl == kPFJets ? "PF jets" : "calo jets"; }
inline std::vector<std::function<void()>>& jetCollHooks(){ static std::vector<std::function<void()>> v; return v; }

// ---- pp ------------------------------------------------------------------------
const char *ppDataPathCalo =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/"
  "pp_SingleMuon_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_"
  "mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-9-29.root";
const char *ppDataPathCaloMatchedPF =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/"
  "pp_SingleMuon_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_deltaR-40_"
  "mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6.root";
const char *ppDataPath = ppDataPathCalo;
// PYTHIA templates. Calo: the axis-smear scan (2026-10-5), a complete PYTHIA
// scan with the same settings as the 2026-10-4 one (~4% more jobs finished)
// plus the axis-smeared templates <name>_<flavor>Jets_axisSmear<k>, so nominal,
// smeared and JEU/JER templates come from one sample; it is also the smeared-pp
// light of the PbPb fits. caloMatchedPF: the 2026-10-6 scan, no smeared templates.
const char *ppSmearPathCalo =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/"
  "PYTHIA_DiJet_caloJets_PFflavor_PFbHadNum_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_"
  "jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-5.root";
const char *ppMCPathCaloMatchedPF =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/"
  "PYTHIA_DiJet_manualJEC_caloJetMatched_pThat-15_mu12_pTmu-15to999_tight_vzReweight_"
  "jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_genMuTagFix_2026-10-6.root";
const char *ppDataPathPFJets =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/"
  "pp_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6.root";
// pp PF muon-tagged b response (2026-11-11, user): the 2026-11-12 PYTHIA DiJet response rescan
// with the ANALYSIS muon tag (anaMuTag: muon tree, tight ID, W veto, one jet per muon; no trigger
// requirement), even + odd halves summed, histogram h_matchedRecoJetPt_genJetPt_bJets_muTagged
// (b = |flavor| 5, gluon splitting included). BJET_PP_RESP=feb = the earlier sibling 2026-02-18
// muTaggedJetsNoTrigger scan (jet-tree muon, plain h_matchedRecoJetPt_genJetPt_bJets).
// Closure of both: src/unfoldTest/closure_bJets_PF_pp_evenOdd.C.
const char *ppRespDirPFJets = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/";
const std::vector<std::string> ppRespFilesPFJets = {
  "PYTHIA_DiJet_response_manualJEC_anaMuTag_evenEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12.root",
  "PYTHIA_DiJet_response_manualJEC_anaMuTag_oddEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12.root"};
const char *ppRespNamePFJets = "h_matchedRecoJetPt_genJetPt_bJets_muTagged";
const char *ppRespDirPFJetsFeb = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIA/latest/response/";
const std::vector<std::string> ppRespFilesPFJetsFeb = {
  "PYTHIA_DiJet_response_pThat-15_mu12_pTmu-15_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_2026-2-18_muTaggedJetsNoTrigger.root"};
const char *ppRespNamePFJetsFeb = "h_matchedRecoJetPt_genJetPt_bJets";   // the scan is muon-tagged only
inline bool ppRespFeb(){ const char *e = getenv("BJET_PP_RESP"); return e && TString(e) == "feb"; }
// muon-tagged b response histogram in ppRespFiles
const char *ppRespName = "h_matchedRecoJetPt_genJetPt_bJets_muTagged";
const char *ppMCPathPFJets =
  "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIA/latest/"
  "PYTHIA_DiJet_pThat-30_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_2026-2-25.root";
const char *ppSmearPath = ppSmearPathCalo;   // "" when the collection has none
const char *ppMCPath = ppSmearPathCalo;
// gen-jet muon-tag frequency scan (correctMuonTagFrequency_caloJets_pp.C):
// the template scan, except PFJets (above)
const char *ppTagFreqPath = ppSmearPathCalo;
// calculateJetsPerZ.cc's jets-per-Z file of the pp collection (bJetChain's pp
// inclusive side when the pp collection differs from the PbPb one)
const char *ppInclJetsPerZFile = "jetsPerZSpectra_caloJets_coarseMuEff_unfold1iter.root";
// PYTHIA muon-tagged b-jet response scans (unfoldBJetSpectrum_caloJets_pp.C,
// correctMuonTagFrequency_caloJets_pp.C), summed over the listed files. Calo:
// the even and odd halves (PF flavor, 2026-10-01); caloMatchedPF: one scan.
const char *ppRespDirRaa = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/";
const char *ppRespDir = ppRespDirRaa;
const std::vector<std::string> ppRespFilesCalo = {
  "PYTHIA_DiJet_response_caloJets_PFflavor_manualJEC_evenEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-1.root",
  "PYTHIA_DiJet_response_caloJets_PFflavor_manualJEC_oddEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-1.root"};
const std::vector<std::string> ppRespFilesCaloMatchedPF = {
  "PYTHIA_DiJet_response_manualJEC_caloJetMatched_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6.root"};
std::vector<std::string> ppRespFiles = ppRespFilesCalo;

// ---- PbPb ----------------------------------------------------------------------
const char *dataPathPbPbCalo =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/"
  "PbPb_SingleMuon_caloJets_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_"
  "jetTrkMaxFilter_WDecayFilter_2026-10-4_ultraFineCentBins.root";
const char *dataPathPbPbCaloMatchedPF =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/"
  "PbPb_SingleMuon_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_"
  "jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
// 2026-11-04 (user): the 2026-10-26 scan, with the per-muon mu12 trigger weight
// 1/f_fit(pT^mu) on every muon-tagged jet (as the pp scans and the CSVv2 purity
// fits already had); the 2026-9-24 one had none, so the PbPb muon-tagged spectra
// were low by 1.16-1.18 / 1.09 / 1.04 / 1.03 (0-10 ... 50-80%) and the ptRel
// shapes unweighted. Same histograms and axes; above 50 GeV the two differ only
// by the weight (the 10-26 one also books jets from 20 GeV).
// 2026-11-10 (user): BACK to the unweighted 2026-9-24 scan as nominal (the state presented at the 2026-11-02
// high-pT meeting); BJET_PBPB_MU12WEIGHT=1 selects the weighted 2026-10-26 scan (the 2026-11-04 to 11-10 nominal).
const char *dataPathPbPbPFJetsMu12W =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/"
  "PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-26_ultraFineCentBins.root";
const char *dataPathPbPbPFJetsNoW =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/"
  "PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
inline bool pbpbMu12WeightOn(){
  static int v = -1;
  if(v < 0){ const char *e = std::getenv("BJET_PBPB_MU12WEIGHT"); v = (e && TString(e) == "1") ? 1 : 0;
             printf("PbPb b-chain data: %s\n", v ? "2026-10-26 scan WITH the per-muon mu12 trigger weight (BJET_PBPB_MU12WEIGHT=1)" : "2026-9-24 scan, NO mu12 trigger weight (nominal since 2026-11-10)"); }
  return v == 1;
}
const char *dataPathPbPbPFJets = dataPathPbPbPFJetsNoW;   // reset in setJetCollection from pbpbMu12WeightOn()
const char *dataPathPbPb = dataPathPbPbCalo;
// PYTHIA+HYDJET template scans, %s = DiJet, BJet, MuJet; %d = pthatcut (15, 30)
const char *mcDirPHRaa = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/";
const char *mcDirPHPFJets = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/latest/";
const char *mcDirPH = mcDirPHRaa;
const char *mcFilePHCalo =
  "PYTHIAHYDJET_manualJEC_%s_caloJets_PFflavor_PFbHadNum_pThat-%d_mu12_pTmu-15to999_tight_vzReweight_"
  "hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_"
  "genMuTagFix_2026-10-5_ultraFineCentBins.root";
const char *mcFilePHCaloMatchedPF =
  "PYTHIAHYDJET_manualJEC_caloJetMatched_%s_pThat-%d_mu12_pTmu-15to999_tight_vzReweight_"
  "hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_"
  "genMuTagFix_2026-10-6_ultraFineCentBins.root";
// no %d: the pThat-15 and pThat-30 slots both open the pThat-30 scan
const char *mcFilePHPFJets =
  "PYTHIAHYDJET_%s_pThat-30_mu12_pTmu-15_tight_mu12TriggerEfficiencyCorrection_vzReweight_hiBinReweight_hiBinShift-10_"
  "leadingXjetDumpFilter_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_weightCut_2026-2-12.root";
const char *mcFilePH = mcFilePHCalo;
// PYTHIA+HYDJET muon-tagged b-jet response per 5% slice (bJetChain_caloJets_PbPb.C):
// the file, and the histogram name with the slice index. Calo: the muTaggedJets
// response scan (odd events; every b-jet histogram there is muon-tagged);
// caloMatchedPF: the anaMuTag response scan, _muTagged histograms. Both also
// carry h_inclGenJetPt_flavor_C%d and h_inclGenJetPt_inclGenMuonTag_flavor_C%d
// for the muon-tag frequency.
const char *phRespPathCalo =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/"
  "PYTHIAHYDJET_response_DiJet_caloJets_manualJEC_muTaggedJets_oddEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_"
  "hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-2_ultraFineCentBins.root";
const char *phRespPathCaloMatchedPF =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/"
  "PYTHIAHYDJET_response_DiJet_manualJEC_caloJetMatched_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_"
  "hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6_ultraFineCentBins.root";
const char *phRespPathPFJets =
  "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/latest/response/"
  "PYTHIAHYDJET_response_DiJet_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_"
  "leadingXjetDumpFilter_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_weightCut_2026-2-18_muTaggedJetsNoTrigger.root";
const char *phRespPath = phRespPathCalo;
#include "purityVariant.h"   // pbpbRespVariant()
const char *phRespMuTagFmtCalo = "h_matchedRecoJetPt_genJetPt_bJets_C%d";
const char *phRespMuTagFmtCaloMatchedPF = "h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged";
const char *phRespMuTagFmtPFJets = "h_matchedRecoJetPt_genJetPt_bJets_C%d";   // nominal classes; the scan is muon-tagged only
const char *phRespMuTagFmt = phRespMuTagFmtCalo;

// ---- the switch -------------------------------------------------------------------
inline void setJetCollection(const char *name = "")
{
  TString n = name;
  if(n == ""){ const char *e = getenv("BJET_JETCOLL"); n = e ? e : "caloJets"; }
  JetColl c;
  if(n == "caloJets") c = kCaloJets;
  else if(n == "caloMatchedPF") c = kCaloMatchedPF;
  else if(n == "PFJets") c = kPFJets;
  else { printf("ERROR: unknown jet collection '%s' (caloJets, caloMatchedPF, PFJets)\n", n.Data()); gSystem->Exit(1); return; }
  if(jetCollSet && c == jetColl) return;
  jetColl = c; jetCollSet = true;
  const bool pf = jetColl == kCaloMatchedPF, plain = jetColl == kPFJets;
  ppDataPath     = plain ? ppDataPathPFJets : pf ? ppDataPathCaloMatchedPF : ppDataPathCalo;
  ppSmearPath    = (pf || plain) ? "" : ppSmearPathCalo;
  ppMCPath       = plain ? ppMCPathPFJets : pf ? ppMCPathCaloMatchedPF : ppSmearPathCalo;
  ppTagFreqPath  = plain ? ppMCPathCaloMatchedPF : ppMCPath;
  ppRespFiles    = plain ? (ppRespFeb() ? ppRespFilesPFJetsFeb : ppRespFilesPFJets) : pf ? ppRespFilesCaloMatchedPF : ppRespFilesCalo;
  ppRespDir      = plain ? (ppRespFeb() ? ppRespDirPFJetsFeb : ppRespDirPFJets) : ppRespDirRaa;
  ppRespName     = plain ? (ppRespFeb() ? ppRespNamePFJetsFeb : ppRespNamePFJets) : "h_matchedRecoJetPt_genJetPt_bJets_muTagged";
  ppInclJetsPerZFile = plain ? "jetsPerZSpectra_PFJets_coarseMuEff_unfold1iter.root" : pf ? "jetsPerZSpectra_PFJets_caloMatchedPF_coarseMuEff_unfold1iter.root" : "jetsPerZSpectra_caloJets_coarseMuEff_unfold1iter.root";
  if(plain) printf("NOTE: PFJets mixes scan generations (jetCollectionInputs.h): pp October data, February templates, %s response and tag frequency; PbPb September data (no mu12 trigger-efficiency correction), February templates; PbPb response analysis-tag DiJet (BJET_PBPB_RESP=feb = February)\n", ppRespFeb() ? "February (BJET_PP_RESP=feb)" : "2026-11-12 anaMuTag even + odd");
  if(plain) dataPathPbPbPFJets = pbpbMu12WeightOn() ? dataPathPbPbPFJetsMu12W : dataPathPbPbPFJetsNoW;
  dataPathPbPb   = plain ? dataPathPbPbPFJets : pf ? dataPathPbPbCaloMatchedPF : dataPathPbPbCalo;
  mcDirPH        = plain ? mcDirPHPFJets : mcDirPHRaa;
  mcFilePH       = plain ? mcFilePHPFJets : pf ? mcFilePHCaloMatchedPF : mcFilePHCalo;
  phRespPath     = plain ? phRespPathPFJets : pf ? phRespPathCaloMatchedPF : phRespPathCalo;
  if(plain && pbpbRespVariant()){ phRespPath = pbpbRespVariant(); printf("PbPb b response: %s\n", phRespPath); }
  phRespMuTagFmt = plain ? phRespMuTagFmtPFJets : pf ? phRespMuTagFmtCaloMatchedPF : phRespMuTagFmtCalo;
  // mu5 pp chain (BJET_MU5=1, purityVariant.h): the pp PF inputs from the 2026-10-29 mu5 scans
  { const char *e = getenv("BJET_MU5");
    if(plain && e && TString(e) == "1"){
      static const char *mu5Data = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/"
        "pp_SingleMuon_manualJEC_mu5_pTmu-7to15_hybridSoft_deltaR-40_jetTrkMaxFilter_WDecayFilter_mu5PrescaleWeighted_2026-10-29.root";
      static const char *mu5MC = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/"
        "PYTHIA_DiJet_manualJEC_pThat-15_mu5_pTmu-7to15_hybridSoft_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-29.root";
      ppDataPath = mu5Data; ppMCPath = mu5MC; ppTagFreqPath = mu5MC;
      ppRespDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/";
      ppRespFiles = {"PYTHIA_DiJet_response_manualJEC_pThat-15_mu5_pTmu-7to15_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-29.root"};
      ppRespName = "h_matchedRecoJetPt_genJetPt_bJets_muTagged";   // the mu5 response is not a muon-tagged-only scan
      printf("MU5 pp inputs: %s, %s, response %s\n", gSystem->BaseName(ppDataPath), gSystem->BaseName(ppMCPath), ppRespFiles[0].c_str());
    } }
  for(auto &h : jetCollHooks()) h();
  printf("jet collection: %s (%s)\n", collTag(), collLabel());
}
