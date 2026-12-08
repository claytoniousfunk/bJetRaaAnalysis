// PbPb CALO-jet b-purity template fits: inputs, per-class slice sums and
// template construction. The fit, windows and helpers are in
// caloJetBPurityFitCore.h (shared with pp), so pp and PbPb fit identically.
//
// DATA. PbPb SingleMuon, akPu4Calo, manual JEC, ultraFine centrality (2026-10-04).
// The coarse classes are sums of 5% slices (CLAUDE.md): 0-10 = 1-2, 10-30 =
// 3-6, 30-50 = 7-10, 50-80 = 11-16. Unlike pp, the PbPb calo data have jets
// down to 40 GeV with no forest threshold, so every window from 50 GeV is
// fittable and needs no turn-on correction.
//
// TEMPLATES. PYTHIA+HYDJET calo scans with PF-matched flavor and bHadronNumber,
// gen-muon-tag fix, unmatched reco jets removed (2026-10-05): DiJet, plus the
// BJet- and MuJet-filtered samples for heavy-flavor statistics. Each at two
// pThat cuts, 15 and 30 GeV; windows from 80 GeV use the pThat-30 scans
// (phPThat30MinJetPt, below). The filters
// change the flavor MIX but not the shapes (plotTemplateShape_filteredVsDiJet_
// PbPb.C: <ptRel> within 0.05 GeV of DiJet per class), so
//   SHAPES     b (flavor creation)   DiJet + BJet + MuJet
//              b (gluon splitting)   DiJet + BJet + MuJet
//              c                     DiJet + MuJet  (BJet has almost none)
//              light u+d+s+g         DiJet + BJet + MuJet, in a WIDENED jet-pT
//                                    range (below)
//   FRACTIONS  DiJet only: the natural bGS share and the MC-truth b purity in
//              the window; the c/light mix inside the light+c template over
//              the light template's widened range
//
// LIGHT TEMPLATE WINDOW (NOT USED: lightNeffMinNominal = 0, so every window
// takes its light shape and c/light mix from its own jet-pT range; the
// widening below is kept as an option). Light jets rarely carry a muon, and the DiJet sample's
// pThat weights leave the central low-pT windows with 2-9 EFFECTIVE light
// entries (0-10%, 100-120 GeV: 1.8), so a window's own light shape is a few
// spikes and can pin the fit at a boundary. The light shape is therefore taken
// from a jet-pT range grown symmetrically in 5 GeV steps around the window,
// within [lightPtMin, lightPtMax], until the pooled samples reach
// lightNeffMin effective entries (nominal 200; 100 and 400 for the
// systematic). Centrality is kept exact (UE smearing of the jet axis matters in
// central); the cost is some jet-pT dependence of the light shape.
// Each sample's shape is normalised to unit area and the samples are averaged
// with weights equal to their effective entries in the window, so a sample
// counts in proportion to its statistical power, never its cross section.
//
// LIGHT TEMPLATE FROM SMEARED pp (nominal, lightSource = kLightSmearedPP). SINCE 2026-10-22 its
// sigma is the MC-closure sigma* where defined (lightSigmaFor, below; the b + c shape fit described
// here elsewhere, and everywhere with BJET_PURITY_VARIANT=bcSigma). In
// each exclusive jet-pT bin; the c/light mix is PYTHIA+HYDJET DiJet over the
// same bin (no widening, lightNeffMinNominal = 0). kLightPH: PYTHIA+HYDJET light.
// The PbPb templates are, to chi2/ndf ~ 1-2, pp PYTHIA templates with the reco
// jet axis Gaussian-smeared by sigma in eta and phi, and ONE sigma fits b, c
// and light together in each class and jet-pT window (light checked wherever
// PYTHIA+HYDJET has the statistics). So sigma is fitted per window on the
// high-statistics PYTHIA+HYDJET b and c templates (summed chi2 of the shapes,
// parabola through the grid minimum), and the light template is the pp light
// template at that sigma, interpolated linearly between the scan's grid points
// (PYTHIA_scan.C doAxisSmearScan: sigma = 0 .. 0.10). Typical sigma: 0.02
// everywhere above 80 GeV, 0.03-0.08 in central classes below. Light statistics
// then come from pp, so no widened window is needed for the shape; the c/light
// mix inside light+c is still PYTHIA+HYDJET DiJet over the widened window.
// Systematic: sigma +/- its uncertainty (fitAxisSigmaFull: Delta chi2 = 1 of
// the b + c fit, plus half the b-only vs c-only difference, in quadrature). The JEU/JER template variants
// keep the light at nominal jet pT (the smeared templates exist only there).
// lightSource = kLightPH uses the PYTHIA+HYDJET light instead.
//
// FIT RANGE. The upper ptRel edge stops where the light+c template dies out:
// the bin edge at which its cumulative reaches lcTailQuantile (nominal 0.98;
// 2.8-4.8 GeV depending on class and window). Above it only the b template has
// support, so any data there -- uncorrelated muon-jet pairs, a mismodelled b
// tail -- could only be absorbed by the b fraction. The purity is converted
// back to all jets in 0-5 GeV with purityFull() (caloJetBPurityFitCore.h).
// No upper-edge systematic: the edge is fixed by that rule (as in pp); only
// the lower edge is varied.
//
// FAKE-PTREL SUBTRACTION (dataWin). S = D - T2 - T3 as in
// plotPtRelTemplateDecomposition.C: T2 = h_injMuonPtRel_donorJetPt_inject (mixed
// muon reclustered into the next event's PF candidates: fake mu + real jet),
// T3 = h_fastJetMuonPtRel_fastJetPt_PF_bkgSub_RC (fake mu + mixed fastJet).
// PFJets only (user, 2026-10-08), from the 2026-9-8 SingleMuon mixed-event scan
// (fakePtRelPathPF). Normalised PER TRIGGERED EVENT: D and T3 are trigger-gated
// and divided by their own file's h_vz_triggerOn; T2 is ungated and divided by
// h_vz. The two scans' triggered fractions differ (0-10%: 0.143 data vs 0.115
// templates) while their muon-tagged yields per triggered event agree to a few
// percent (checked 2026-10-08, 60-150 GeV, all classes), so per-all-events
// normalisation would be off by that 25%. Each template's jet-pT window is taken
// from its own axis (projWinCls). Known caveats (decomposition macro): T2's
// jets include fakes (overlaps T3), its muon population is looser than the
// data's -- both push towards over-subtraction. Calo: off (no input wired).
//
// Calo data with calo templates only -- never mix with PF.
#pragma once
#include <map>
#include <tuple>
#include "caloJetBPurityFitCore.h"
#include "../plotting/plotStyle.h"   // rebinTo, edge_ptRel_0to5
#include "../plotting/coarseCent.h"  // coarseMixW, setCoarseSchemeATLAS (kCentATLAS)

// dataPathPbPb, mcDirPH / mcFilePH (%s = DiJet, BJet, MuJet; %d = pthatcut),
// phRespPath: jetCollectionInputs.h, following the jet collection.

// PTHAT CUT PER JET-PT WINDOW. The scans exist with pthatcut 15 and 30 GeV
// (common.h): the pThat-30 scan drops the pThat 15-30 events, whose weights are
// the largest in the sample. A single such event whose jet fluctuates up into a
// high-pT window puts a spike in the template and dominates its effective
// entries. DiJet 0-10%, 100-120 GeV: ONE gluon jet carried 5.7x the gluon yield
// of the rest of the sample (1.5 effective entries against 33 at pThat-30),
// which put a spike at 1 GeV in the light+c template, set the MC-truth b
// purity to 0.29 instead of 0.43 and the fitted purity to 0.35 instead of
// 0.29 (chi2/ndf 61/37 -> 58/39). MuJet 10-30%, 80-100 GeV: 769 effective b
// entries against 2999, for a 3% change in the integral. Windows from
// phPThat30MinJetPt up therefore take ALL their PYTHIA+HYDJET inputs -- shapes,
// DiJet fractions, c/light mix, the axis-sigma fit -- from the pThat-30 scan;
// windows below it keep pThat-15, where pThat 15-30 contributes genuine jets.
// Above 70 GeV the two scans are otherwise identical to the per-mille, and
// every other fitted purity moved by < 0.005 (2026-10-06). Set to 1e9 to use
// pThat-15 everywhere.
const double phPThat30MinJetPt = 80.;
const char *hNamePbPb = "h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn";

// CENTRALITY CLASSES. NCls bounds the arrays; nCls is the number in use. The
// 5% slices of the ultraFine scheme run 1-18 (0-90%). Default: the four
// coarse classes of CLAUDE.md. setCentScheme(kCent2Grouped) switches to two
// classes, 0-30% (slices 1-6) and 30-90% (7-18), for the statistics check in
// plotBPurity_groupedCent_caloJets_PbPb.C; the macros loop to nCls.
const int NCls = 4;
int nCls = 4;
int clsSlice[NCls][2]     = {{1, 2}, {3, 6}, {7, 10}, {11, 16}};
const char *clsName[NCls] = {"0-10%", "10-30%", "30-50%", "50-80%"};
const char *clsTag[NCls]  = {"C1", "C2", "C3", "C4"};   // 0-10, 10-30, 30-50, 50-80
// kCentATLAS (2026-10-15): 0-20 / 20-50 / 50-80% in C1..C3 and 0-80% in C4, the
// classes of arXiv:2204.13530 (coarseCent.h setCoarseSchemeATLAS). The data stay
// exact (slices); the nominal-class PFJets templates are MIXED from the overlapping
// nominal classes with coarseMixW (projWinTpl) -- call setCoarseSchemeATLAS(fData)
// first, which sets the weights. 50-80% is exact.
// template class ranges, see TEMPLATE CLASS MERGE below
int tplSlice[NCls][2] = {{1, 2}, {3, 6}, {7, 10}, {11, 16}};
int tplCls[NCls][2]   = {{1, 1}, {2, 2}, {3, 3}, {4, 4}};
enum CentScheme { kCent4 = 0, kCent2Grouped = 1, kCentATLAS = 2 };
bool tplMixATLAS = false;
inline void setCentScheme(CentScheme sch)
{
  tplMixATLAS = false;
  if(sch == kCentATLAS){
    if(!coarseSchemeATLAS){ printf("ERROR: kCentATLAS needs setCoarseSchemeATLAS(fData) first (template mixing weights)\n"); return; }
    nCls = 4;
    const int d[NCls][2] = {{1, 4}, {5, 10}, {11, 16}, {1, 16}};
    const char *n[NCls] = {"0-20%", "20-50%", "50-80%", "0-80%"}, *t[NCls] = {"C1", "C2", "C3", "C4"};
    for(int c = 0; c < NCls; c++){ clsSlice[c][0] = d[c][0]; clsSlice[c][1] = d[c][1]; clsName[c] = n[c]; clsTag[c] = t[c];
                                   tplSlice[c][0] = d[c][0]; tplSlice[c][1] = d[c][1]; }   // ultraFine template files: exact
    tplMixATLAS = true;
  } else if(sch == kCent2Grouped){
    nCls = 2;
    clsSlice[0][0] = 1; clsSlice[0][1] = 6;  clsName[0] = "0-30%";  clsTag[0] = "C0to30";
    clsSlice[1][0] = 7; clsSlice[1][1] = 18; clsName[1] = "30-90%"; clsTag[1] = "C30to90";
  } else {
    nCls = 4;
    const int d[NCls][2] = {{1, 2}, {3, 6}, {7, 10}, {11, 16}};
    const char *n[NCls] = {"0-10%", "10-30%", "30-50%", "50-80%"}, *t[NCls] = {"C1", "C2", "C3", "C4"};
    for(int c = 0; c < NCls; c++){ clsSlice[c][0] = d[c][0]; clsSlice[c][1] = d[c][1]; clsName[c] = n[c]; clsTag[c] = t[c]; }
  }
}

// TEMPLATE CLASS MERGE (2026-10-12, user): the PYTHIA+HYDJET templates of a
// class may be built from a wider MC class than the data it fits, e.g. 0-10%
// and 10-30% data both fitted with 0-30% templates (study
// src/plots/bPurity/studyMergedTemplates0to30_PF.C: if the two classes'
// shapes agree, merging them halves the template-statistics part of the
// purity systematic). tplSlice: slice range for ultraFine template files;
// tplCls: coarse-class range (1-based) for nominal-class files (the PFJets
// PYTHIA+HYDJET scans). Defaults = the data class. The data (dataWin, the fake
// templates, classEvents) always stay per class.
// tplSlice / tplCls: declared above setCentScheme (TEMPLATE CLASS MERGE)
inline void setTemplateMerge0to30(bool on)
{
  for(int c = 0; c < 2; c++){
    tplSlice[c][0] = on ? 1 : clsSlice[c][0]; tplSlice[c][1] = on ? 6 : clsSlice[c][1];
    tplCls[c][0]   = on ? 1 : c + 1;          tplCls[c][1]   = on ? 2 : c + 1;
  }
}
inline bool templateMergeOn(){ return tplCls[0][1] != 1; }

// fake-ptRel subtraction mode: 0 none, 1 T2 + T3 (nominal for PFJets), 2 T3 only
int fakePtRelSubMode = 0;
const char *fakePtRelPathPF =
  "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/"
  "PbPb_SingleMuon_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_"
  "mixedEventPFClustering_fastJetResamples-100_2026-9-8_ultraFineCentBins.root";
static const bool fakeSubHookRegistered = (jetCollHooks().push_back([]{
  fakePtRelSubMode = jetColl == kPFJets ? 1 : 0;
}), true);
// fractions of the last dataWin's data (0-5 GeV) removed as T2 and T3
double lastFakeFracT2 = 0., lastFakeFracT3 = 0.;
// The fit returns the b fraction of the SUBTRACTED data; the chain multiplies
// the UNSUBTRACTED muon-tagged spectrum by the purity, so every purity is
// reported as b / all tagged jets = fitted fraction x (1 - fT2 - fT3). Valid for
// the window of the last dataWin() call.
// kFitComponent (nominal since 2026-10-08): dataWin returns the RAW data and
// sets activeFakeTpl (caloJetBPurityFitCore.h) to the normalised T2 + T3 counts,
// which doFit includes as a fixed component; the purity is then b / all tagged
// jets already. kSubtract: the old bin-by-bin subtraction, for comparison.
enum FakePtRelMethod { kSubtract = 0, kFitComponent = 1 };
FakePtRelMethod fakePtRelMethod = kFitComponent;
inline double fakeKeepFrac(){ return fakePtRelMethod == kFitComponent ? 1. : 1. - lastFakeFracT2 - lastFakeFracT3; }

enum PHSample { kDiJet = 0, kBJet = 1, kMuJet = 2, NPHSample = 3 };
const char *phSampleName[NPHSample] = {"DiJet", "BJet", "MuJet"};

const double lightNeffMinNominal = 0.;    // 0: no widening -- each window's own jet-pT range (was 200, reverted 2026-10-05)

enum LightSource { kLightPH = 0, kLightSmearedPP = 1 };
LightSource lightSource = kLightSmearedPP;   // nominal: axis-smeared pp light in each exclusive jet-pT bin (kLightPH: PYTHIA+HYDJET light)
// caloMatchedPF has no smeared-pp light: PYTHIA+HYDJET light. PFJets (2026-10-07,
// user): smeared-pp light from the TOY on the pp PF PYTHIA templates
// (ppSmearShape below), sigma fitted per class and window on the b and c shapes
// exactly as for calo; the PYTHIA+HYDJET b and c templates are not smeared further.
static const bool pbpbCollHookRegistered = (jetCollHooks().push_back([]{
  lightSource = (jetColl == kCaloJets || jetColl == kPFJets) ? kLightSmearedPP : kLightPH;
}), true);
// ppSmearPath, NAxisSmearPP, axisSmearSigmaPP: caloJetBPurityFitCore.h (shared with pp)
const double axisSigmaSysStep = 0.01;
const double lightPtMin = 40., lightPtMax = 500.;

// f: the pThat-15 scans (also what direct users such as checkNoUnfold read);
// f30: the pThat-30 scans. Template code picks between them with phFile().
struct PHFiles { TFile *f[NPHSample]; TFile *f30[NPHSample]; };
inline bool openPH(PHFiles &p)
{
  for(int s = 0; s < NPHSample; s++){
    p.f[s]   = TFile::Open(Form("%s%s", mcDirPH, Form(mcFilePH, phSampleName[s], 15)));
    p.f30[s] = TFile::Open(Form("%s%s", mcDirPH, Form(mcFilePH, phSampleName[s], 30)));
    if(!p.f[s] || p.f[s]->IsZombie()){ printf("ERROR: cannot open the PYTHIA+HYDJET %s pThat-15 scan\n", phSampleName[s]); return false; }
    if(!p.f30[s] || p.f30[s]->IsZombie()){ printf("ERROR: cannot open the PYTHIA+HYDJET %s pThat-30 scan\n", phSampleName[s]); return false; }
  }
  return true;
}

// pthatcut of the scan a window starting at jet pT lo is built from
inline int phPThat(double lo){ return lo >= phPThat30MinJetPt - 1e-6 ? 30 : 15; }
// the PYTHIA+HYDJET file for sample s and a window starting at lo
inline TFile* phFile(const PHFiles &p, int s, double lo){ return phPThat(lo) == 30 ? p.f30[s] : p.f[s]; }

// ptRel projection in a jet-pT window, summed over the class's 5% slices.
// nameFmt takes the slice index (e.g. "..._triggerOn_C%d" or "..._bJets_C%dT0").
// A file with nominal classes (no "ultraFineCentBins" in its name, e.g. the
// PFJets PYTHIA+HYDJET scans) holds the four coarse classes as C1..C4 directly.
TH1D* projWinCls(TFile *f, const char *nameFmt, int c, double lo, double hi)
{
  if(!TString(f->GetName()).Contains("ultraFineCentBins")){
    if(nCls != 4){ printf("ERROR: %s has nominal classes only; the grouped scheme needs ultraFine slices\n", f->GetName()); return nullptr; }
    return projWin(f, Form(nameFmt, c + 1), lo, hi);
  }
  TH1D *s = nullptr;
  for(int sl = clsSlice[c][0]; sl <= clsSlice[c][1]; sl++){
    TH1D *p = projWin(f, Form(nameFmt, sl), lo, hi);
    if(!p) return nullptr;
    if(!s){ s = p; } else { s->Add(p); delete p; }
  }
  return s;
}

// the TEMPLATE projection of class c: as projWinCls, but over the template
// class mapping (tplSlice / tplCls; the data class unless setTemplateMerge0to30)
TH1D* projWinTpl(TFile *f, const char *nameFmt, int c, double lo, double hi)
{
  TH1D *s = nullptr;
  const bool uf = TString(f->GetName()).Contains("ultraFineCentBins");
  if(!uf && tplMixATLAS){   // ATLAS classes from a nominal-class file: coarseMixW mix (coarseCent.h nominalMix)
    double N[4] = {0}, Ntot = 0.;
    for(int k = 0; k < 4; k++){
      if(coarseMixW[c][k] <= 0.) continue;
      TH1 *n = nullptr; f->GetObject(Form("h_inclGenJetPt_flavor_C%d", k + 1), n);
      if(!n || n->Integral() <= 0.){ printf("ERROR: h_inclGenJetPt_flavor_C%d missing in %s\n", k + 1, f->GetName()); return nullptr; }
      N[k] = n->Integral(); Ntot += N[k];
    }
    for(int k = 0; k < 4; k++){
      if(coarseMixW[c][k] <= 0.) continue;
      TH1D *p = projWin(f, Form(nameFmt, k + 1), lo, hi);
      if(!p){ delete s; return nullptr; }
      p->Scale(coarseMixW[c][k]*Ntot/N[k]);
      if(!s){ s = p; } else { s->Add(p); delete p; }
    }
    return s;
  }
  if(!uf && nCls != 4){ printf("ERROR: %s has nominal classes only; the grouped scheme needs ultraFine slices\n", f->GetName()); return nullptr; }
  const int a = uf ? tplSlice[c][0] : tplCls[c][0], b = uf ? tplSlice[c][1] : tplCls[c][1];
  for(int k = a; k <= b; k++){
    TH1D *p = projWin(f, Form(nameFmt, k), lo, hi);
    if(!p) return nullptr;
    if(!s){ s = p; } else { s->Add(p); delete p; }
  }
  return s;
}

// events of class c in a file: sum of hName_C<slice> over the class's slices
inline double classEvents(TFile *f, const char *hName, int c)
{
  double n = 0.;
  for(int sl = clsSlice[c][0]; sl <= clsSlice[c][1]; sl++){
    TH1 *h = nullptr; f->GetObject(Form("%s_C%d", hName, sl), h);
    if(!h) return -1.;
    n += h->Integral();
  }
  return n;
}

// data in the fit range for class c, window [lo, hi]; fake-ptRel templates
// subtracted per fakePtRelSubMode (see the header)
TH1D* dataWin(TFile *fD, int c, double lo, double hi)
{
  TH1D *raw = projWinCls(fD, Form("%s_C%%d", hNamePbPb), c, lo, hi);
  if(!raw) return nullptr;
  TH1D *d05 = range05(raw, Form("d05_%d", uidP++));
  delete raw;
  lastFakeFracT2 = lastFakeFracT3 = 0.;
  delete activeFakeTpl; activeFakeTpl = nullptr;
  if(fakePtRelSubMode == 0) return d05;
  if(jetColl != kPFJets){ printf("ERROR: fake-ptRel subtraction is wired for PFJets only\n"); delete d05; return nullptr; }
  static TFile *fF = nullptr;
  if(!fF){ fF = TFile::Open(fakePtRelPathPF); if(!fF || fF->IsZombie()){ printf("ERROR: cannot open %s\n", fakePtRelPathPF); fF = nullptr; delete d05; return nullptr; } }
  const double nTrigD = classEvents(fD, "h_vz_triggerOn", c);
  const double nAllF = classEvents(fF, "h_vz", c), nTrigF = classEvents(fF, "h_vz_triggerOn", c);
  if(nTrigD <= 0. || nAllF <= 0. || nTrigF <= 0.){ printf("ERROR: h_vz / h_vz_triggerOn missing for class %d\n", c); delete d05; return nullptr; }
  const double nD = d05->Integral();
  const char *tName[2] = {"h_injMuonPtRel_donorJetPt_inject", "h_fastJetMuonPtRel_fastJetPt_PF_bkgSub_RC"};
  const double norm[2] = {nTrigD/nAllF, nTrigD/nTrigF};   // T2 ungated: per event; T3 gated: per triggered event
  for(int k = 0; k < 2; k++){
    if(k == 0 && fakePtRelSubMode == 2) continue;
    TH1D *t = projWinCls(fF, Form("%s_C%%d", tName[k]), c, lo, hi);
    if(!t){ printf("ERROR: %s missing for class %d\n", tName[k], c); delete d05; return nullptr; }
    TH1D *t05 = range05(t, Form("fk05_%d", uidP++)); delete t;
    t05->Scale(norm[k]);
    (k == 0 ? lastFakeFracT2 : lastFakeFracT3) = nD > 0. ? t05->Integral()/nD : 0.;
    if(fakePtRelMethod == kFitComponent){   // keep the shape for the fit; the data stay raw
      if(!activeFakeTpl){ activeFakeTpl = (TH1D*) t05->Clone(Form("fakeTpl%d", uidP++)); activeFakeTpl->SetDirectory(nullptr); }
      else activeFakeTpl->Add(t05);
    } else d05->Add(t05, -1.);   // kSubtract: errors data and template in quadrature
    delete t05;
  }
  return d05;
}

// PFJets: extra jet-axis smearing of the PYTHIA+HYDJET templates, the same
// sigma as the pp templates (user, 2026-10-07: "smear the PbPb by the same";
// axisSigmaNominalPF in caloJetBPurityFit_pp.h). Toy of caloJetBPurityFitCore.h;
// the PbPb scans hold muon pT for all flavors only, and drawing every flavor
// from that spectrum mis-smears them (pp test: b +0.033 instead of +0.056 in
// <ptRel> at 80-100 GeV, gluons +0.074 instead of +0.041), so the muon pT of
// each flavor list comes from the pp PF PYTHIA templates (ppMCPathPFJets) in the
// same jet-pT window and variant: at fixed jet pT it is set by the hard process.
// 0.0062 = the pp value (axisSigmaNominalPF in caloJetBPurityFit_pp.h; keep them
// equal): the PYTHIA+HYDJET b and c get the same detector-level axis smearing
// as the pp templates, and the smeared-pp light's sigma, fitted against those
// b and c shapes, then includes it (user, 2026-10-07)
double axisSigmaExtraPbPbPF = 0.;   // 0.0062 (= pp) tried 2026-10-07: central purity fell further above 120 GeV (data narrower than PYTHIA+HYDJET there); user: remove
inline TH1D* ppFlavorMuPt(std::vector<const char*> fls, double lo, double hi, int tplIdx)
{
  static TFile *fpp = nullptr;
  if(!fpp) fpp = TFile::Open(ppMCPathPFJets);
  if(!fpp || fpp->IsZombie()) return nullptr;
  TH1D *s = nullptr;
  for(const char *fl : fls){
    TH1D *p = projWin(fpp, Form("h_mupt_recoJetPt_inclRecoMuonTag_triggerOn_%sJets_T%d", fl, tplIdx), lo, hi);
    if(!p) return nullptr;
    if(!s) s = p; else { s->Add(p); delete p; }
  }
  return s;
}
// one flavor list, one sample, class c, MC variant tplIdx: 0-5 GeV ptRel
// DeltaR-TUNED EXTRA SMEARING (2026-10-09): the PYTHIA+HYDJET b and c templates
// get an extra axis sigma per class and jet-pT window, measured on the muon-jet
// DeltaR (src/plots/bPurity/tuneAxisSmear_dR_PF_PbPb.C, table in
// headers/fitParameters/axisSigmaExtra_dR_PF_PbPb.h); the smeared-pp light is
// then fitted to those smeared b and c as before. axisSigmaExtraFor(c, lo, hi):
// an explicit axisSigmaExtraPbPbPF > 0 overrides (studies); else, with
// useDRAxisSigma (PFJets), the table value of the window containing the window's
// centre (below 80 GeV: the 80-100 value; above 300: the 200-300 value) plus
// axisSigmaExtraShift (the systematic), floored at 0.
#include "../fitParameters/axisSigmaExtra_dR_PF_PbPb.h"
bool useDRAxisSigma = true;
double axisSigmaExtraShift = 0.;
inline double axisSigmaExtraFor(int c, double lo, double hi)
{
  if(axisSigmaExtraPbPbPF > 0.) return axisSigmaExtraPbPbPF;
  if(jetColl != kPFJets || !useDRAxisSigma || c < 0 || c >= NCls) return 0.;
  const double x = 0.5*(lo + hi);
  int w = 0; while(w < axSigDRNWin - 1 && x >= axSigDREdges[w+1]) w++;
  return TMath::Max(0., axSigDR[c][w] + axisSigmaExtraShift*axSigDRErr[c][w]);
}
TH1D* tplOneSample(TFile *f, std::vector<const char*> fls, int c, double lo, double hi, int tplIdx)
{
  TH1D *s = nullptr;
  TString tag = Form("%s_c%d", gSystem->BaseName(f->GetName()), c);   // toy seed: unchanged unless the template class differs from the data class
  if(tplCls[c][0] != c + 1 || tplCls[c][1] != c + 1) tag += Form("_t%d%d", tplCls[c][0], tplCls[c][1]);
  for(const char *fl : fls){
    TH1D *p = projWinTpl(f, Form("%s_%sJets_C%%dT%d", hNamePbPb, fl, tplIdx), c, lo, hi);
    if(!p) return nullptr;
    if(!s){ s = p; } else { s->Add(p); delete p; }
    tag += fl;
  }
  const double sx = axisSigmaExtraFor(c, lo, hi);
  if(jetColl == kPFJets && sx > 0.){
    TH1D *mp = ppFlavorMuPt(fls, lo, hi, tplIdx);
    TH1D *sm = axisSmearToyHist(s, mp, sx, axisToySeed(tag.Data(), lo, hi, tplIdx, sx), 100000);
    delete s; delete mp; s = sm;
  }
  TH1D *r = range05(s, Form("t05_%d", uidP++));
  delete s;
  return r;
}

// unit-area shape combined over samples, weighted by effective entries
TH1D* combinedShape(const PHFiles &p, std::vector<int> samples, std::vector<const char*> fls,
                    int c, double lo, double hi, int tplIdx)
{
  TH1D *out = nullptr; double wsum = 0.;
  for(int s : samples){
    TH1D *h = tplOneSample(phFile(p, s, lo), fls, c, lo, hi, tplIdx);
    if(!h) return nullptr;
    double I = h->Integral(), neff = h->GetEffectiveEntries();
    if(I <= 0. || neff <= 0.){ delete h; continue; }
    h->Scale(neff/I);   // unit area x weight
    if(!out){ out = h; out->SetName(Form("shape%d", uidP++)); } else { out->Add(h); delete h; }
    wsum += neff;
  }
  if(out && wsum > 0.) out->Scale(1./wsum);
  return out;
}

// Light (u+d+s+g) shape over [a, b], built from 5 GeV jet-pT sub-slices x
// samples, each normalised to unit area and weighted by ITS OWN effective
// entries. Summing the raw weights instead would let a single huge-weight
// low-pThat slice dominate: effective entries (sum w)^2/sum w^2 can FALL as a
// range widens, so the window would never converge. Here the effective count
// is the sum of the pieces' and only grows. neff returns it.
TH1D* lightShape(const PHFiles &p, int c, double a, double b, int tplIdx, double &neff)
{
  TH1D *out = nullptr; neff = 0.;
  for(double x = a; x < b - 1e-6; x += 5.) for(int s = 0; s < NPHSample; s++){
    TH1D *h = tplOneSample(phFile(p, s, x), {"u", "d", "s", "g"}, c, x, x + 5., tplIdx);
    double I = h->Integral(), ne = h->GetEffectiveEntries();
    if(I <= 0. || ne <= 0.){ delete h; continue; }
    h->Scale(ne/I);
    if(!out){ out = h; out->SetName(Form("lshape%d", uidP++)); } else { out->Add(h); delete h; }
    neff += ne;
  }
  if(out && neff > 0.) out->Scale(1./neff);
  return out;
}

// jet-pT range for the light template (see the header): grown symmetrically in
// 5 GeV steps until lightShape() reaches neffMin effective entries
void lightWindow(const PHFiles &p, int c, double lo, double hi, int tplIdx, double neffMin,
                 double &lLo, double &lHi, double &neff)
{
  lLo = lo; lHi = hi;
  delete lightShape(p, c, lLo, lHi, tplIdx, neff);
  while(neff < neffMin && (lLo > lightPtMin + 1e-6 || lHi < lightPtMax - 1e-6)){
    if(lLo > lightPtMin + 1e-6) lLo -= 5.;
    if(lHi < lightPtMax - 1e-6) lHi += 5.;
    delete lightShape(p, c, lLo, lHi, tplIdx, neff);
  }
}

// ---- smeared-pp light template ------------------------------------------------
// pp template, flavors fls, smeared-axis index k, window [lo, hi], 0-5 GeV
TH1D* ppSmearShape(std::vector<const char*> fls, int k, double lo, double hi)
{
  TH1D *s = nullptr;
  if(jetColl == kPFJets){   // toy-smeared pp PF PYTHIA templates on the same sigma grid
    static TFile *fpp = nullptr; if(!fpp) fpp = TFile::Open(ppMCPathPFJets);
    TString tag = "ppGrid";
    for(const char *fl : fls){
      TH1D *p = projWin(fpp, Form("%s_%sJets_T0", hNamePbPb, fl), lo, hi);
      if(!p) return nullptr;
      if(!s){ s = p; } else { s->Add(p); delete p; }
      tag += fl;
    }
    TH1D *mp = ppFlavorMuPt(fls, lo, hi, 0);
    TH1D *sm = axisSmearToyHist(s, mp, axisSmearSigmaPP[k], axisToySeed(tag.Data(), lo, hi, k, axisSmearSigmaPP[k]), 100000);
    TH1D *r = range05(sm, Form("pps%d", uidP++)); delete s; delete mp; delete sm;
    return r;
  }
  for(const char *fl : fls){
    TH1D *p = projWin(ppSmearFile(), Form("%s_%sJets_axisSmear%d", hNamePbPb, fl, k), lo, hi);
    if(!p) return nullptr;
    if(!s){ s = p; } else { s->Add(p); delete p; }
  }
  TH1D *r = range05(s, Form("pps%d", uidP++)); delete s;
  return r;
}

// chi2 between two unit-area shapes on the shared display binning, both errors
double shapeChi2(TH1D *a, TH1D *b)
{
  TH1D *ra = rebinFit05(a, Form("sca%d", uidP++));
  TH1D *rb = rebinFit05(b, Form("scb%d", uidP++));
  ra->Scale(1./ra->Integral()); rb->Scale(1./rb->Integral());
  double c2 = 0.;
  for(int i = 1; i <= ra->GetNbinsX(); i++){
    double e2 = pow(ra->GetBinError(i), 2) + pow(rb->GetBinError(i), 2);
    if(e2 > 0.) c2 += pow(ra->GetBinContent(i) - rb->GetBinContent(i), 2)/e2;
  }
  delete ra; delete rb;
  return c2;
}

// axis-smearing sigma for class c, window [lo, hi]: minimum of the summed b and
// c shape chi2 (smeared pp vs PYTHIA+HYDJET), parabola through the grid minimum
// parabola through the grid minimum of chi[] and its neighbours: the minimum
// (clamped to the neighbours) and the Delta chi2 = 1 half-width 1/sqrt(A)
inline void parabolaMin(const double *chi, double &sig, double &err)
{
  int kb = 0; for(int k = 1; k < NAxisSmearPP; k++) if(chi[k] < chi[kb]) kb = k;
  sig = axisSmearSigmaPP[kb]; err = 0.;
  if(kb == 0 || kb == NAxisSmearPP-1) return;   // on the grid edge: no curvature estimate
  double x0 = axisSmearSigmaPP[kb-1], x1 = axisSmearSigmaPP[kb], x2 = axisSmearSigmaPP[kb+1];
  double y0 = chi[kb-1], y1 = chi[kb], y2 = chi[kb+1];
  double den = (x0 - x1)*(x0 - x2)*(x1 - x2);
  double A = (x2*(y1 - y0) + x1*(y0 - y2) + x0*(y2 - y1))/den;
  double B = (x2*x2*(y0 - y1) + x1*x1*(y2 - y0) + x0*x0*(y1 - y2))/den;
  if(A > 0.){ sig = TMath::Min(TMath::Max(-B/(2.*A), x0), x2); err = 1./sqrt(A); }
}

struct AxisSigmaFit { double sigma, err, sigmaB, sigmaC; };

// axis-smearing sigma for class c, window [lo, hi]: minimum of the summed b and
// c shape chi2 (smeared pp vs PYTHIA+HYDJET). Its uncertainty is the
// Delta chi2 = 1 half-width of that fit plus, in quadrature, half the
// difference between the sigmas b alone and c alone prefer (the flavor
// independence the method assumes).
AxisSigmaFit fitAxisSigmaFull(const PHFiles &p, int c, double lo, double hi)
{
  static std::map<std::tuple<int, int, int, int>, AxisSigmaFit> cache;   // keyed by the slice range (a setCentScheme() switch never reuses a sigma) and the extra PH smearing
  auto key = std::make_tuple(1000000*tplCls[c][0] + 10000*tplCls[c][1] + 100*tplSlice[c][0] + tplSlice[c][1], (int) lo, (int) hi, (int)(1e5*axisSigmaExtraFor(c, lo, hi) + 0.5));
  if(cache.count(key)) return cache[key];
  TH1D *phB = combinedShape(p, {kDiJet, kBJet, kMuJet}, {"b"}, c, lo, hi, 0);
  TH1D *phC = combinedShape(p, {kDiJet, kMuJet}, {"c"}, c, lo, hi, 0);
  double chiB[NAxisSmearPP], chiC[NAxisSmearPP], chi[NAxisSmearPP];
  for(int k = 0; k < NAxisSmearPP; k++){
    TH1D *b = ppSmearShape({"b"}, k, lo, hi), *cc = ppSmearShape({"c"}, k, lo, hi);
    chiB[k] = shapeChi2(b, phB); chiC[k] = shapeChi2(cc, phC); chi[k] = chiB[k] + chiC[k];
    delete b; delete cc;
  }
  delete phB; delete phC;
  AxisSigmaFit r{}; double eB, eC;
  parabolaMin(chi, r.sigma, r.err);
  parabolaMin(chiB, r.sigmaB, eB);
  parabolaMin(chiC, r.sigmaC, eC);
  r.err = sqrt(r.err*r.err + pow(0.5*(r.sigmaB - r.sigmaC), 2));
  cache[key] = r;
  return r;
}

double fitAxisSigma(const PHFiles &p, int c, double lo, double hi){ return fitAxisSigmaFull(p, c, lo, hi).sigma; }

// sigma of the smeared-pp light template and its uncertainty (the lightTpl systematic's shift):
// NOMINAL since 2026-10-22 (user) = the MC-closure sigma* and its toy RMS wherever the closure
// defined it (nominal four classes, 80-300 GeV), else the b + c shape fit (fitAxisSigmaFull, its
// fit error); BJET_PURITY_VARIANT=bcSigma (purityVariant.h) = the b + c fit everywhere
#include "../fitParameters/lightSigmaClosure_PF_PbPb.h"
inline double lightSigmaFor(const PHFiles &p, int c, double lo, double hi, double &err)
{
  if(useClosureLightSigma() && jetColl == kPFJets && nCls == 4 && !tplMixATLAS && clsSlice[c][0] == lsClsSlice[c][0] && clsSlice[c][1] == lsClsSlice[c][1]){
    for(int k = 0; k < lsNWin; k++) if(fabs(lo - lsWin[k][0]) < 1e-6 && fabs(hi - lsWin[k][1]) < 1e-6 && lsSigma[c][k] >= 0.){ err = lsErr[c][k]; return lsSigma[c][k]; }
  }
  const AxisSigmaFit a = fitAxisSigmaFull(p, c, lo, hi); err = a.err; return a.sigma;
}

// pp light (u+d+s+g) at axis sigma, linear interpolation between grid points
TH1D* ppSmearedLight(double lo, double hi, double sigma)
{
  sigma = TMath::Min(TMath::Max(sigma, axisSmearSigmaPP[0]), axisSmearSigmaPP[NAxisSmearPP-1]);
  int k = 0; while(k < NAxisSmearPP-2 && sigma > axisSmearSigmaPP[k+1]) k++;
  double fr = (sigma - axisSmearSigmaPP[k])/(axisSmearSigmaPP[k+1] - axisSmearSigmaPP[k]);
  TH1D *a = ppSmearShape({"u", "d", "s", "g"}, k, lo, hi), *b = ppSmearShape({"u", "d", "s", "g"}, k+1, lo, hi);
  a->Scale((1. - fr)/a->Integral()); b->Scale(fr/b->Integral());
  a->Add(b); delete b;
  return a;
}

// Templates for class c and window [lo, hi]. Same Tpl as pp: bFC, bGS and
// light+c unit-normalised over 0-5 GeV, fGSnat and truthB from DiJet.
// cMult scales c inside light+c relative to its DiJet MC-truth weight;
// tplIdx: 0 nominal, 1 JER smear, 2 JEU up, 3 JEU down; lightNeffMin sets the
// light template's widened window. lightLo/lightHi (if given) return it.
Tpl buildTemplatesPbPb(const PHFiles &p, int c, double lo, double hi, double cMult = 1.0, int tplIdx = 0,
                       double lightNeffMin = lightNeffMinNominal, double *lightLo = nullptr, double *lightHi = nullptr,
                       double sigmaShift = 0., double *sigmaOut = nullptr)
{
  Tpl t{};
  // fractions, DiJet only
  TFile *fDJ = phFile(p, kDiJet, lo);   // pThat-15 or -30 by window (see phPThat30MinJetPt)
  TH1D *b = tplOneSample(fDJ, {"b"}, c, lo, hi, tplIdx), *g = tplOneSample(fDJ, {"bGS"}, c, lo, hi, tplIdx);
  TH1D *cc = tplOneSample(fDJ, {"c"}, c, lo, hi, tplIdx), *l = tplOneSample(fDJ, {"u", "d", "s", "g"}, c, lo, hi, tplIdx);
  double nb = b->Integral(), ng = g->Integral(), nc = cc->Integral(), nl = l->Integral();
  t.truthB = (nb + ng)/(nb + ng + nc + nl);
  t.fGSnat = (nb + ng) > 0. ? ng/(nb + ng) : 0.;
  delete b; delete g; delete cc; delete l;

  // light template range, and the c/light mix over that same range
  double lLo, lHi, lNeff;
  // the window is chosen on the NOMINAL MC (tplIdx 0) and kept for the JEU/JER
  // variants, so those move only the jet pT, not the light template's range
  lightWindow(p, c, lo, hi, 0, lightNeffMin, lLo, lHi, lNeff);
  if(lightLo) *lightLo = lLo;
  if(lightHi) *lightHi = lHi;
  TH1D *cW = tplOneSample(fDJ, {"c"}, c, lLo, lHi, tplIdx), *lW = tplOneSample(fDJ, {"u", "d", "s", "g"}, c, lLo, lHi, tplIdx);
  const double rCL = lW->Integral() > 0. ? cW->Integral()/lW->Integral() : 0.;   // c per light, DiJet
  delete cW; delete lW;

  // shapes, combined samples
  t.bFC = combinedShape(p, {kDiJet, kBJet, kMuJet}, {"b"},   c, lo, hi, tplIdx);
  t.bGS = combinedShape(p, {kDiJet, kBJet, kMuJet}, {"bGS"}, c, lo, hi, tplIdx);
  TH1D *cS = combinedShape(p, {kDiJet, kMuJet}, {"c"}, c, lo, hi, tplIdx);
  TH1D *lS = nullptr;
  if(lightSource == kLightSmearedPP){
    double sigErr; double sig = lightSigmaFor(p, c, lo, hi, sigErr);   // b + c shape fit, or the closure sigma* (lightSigStar)
    if(sigmaOut) *sigmaOut = sig;
    lS = ppSmearedLight(lo, hi, sig + sigmaShift);
  } else {
    double lNeffBuilt;
    lS = lightShape(p, c, lLo, lHi, tplIdx, lNeffBuilt);
  }
  lS->Scale(1./lS->Integral());
  t.l = (TH1D*) lS->Clone(Form("l%d", uidP++)); t.l->SetDirectory(nullptr);
  t.c = (TH1D*) cS->Clone(Form("c%d", uidP++)); t.c->SetDirectory(nullptr); t.c->Scale(1./t.c->Integral());
  // light+c at cMult x the DiJet c/light mix (over the light template's range)
  lS->Scale(1.); cS->Scale(cMult*rCL);
  lS->Add(cS); delete cS;
  t.lc = lS;
  t.lc->Scale(1./t.lc->Integral());
  return t;
}

// lightTailEdge(), lcTailQuantileNominal: caloJetBPurityFitCore.h (shared with pp)

