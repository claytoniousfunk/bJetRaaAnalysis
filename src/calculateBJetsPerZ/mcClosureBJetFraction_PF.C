// MC CLOSURE of the PF b-jet chain down to the inclusive b-jet fraction (b jets / inclusive jets),
// pp and the four PbPb classes (2026-11-11, user: "we need to run the whole chain through MC to show
// closure. At least down to the inclusive b-jet fraction, where N_Z doesn't apply").
//
// PSEUDO-DATA = the MC template scans, reco level only (no truth used on the measured side):
//   pp    the 2026-10-24 PYTHIA DiJet scan (p2d::mcName, the pp purity templates)
//   PbPb  the 2026-10-26 PYTHIA+HYDJET DiJet pThat-30 scan (pbc::phFmt, DiJet), the class's 5% slices
// Each step is the chain's own code or a line-by-line copy of it, with the chain's settings:
//   1. tagged spectrum T   h_inclRecoJetPt_inclRecoMuonTag_flavor, all flavors, on the chain's edges
//                          (50 60 70 80 100 120 150 200 300 500). NO trigger requirement: the data are
//                          corrected for the mu12 efficiency in pp, and the b response is muon-tagged
//                          without a trigger. (The PbPb data currently carry NO trigger correction, the
//                          restored 11-02 state: the MC trigger-on / no-trigger ratio is printed.)
//   2. b purity            the nominal CSVv2 > 0.54 cut fit, P = P_tag f_pass / eps_b(MC), fit 0-5 GeV,
//                          minuit (fitPtRelCSVv2Cut_PF_PbPb.C, included), on the pseudo-data's own
//                          ptRel x CSVv2 map: ASIMOV in every system since 2026-11-11 (see below; was PbPb = DiJet),
//                          the DiJet all-flavor map against the DiJet / BJet / MuJet templates (printed cross-check;
//                          the closure of plotPurityClosure_CSVv2_PF.C). Templates at the NATURAL g->bb share
//                          (gsMult = 0, gsShift = 0): the nominal x 1.175 is a data-driven correction
//                          and would bias the MC by construction (gsMode "rel" runs it anyway). No
//                          uncorrelated-pair subtraction (fakeSubPerEvt = false: HYDJET has no muons).
//                          Buffer bins (50-80, 300-500 GeV): the pseudo-data's true purity x the fit /
//                          truth ratio of the nearest fitted window (the chain reads low-pT fits there).
//   3. b unfolding         unfoldOnExt (bJetUnfoldExt.h): chain response (pp: the 2026-02-18 plain-PF
//                          muon-tagged response; PbPb: the 2026-02-18 PYTHIA+HYDJET one, class C1..C4),
//                          clipResponseOutliers K = 100, extended axis, reco floor bRecoFloorPF() = 60,
//                          Bayes N bNIterPP / bNIterPbPb (3; 2 / 2 / 1 / 1), MC prior. The JER nominal
//                          smearing (x1.10) is a data correction and is OFF here (first argument true
//                          puts it in, to see what it does to MC).
//   4. muon-tag frequency  pp: f = gen projection of the tagged b response / all gen b jets of the same
//                          file (correctMuonTagFrequency_caloJets_pp.C, "responseTagOverGen"); data/MC
//                          muon SF = 1 in MC. PbPb: f(c) = f_pp x muEffSim[c] / 0.9708, the chain's
//                          transfer (bJetChain_caloJets_PbPb.C); PYTHIA+HYDJET's own f (same recipe on
//                          its response) is printed beside it.
//   5. inclusive           h_inclRecoJetPt_flavor unfolded as inclusiveJetsPerZSys_PF.C's unfold(): 5 GeV
//                          axis, floor 60, truth from the untruncated matrix, N = 2 (pp), 8 / 6 / 4 / 2
//                          (C1..C4, the 11-10 code nominal); pp response 2026-08-03 PYTHIA, PbPb the
//                          calo-matched 2026-10-06 PYTHIA+HYDJET response (the chain's). PbPb data are
//                          calo-matched MinBias below the MinBias -> Jet80 switch (tsJ80Lo) and plain-PF
//                          Jet80 / Jet100 above, so the PbPb pseudo-data are STITCHED the same way: the
//                          calo-matched P+H scan (2026-10-06) below the switch, the plain one above, the
//                          former normalized to the latter by their gen jets at 100-300 GeV (the ideal
//                          stitch factor; it comes out 1.001 in every class), unfolded once. No fake-jet
//                          subtraction (the P+H scans drop unmatched reco jets). The plain-only and
//                          calo-matched-only closures are printed beside it.
// TRUTH: gen b (|flavor| 5 and 17) / all gen jets, h_inclGenJetPt_flavor of the pseudo-data scan.
// RATIOS (same sample, so absolute normalizations cancel):
//   R_total = f_b(chain) / f_b(gen) = R_pur x R_tagFreq x R_unf / R_incl, with
//   R_pur     = B(P_fit) / B(P_true)           purity fit after unfolding (B = unfold(T x P) / f)
//   R_tagFreq = f(pseudo) / f(chain)           the chain's tag frequency against the pseudo-data sample's own,
//                                              f(pseudo) = h_inclGenJetPt_inclRecoMuonTag_flavor / h_inclGenJetPt_flavor
//                                              (b, gen axis) of the template scan
//   R_unf     = unfold(T x P_true) / f(pseudo) / gen b   b unfolding with a self-consistent f
//   R_incl    = unfold(I) / gen all            inclusive unfolding
// WHY THE CHAIN AS CONFIGURED DOES NOT CLOSE (2026-11-11). The chain's b responses (2026-02-18 muTaggedJetsNoTrigger,
// pp and PbPb) tag a jet with the JET TREE's own muon (mupt / mueta of the jet branch: no tight ID, no W veto, no one-
// muon-per-jet rule; PYTHIA_scan_response.C still has only this tag). The data and template scans use the ANALYSIS reco-
// muon tag (tight muon-tree muon, W veto, each muon once). So the response's truth and its tag frequency f describe a
// population ~3.5-7% (pp, rising with pT) larger than the one measured: the b fraction comes out low by that much.
// PYTHIAHYDJET_scan_response.C has the analysis tag (useAnalysisMuonTag, since 2026-10-04), but the PF chain never
// switched to such a response. CONSISTENT closure (h_R_consistent_<sys>, filled points): the same purity and inclusive,
// the b unfolding + f with a SAME-TAG response -- PbPb the 2026-10-09 analysis-tag halves (one half response and f, the
// other pseudo-data and truth, both directions averaged, the spread as its uncertainty); pp, lacking an analysis-tag
// response, the February response with the pseudo-data's own f. Uncertainty: purity fit at the pseudo-data's (DiJet's)
// effective statistics (as plotPurityClosure_CSVv2_PF.C), half spread, inclusive unfolding.
// RESULT 2026-11-11 (natural g->bb, JER smearing off), 80-100 / 100-120 / 120-150 / 150-200 GeV:
//   as configured   pp 0.97 / 0.97 / 0.97 / 0.95, 50-80% 1.00 / 0.98 / 0.90 / 0.91, 30-50% 0.89 / 0.94 / 0.87 / 0.92,
//                   10-30% 0.80 / 0.90 / 0.96 / 0.95, 0-10% 0.76 / 0.82 / 0.81 / 0.84
//   consistent      pp 1.000 / 1.005 / 0.998 / 0.985 (+-0.2%), 50-80% 1.06 / 1.03 / 1.02 / 1.03 (+-5-8%),
//                   30-50% 1.05 / 1.02 / 0.98 / 1.01 (+-9-21%), 10-30% 0.90 / 0.98 / 1.02 / 1.02 (+-14-28%),
//                   0-10% 0.90 / 0.96 / 0.97 / 0.90 (+-23-150%)
//   Pieces: b unfolding + f with the analysis-tag halves 1.00-1.035 (direction spread +-3-17%); purity fit exact in pp,
//   PbPb 0.86-1.03 but within the DiJet statistics (0-10% +-25-150%: the purity part is not testable better than that
//   until the even / odd TEMPLATE halves are scanned); inclusive (stitched) 0.96-1.01. The f transfer
//   f_pp x muEff / 0.9708 sits within +-5% of PYTHIA+HYDJET's own f (both jet-tree-muon tags). MC trigger-on / no-
//   trigger tagged jets 0.87-0.97 in PbPb, the size of the bias of the uncorrected PbPb data (restored 11-02 state).
// NEW RESPONSES, 2026-11-11 (user): pp b response = the 2026-11-12 PYTHIA anaMuTag rescan (even + odd, f = tagged /
// all matched gen b, as the chain), PbPb = the 2026-11-12 PYTHIA+HYDJET DiJet anaMuTag rescan (not yet in the PbPb
// chain; MuJet / BJet not used) with f = new f_pp x muEff / 0.9708; filled points, the February responses open. PURITY
// CLOSURE ASIMOV in PbPb too (2026-11-11, user): the DiJet pseudo-data have only 89-102 effective tagged jets at
// 80-120 GeV in 0-10% (pThat-weighted central feed-in; data 5.6-15k), which put +-0.6-0.7 on the 0-10% purity; now the
// template mixture at its natural fractions scaled to the data's tagged count, the fit's relative bias applied to the
// pseudo-data's true purity, bars = the fit precision at the DATA's size (+-3-4% pp, 4-13% PbPb to 150 GeV, 12-32% at
// 150-200), b unfolding and inclusive at MC statistics. The Asimov fit returns its truth exactly (1.000) in every
// window: it tests the procedure, not template mis-modelling; the DiJet fit is printed as a cross-check (0-10% fit /
// truth 0.78-0.96 +- 0.2-1.3, 50-80% 0.96-1.04 +- 0.04-0.10). Chain / truth at 80-100 / 100-120 / 120-150 / 150-200
// GeV: pp 0.99 / 0.99 / 0.99 / 1.00 +- 3-4%, 50-80% 1.01 / 1.00 / 0.94 / 0.94 +- 5-30%, 30-50% 0.93 / 0.98 / 0.94 /
// 0.96 +- 4-16%, 10-30% 0.97 / 0.98 / 0.99 / 1.00 +- 5-12%, 0-10% 0.93 / 0.96 / 0.91 / 1.01 +- 8-13%. The remaining
// PbPb deficit is the b unfolding + f (0.89-0.995), independent of N (1-20) and of the prior (gen shapes of pseudo-
// data and response within 5% at 80-200 GeV); two pseudo-data effects: (1) the template scan's own tag frequency is
// 2-5% below the response's / the f_pp transfer above 120 GeV, so with the pseudo-data's f the b unfolding is
// 0.97-0.99 above 100 GeV; (2) at 80-100 GeV it stays 0.90-0.93 in 0-50% (0.98 in 50-80%): the P+H templates are pThat
// > 30, depleting reco 50-70 GeV (pseudo / response 0.74-0.92), the feed-in region for central 80-100 GeV.
// LIMITS: same-sample (the template scans' even / odd halves, booked 2026-11-06, are not scanned yet), so
// the statistical part of the unfolding bias is not tested; pseudo-data from the template scans but
// responses from the chain's response scans (same generator, different productions: the response and
// the truth need not share events, which is what the chain does with data). P+H templates are pThat > 30,
// the b response pThat > 15: the reco 60-80 GeV buffer is slightly depleted in the pseudo-data.
// Errors: MC statistical of the unfolded spectra (RooUnfold) and the gen counts, added in quadrature (an
// approximation: the two share events).
//
// Output: rootFiles/BJetPerZ_PFJets/mcClosure_bJetFraction_PF<tag>.root
//         figures/bJetsPerZ_PFJets_mcClosure/bJetFraction_mcClosure_PF<tag>.pdf
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' mcClosureBJetFraction_PF.C
//   args: (jerNominal = false, gsMode = "nat" | "rel")   tag = _JERnom / _gsRel when not the default
//   tag also carries fitEngineTag() (BJET_PTREL_BIN=0.5 -> _bin0p5, the binning of the restored 11-02 nominal and
//   of the AN figure fig:bChainMCClosure; the Asimov central values do not depend on it, the purity bars by ~5%)
#include "../plots/bPurity/fitPtRelCSVv2Cut_PF_PbPb.C"   // purity fit (p2d, pcut, pbc), plotStyle, gridPads
#include "../../headers/functions/bJetUnfoldExt.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/jerSmear.h"
#include "TVectorD.h"
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif

namespace mcc {
const char *repoD = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *sib = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput";
// chain responses (jetCollectionInputs.h PFJets, inclusiveJetsPerZSys_PF.C MBcaloMatched)
const TString respBpp = TString(sib) + "/PYTHIA/latest/response/PYTHIA_DiJet_response_pThat-15_mu12_pTmu-15_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_2026-2-18_muTaggedJetsNoTrigger.root";
const TString respBaa = TString(sib) + "/PYTHIAHYDJET/latest/response/PYTHIAHYDJET_response_DiJet_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_leadingXjetDumpFilter_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_weightCut_2026-2-18_muTaggedJetsNoTrigger.root";
const TString respIpp = TString(repoD) + "/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_response_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-8-3.root";
const TString respIaa = TString(repoD) + "/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_caloJetMatched_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6_ultraFineCentBins.root";
// calo-matched P+H pseudo-data for the MinBias leg of the PbPb inclusive (inclusiveJetsPerZSys_PF.C fJEUScanAA)
const TString scanCM = TString(repoD) + "/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_caloJetMatched_DiJet_pThat-15_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-6_ultraFineCentBins.root";
const int NE = 10; const double E[NE] = {50, 60, 70, 80, 100, 120, 150, 200, 300, 500};
const int NSY = 5;   // pp, C1..C4 (0-10 ... 50-80%)
const char *sysT[NSY] = {"pp", "C1", "C2", "C3", "C4"};
const char *sysL[NSY] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
const int nIterIncl[NSY] = {2, 8, 6, 4, 2};                    // inclusiveJetsPerZSys_PF.C, 11-10 code nominal
const double muEffSim[4] = {0.8627, 0.9069, 0.9856, 0.9778};   // bJetChain_caloJets_PbPb.C
const double effMuPP = 0.9708;
const double tsJ80Lo[NSY] = {115., 140., 145., 115., 120.};    // inclusiveJetsPerZSys_PF.C MinBias -> Jet80 switch
const double inclFloor = 60.;
// DEFINITION-CONSISTENT b-unfolding closure (PbPb): the 2026-10-09 PYTHIA+HYDJET response halves, ANALYSIS muon tag
// (useAnalysisMuonTag), plain PF, with the reverse-unfolding event weight on every histogram (a reweighted but
// self-consistent MC). One half = response and f, the other = pseudo-data (matched tagged b, reco) and gen b truth.
const TString halfFmt = TString(repoD) + "/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_%sEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-9_ultraFineCentBins.root";
// NEW RESPONSES: pp b response = the 2026-11-12 PYTHIA DiJet rescan with the ANALYSIS muon tag, even + odd halves summed
// (jetCollectionInputs.h ppRespFilesPFJets since 2026-11-11), its f = tagged / all matched gen b. PbPb = the 2026-11-12
// PYTHIA+HYDJET DiJet rescan, analysis tag, plain PF (not yet in the PbPb chain, which reads the February file), the
// class's ultraFine slices summed, with the chain's f = new f_pp x muEff / 0.9708 (its own f printed beside it).
const TString respBppNew[2] = {
  TString(repoD) + "/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_response_manualJEC_anaMuTag_evenEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12.root",
  TString(repoD) + "/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_response_manualJEC_anaMuTag_oddEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12.root"};
const TString respBaaNew = TString(repoD) + "/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12_ultraFineCentBins.root";

TH1D* toEdges(const TH1D *h, const char *name){   // sum by bin centre, errors in quadrature
  TH1D *o = new TH1D(name, "", NE - 1, E); o->SetDirectory(nullptr); o->Sumw2();
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const int j = o->FindBin(h->GetBinCenter(i)); if(j < 1 || j > NE - 1) continue;
    o->SetBinContent(j, o->GetBinContent(j) + h->GetBinContent(i));
    o->SetBinError(j, std::hypot(o->GetBinError(j), h->GetBinError(i)));
  }
  return o;
}
// pT projection of a (pT, flavor) map summed over the files' names; flavors empty = all (incl. under/overflow)
TH1D* flav(TFile *f, const std::vector<TString> &nm, const std::vector<int> &fl, const char *name){
  TH1D *s = nullptr;
  for(const TString &n : nm){
    TH2 *H = (TH2*) f->Get(n); if(!H){ printf("ERROR: %s missing in %s\n", n.Data(), gSystem->BaseName(f->GetName())); return nullptr; }
    TH1D *p = nullptr;
    if(fl.empty()) p = ((TH2*) H)->ProjectionX(Form("%s_p", name), 0, H->GetNbinsY() + 1);
    else for(int v : fl){ const int b = H->GetYaxis()->FindBin(v + 0.1); TH1D *q = ((TH2*) H)->ProjectionX(Form("%s_q%d", name, v), b, b);
                          if(!p){ p = q; p->SetName(Form("%s_p", name)); } else { p->Add(q); delete q; } }
    p->SetDirectory(nullptr);
    if(!s){ s = (TH1D*) p->Clone(Form("%s_raw", name)); s->SetDirectory(nullptr); } else s->Add(p);
    delete p;
  }
  TH1D *o = toEdges(s, name); delete s; return o;
}
std::vector<TString> slNames(const char *base, int s){   // s = 0 pp, 1..4 = C1..C4 -> ultraFine slices
  std::vector<TString> v;
  if(s == 0){ v.push_back(base); return v; }
  for(int i = pbc::slc[s-1][0]; i <= pbc::slc[s-1][1]; i++) v.push_back(Form("%s_C%d", base, i));
  return v;
}
TH2D* sum2(TFile *f, const std::vector<TString> &nm, const char *name){
  TH2D *s = nullptr;
  for(const TString &n : nm){ TH2D *h = (TH2D*) f->Get(n); if(!h){ printf("ERROR: %s missing in %s\n", n.Data(), gSystem->BaseName(f->GetName())); return nullptr; }
    if(!s){ s = (TH2D*) h->Clone(name); s->SetDirectory(nullptr); } else s->Add(h); }
  return s;
}
// inclusiveJetsPerZSys_PF.C unfold(): truth from the untruncated matrix, reco columns at or below the floor removed
TH1D* unfoldIncl(TH2D *r, TH1D *meas, int nIt, double floor, const char *name){
  TH1D *truth = r->ProjectionY(Form("%s_truth", name), 1, r->GetNbinsX()); truth->SetDirectory(nullptr);
  TH2D *rf = (TH2D*) r->Clone(Form("%s_rf", name)); rf->SetDirectory(nullptr);
  for(int ix = 0; ix <= rf->GetNbinsX() + 1; ix++){ if(rf->GetXaxis()->GetBinUpEdge(ix) > floor + 1e-6) continue;
    for(int iy = 0; iy <= rf->GetNbinsY() + 1; iy++){ rf->SetBinContent(ix, iy, 0.); rf->SetBinError(ix, iy, 0.); } }
  TH1D *mMC = rf->ProjectionX(Form("%s_mMC", name), 1, rf->GetNbinsY()); mMC->SetDirectory(nullptr);
  TH1D *m = (TH1D*) meas->Clone(Form("%s_meas", name)); m->SetDirectory(nullptr);
  for(int b = 0; b <= m->GetNbinsX() + 1; b++) if(m->GetXaxis()->GetBinUpEdge(b) <= floor + 1e-6){ m->SetBinContent(b, 0.); m->SetBinError(b, 0.); }
  RooUnfoldResponse ru(mMC, truth, rf, Form("%s_ru", name), "");
  RooUnfoldBayes ub(&ru, m, nIt); ub.SetVerbose(0);
  TH1D *u = (TH1D*) ub.Hunfold(); u->SetName(name); u->SetDirectory(nullptr);
  delete truth; delete rf; delete mMC; delete m;
  return u;
}
// native 5 GeV reco spectrum (all flavors) of a (pT, flavor) map, summed over names
TH1D* native(TFile *f, const std::vector<TString> &nm, const char *name){
  TH1D *s = nullptr;
  for(const TString &n : nm){ TH2 *H = (TH2*) f->Get(n); if(!H){ printf("ERROR: %s missing\n", n.Data()); return nullptr; }
    TH1D *p = H->ProjectionX(Form("%s_n", name), 0, H->GetNbinsY() + 1); p->SetDirectory(nullptr);
    if(!s){ s = (TH1D*) p->Clone(name); s->SetDirectory(nullptr); } else s->Add(p); delete p; }
  return s;
}
TH1D* divR(const TH1D *a, const TH1D *b, const char *name){   // relative errors in quadrature
  TH1D *r = (TH1D*) a->Clone(name); r->SetDirectory(nullptr);
  for(int i = 1; i <= r->GetNbinsX(); i++){
    const double x = a->GetBinContent(i), y = b->GetBinContent(i);
    if(x <= 0. || y <= 0.){ r->SetBinContent(i, 0.); r->SetBinError(i, 0.); continue; }
    r->SetBinContent(i, x/y); r->SetBinError(i, x/y*std::hypot(a->GetBinError(i)/x, b->GetBinError(i)/y));
  }
  return r;
}
bool rep(int b){ return bReportedBin(E[b-1], E[b]); }   // 80-200 GeV
// sum of named 2D maps over files (nullptr if any is missing)
TH2D* sumFiles(const std::vector<TFile*> &fs, const std::vector<TString> &nm, const char *name){
  TH2D *s = nullptr;
  for(TFile *f : fs) for(const TString &n : nm){ TH2D *h = (TH2D*) f->Get(n);
    if(!h){ printf("ERROR: %s missing in %s\n", n.Data(), gSystem->BaseName(f->GetName())); delete s; return nullptr; }
    if(!s){ s = (TH2D*) h->Clone(name); s->SetDirectory(nullptr); } else s->Add(h); }
  return s;
}
// gen-axis tag frequency of a tagged / all matched b response pair, on the chain's edges
TH1D* fFromResp(TH2D *tagged, TH2D *all, const char *name){
  TH1D *a = tagged->ProjectionY(Form("%s_t", name), 0, tagged->GetNbinsX() + 1), *b = all->ProjectionY(Form("%s_a", name), 0, all->GetNbinsX() + 1);
  a->SetDirectory(nullptr); b->SetDirectory(nullptr);
  TH1D *ta = toEdges(a, Form("%s_te", name)), *tb = toEdges(b, Form("%s_ae", name)); delete a; delete b;
  TH1D *f = (TH1D*) ta->Clone(name); f->SetDirectory(nullptr); f->Divide(ta, tb, 1., 1., "B"); delete ta; delete tb;
  return f;
}
} // namespace mcc

void mcClosureBJetFraction_PF(bool jerNominal = false, TString gsMode = "nat"){
  using namespace mcc; using namespace pbc; using namespace pcut;
  const double wp = 0.54, fitMax = 5.0;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  gsShift = 0.; gsMult = gsMode == "rel" ? 1.175 : 0.;
  if(gsMode != "nat" && gsMode != "rel"){ printf("ERROR: gsMode nat or rel\n"); return; }
  fakeSubPerEvt = false;
  setJetCollection("PFJets"); initPlotStyle();
  setCats(Form("cut%.2f", wp));
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  const TString tag = TString(jerNominal ? "_JERnom" : "") + (gsMode == "rel" ? "_gsRel" : "") + fitEngineTag();   // + _bin0p5 etc. (BJET_PTREL_BIN)
  printf("MC closure of the b-jet chain to the b-jet fraction%s: g->bb share %s, JER nominal smearing %s\n",
         tag.Data(), gsMode == "rel" ? "natural x 1.175" : "natural", jerNominal ? "ON" : "OFF");

  TFile *fPY = TFile::Open(Form("%s/%s", repo, mcName)), *fDJ = TFile::Open(Form("%s/%s", repo, Form(phFmt, "DiJet")));
  TFile *fCM = TFile::Open(scanCM), *fBpp = TFile::Open(respBpp), *fBaa = TFile::Open(respBaa), *fIpp = TFile::Open(respIpp), *fIaa = TFile::Open(respIaa);
  TFile *fDat = TFile::Open(Form("%s/%s", repo, dataPbPb));   // only for buildCls's data size (the purity is a ratio)
  for(int s = 0; s < pbc::NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  for(TFile *f : {fPY, fDJ, fCM, fBpp, fBaa, fIpp, fIaa, fDat, fS[0], fS[1], fS[2]}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  // ---------------- 2. purity fits on the pseudo-data, windows 80-300 GeV
  double pFit[NSY][NW] = {}, pFitE[NSY][NW] = {}, pFitTruth[NSY][NW] = {}, pFitEmc[NSY][NW] = {};   // pFitEmc: the error the figure uses (data's size)
  double pDJ[NSY][NW] = {}, pDJE[NSY][NW] = {}, pDJTruth[NSY][NW] = {};   // PbPb cross-check: DiJet as pseudo-data, error at DiJet's effective size
  const Model &M1 = models[0];
  {
    TFile *fPPd = TFile::Open(Form("%s/%s", repo, dataName));   // buildWindows fills a data slot; overwritten below
    if(!fPPd || !buildWindows(fPPd, fPY)) return;   // pp: PYTHIA templates; pseudo-data = their Asimov mixture
    double one[NF][KMAX]; for(int F = 0; F < NF; F++) for(int k = 0; k < KMAX; k++) one[F][k] = 1.;
    for(int w = 0; w < NW; w++){
      Win X = W[w]; double pd[KMAX][NPR] = {};   // asimov() fills j < nPR only
      const double tr = asimov(X, one, pd);
      for(int k = 0; k < K; k++) for(int j = 0; j < NPR; j++) X.d[k][j] = pd[k][j];
      X.nData = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < NPR; j++) X.nData += X.d[k][j];
      Win P = passWin(X); Result rT = fitWin(M1, P, P.d);
      const double f = (P.nData/X.nData)/X.t[0].eps[1];
      pFit[0][w] = rT.pur*f; pFitE[0][w] = rT.epur*f; pFitTruth[0][w] = tr; pFitEmc[0][w] = pFitE[0][w];
    }
  }
  // PbPb (since 2026-11-11, user): ASIMOV as in pp -- the template mixture at its natural flavor fractions, scaled to the
  // data's muon-tagged count, so the test is the fit's bias against the data's own precision (the DiJet pseudo-data have
  // only ~90-100 effective tagged jets at 80-120 GeV in 0-10%: pThat-weighted feed-in). DiJet kept as a cross-check.
  for(int c = 0; c < pbc::NC; c++) for(int w = 0; w < NW; w++){
    { Win X; double nEffB = 0.; if(!buildCls(fDat, c, w, X, nEffB)) return;
      double one[NF][KMAX]; for(int F = 0; F < NF; F++) for(int k = 0; k < KMAX; k++) one[F][k] = 1.;
      double pd[KMAX][NPR] = {};
      const double tr = asimov(X, one, pd);
      for(int k = 0; k < K; k++) for(int j = 0; j < NPR; j++) X.d[k][j] = pd[k][j];
      X.nData = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < NPR; j++) X.nData += X.d[k][j];
      Win P = passWin(X); Result rT = fitWin(M1, P, P.d);
      const double f = (P.nData/X.nData)/X.t[0].eps[1];
      pFit[c+1][w] = rT.pur*f; pFitE[c+1][w] = rT.epur*f; pFitTruth[c+1][w] = tr; pFitEmc[c+1][w] = pFitE[c+1][w]; }
    Win X; double nEffB = 0.; if(!buildCls(fDat, c, w, X, nEffB)) return;
    double ps[KMAX][NPR] = {}, pe[KMAX][NPR] = {};
    fillCounts(fS[0], names(h3, {"allJets"}, c), wLo[w], wHi[w], ps, pe);
    double nAll = 0., nPass = 0., vPass = 0.; for(int j = 0; j < NPR; j++){ nAll += ps[0][j] + ps[1][j]; nPass += ps[1][j]; vPass += pe[1][j]; }
    for(int k = 0; k < K; k++) for(int j = 0; j < NPR; j++) X.d[k][j] = ps[k][j]*X.nData/nAll;
    Win P = passWin(X); Result rT = fitWin(M1, P, P.d);
    const double f = (nPass/nAll)/X.t[0].eps[1];
    pDJ[c+1][w] = rT.pur*f; pDJTruth[c+1][w] = X.truthB;
    const double nEffPass = vPass > 0. ? nPass*nPass/vPass : 0.;   // as plotPurityClosure_CSVv2_PF.C: the fit error at DiJet's effective size
    pDJE[c+1][w] = nEffPass > 0. ? rT.epur*sqrt(P.nData/nEffPass)*f : 0.;
  }

  // ---------------- pp muon-tag frequency (step 4), the chain's recipe
  TH1D *fPP = nullptr;
  {
    TH2D *R = (TH2D*) fBpp->Get("h_matchedRecoJetPt_genJetPt_bJets");
    if(!R){ printf("ERROR: pp b response\n"); return; }
    TH1D *g = R->ProjectionY("fppTag_raw", 0, R->GetNbinsX() + 1); g->SetDirectory(nullptr);
    TH1D *tagB = toEdges(g, "fppTag"), *allB = flav(fBpp, {"h_inclGenJetPt_flavor"}, {-5, 5, 17}, "fppAll");
    fPP = (TH1D*) tagB->Clone("h_muTagFreq_pp"); fPP->SetDirectory(nullptr); fPP->Divide(tagB, allB, 1., 1., "B");
  }
  // NEW pp response (even + odd). pp f as correctMuonTagFrequency_caloJets_pp.C does for
  // the rescan: tagged matched gen b / ALL MATCHED gen b (its h_inclGenJetPt_flavor has unmatched weight outliers)
  std::vector<TFile*> fBppN;
  for(const TString &p : respBppNew){ TFile *f = TFile::Open(p); if(!f || f->IsZombie()){ printf("ERROR: %s\n", p.Data()); return; } fBppN.push_back(f); }
  TFile *fBaaN = TFile::Open(respBaaNew); if(!fBaaN || fBaaN->IsZombie()){ printf("ERROR: new P+H response\n"); return; }
  TH2D *RppN = sumFiles(fBppN, {"h_matchedRecoJetPt_genJetPt_bJets_muTagged"}, "RbN_pp"), *RppNall = sumFiles(fBppN, {"h_matchedRecoJetPt_genJetPt_bJets"}, "RbNall_pp");
  if(!RppN || !RppNall) return;
  TH1D *fPPN = fFromResp(RppN, RppNall, "h_muTagFreqNew_pp");

  TFile *out = nullptr;
  const TString outRoot = Form("%s/rootFiles/BJetPerZ_PFJets/mcClosure_bJetFraction_PF%s.root", repoD, tag.Data());
  gSystem->mkdir(gSystem->DirName(outRoot.Data()), true);
  out = TFile::Open(outRoot, "RECREATE");
  TFile *fHalf[2] = {TFile::Open(Form(halfFmt.Data(), "even")), TFile::Open(Form(halfFmt.Data(), "odd"))};
  if(!fHalf[0] || !fHalf[1]){ printf("ERROR: response halves\n"); return; }
  TH1D *hRh[NSY] = {nullptr}, *hRc[NSY] = {nullptr};
  TH1D *hRn[NSY] = {nullptr}, *hFn[NSY] = {nullptr}, *hRpNs[NSY] = {nullptr}, *hRbNs[NSY] = {nullptr};   // new responses
  TH1D *hFb[NSY], *hFg[NSY], *hRt[NSY], *hRp[NSY], *hRb[NSY], *hRi[NSY], *hRown[NSY], *hRf[NSY], *hRu[NSY];
  const std::vector<double> extE = bExtEdges(NE, E);

  for(int s = 0; s < NSY; s++){
    printf("\n===== %s =====\n", sysL[s]);
    TFile *fP = s == 0 ? fPY : fDJ;
    // ---- 1. pseudo-data
    TH1D *T  = flav(fP, slNames("h_inclRecoJetPt_inclRecoMuonTag_flavor", s), {}, Form("T_%s", sysT[s]));
    TH1D *Tb = flav(fP, slNames("h_inclRecoJetPt_inclRecoMuonTag_flavor", s), {-5, 5, 17}, Form("Tb_%s", sysT[s]));
    TH1D *Ttr = flav(fP, slNames("h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor", s), {}, Form("Ttr_%s", sysT[s]));
    TH1D *Gb = flav(fP, slNames("h_inclGenJetPt_flavor", s), {-5, 5, 17}, Form("Gb_%s", sysT[s]));
    TH1D *Ga = flav(fP, slNames("h_inclGenJetPt_flavor", s), {}, Form("Ga_%s", sysT[s]));
    if(!T || !Tb || !Ttr || !Gb || !Ga) return;
    TH1D *Ptrue = (TH1D*) Tb->Clone(Form("Ptrue_%s", sysT[s])); Ptrue->SetDirectory(nullptr); Ptrue->Divide(Tb, T, 1., 1., "B");
    // ---- 2. purity on the chain's edges
    TH1D *Puse = (TH1D*) Ptrue->Clone(Form("Pfit_%s", sysT[s])); Puse->SetDirectory(nullptr);
    printf("  purity (all muon-tagged jets): used = pseudo-data truth x Asimov fit / Asimov truth | Asimov fit / truth | %spseudo-data truth (no trigger) | trigger-on / no-trigger tagged jets\n", s > 0 ? "DiJet fit / truth (DiJet-size error) | " : "");
    for(int b = 1; b < NE; b++){
      int w = -1; for(int k = 0; k < NW; k++) if(fabs(E[b-1] - wLo[k]) < 1e-6) w = k;
      // the fit's relative bias (Asimov fit / Asimov truth) on the pseudo-data's true purity; buffer bins: the nearest window's
      const int wn = w >= 0 ? w : (E[b] <= wLo[0] + 1e-6 ? 0 : NW - 1);
      const double r = pFitTruth[s][wn] > 0. ? pFit[s][wn]/pFitTruth[s][wn] : 1., rE = pFitTruth[s][wn] > 0. ? pFitE[s][wn]/pFitTruth[s][wn] : 0.;
      Puse->SetBinContent(b, Ptrue->GetBinContent(b)*r); Puse->SetBinError(b, w >= 0 ? Ptrue->GetBinContent(b)*rE : 0.);
      printf("    %3.0f-%3.0f  %.3f +- %.3f | %s | %s%.3f | %.3f\n", E[b-1], E[b], Puse->GetBinContent(b), Puse->GetBinError(b),
             w >= 0 ? Form("%.3f +- %.3f", r, rE) : "      -      ",
             s > 0 ? (w >= 0 && pDJTruth[s][w] > 0. ? Form("%.3f +- %.3f | ", pDJ[s][w]/pDJTruth[s][w], pDJE[s][w]/pDJTruth[s][w]) : "      -       | ") : "",
             Ptrue->GetBinContent(b), T->GetBinContent(b) > 0. ? Ttr->GetBinContent(b)/T->GetBinContent(b) : 0.);
    }
    // ---- 3. b unfolding
    TH2D *R0 = s == 0 ? (TH2D*) fBpp->Get("h_matchedRecoJetPt_genJetPt_bJets") : (TH2D*) fBaa->Get(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d", s));
    if(!R0){ printf("ERROR: b response %s\n", sysT[s]); return; }
    TH2D *Rf = (TH2D*) R0->Clone(Form("Rb_%s", sysT[s])); Rf->SetDirectory(nullptr);
    clipResponseOutliers(Rf, 100., true, sysT[s]);
    if(jerNominal){ TH2D *sm = jerSmear::nominal(Rf, Form("RbJ_%s", sysT[s])); delete Rf; Rf = sm; }
    TH2D *Rx = rebin2DTo(Rf, extE, Form("RbX_%s", sysT[s]));
    const int N = s == 0 ? bNIterPP : bNIterPbPb[s-1];
    // purity as a number (no error): its fit error is at the DATA's size, not the MC's, and the truth shares the jets
    TH1D *P0 = (TH1D*) Puse->Clone(Form("P0_%s", sysT[s])), *Pt0 = (TH1D*) Ptrue->Clone(Form("Pt0_%s", sysT[s]));
    for(TH1D *h : {P0, Pt0}){ h->SetDirectory(nullptr); for(int b = 0; b <= NE; b++) h->SetBinError(b, 0.); }
    TH1D *mFit = (TH1D*) T->Clone(Form("measFit_%s", sysT[s])); mFit->SetDirectory(nullptr); mFit->Multiply(P0);
    TH1D *mTru = (TH1D*) T->Clone(Form("measTru_%s", sysT[s])); mTru->SetDirectory(nullptr); mTru->Multiply(Pt0);
    TH1D *Ufit = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(Rx, mFit, NE, E, bRecoFloorPF(), N, Form("Ufit_%s", sysT[s]));
    TH1D *Utru = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(Rx, mTru, NE, E, bRecoFloorPF(), N, Form("Utru_%s", sysT[s]));
    // ---- 4. tag frequency
    TH1D *f = (TH1D*) fPP->Clone(Form("muTagFreq_%s", sysT[s])); f->SetDirectory(nullptr);
    if(s > 0) f->Scale(muEffSim[s-1]/effMuPP);
    TH1D *fOwn = nullptr;   // the response sample's own f
    { TH1D *g = R0->ProjectionY(Form("fo_%s", sysT[s]), 0, R0->GetNbinsX() + 1); g->SetDirectory(nullptr);
      TH1D *tg = toEdges(g, Form("foT_%s", sysT[s])), *al = flav(s == 0 ? fBpp : fBaa, {s == 0 ? TString("h_inclGenJetPt_flavor") : TString(Form("h_inclGenJetPt_flavor_C%d", s))}, {-5, 5, 17}, Form("foA_%s", sysT[s]));
      fOwn = (TH1D*) tg->Clone(Form("muTagFreqOwn_%s", sysT[s])); fOwn->SetDirectory(nullptr); fOwn->Divide(tg, al, 1., 1., "B"); }
    TH1D *Bfit = (TH1D*) Ufit->Clone(Form("Bfit_%s", sysT[s])); Bfit->SetDirectory(nullptr);
    TH1D *Btru = (TH1D*) Utru->Clone(Form("Btru_%s", sysT[s])); Btru->SetDirectory(nullptr);
    for(int b = 1; b < NE; b++){ const double v = f->GetBinContent(b); if(v <= 0.) continue;   // f's stat: a common systematic in the chain, not here
      for(TH1D *h : {Bfit, Btru}){ h->SetBinContent(b, h->GetBinContent(b)/v); h->SetBinError(b, h->GetBinError(b)/v); } }
    TH1D *BtruOwn = (TH1D*) Utru->Clone(Form("BtruOwn_%s", sysT[s])); BtruOwn->SetDirectory(nullptr); BtruOwn->Divide(fOwn);
    // DIAGNOSTIC: the scan-based reco-muon-tag frequency (gen b jets with an analysis reco-muon tag / all gen b jets,
    // h_inclGenJetPt_inclRecoMuonTag_flavor, the chain's former "scanRecoTag") of the pseudo-data scan and of the response scan
    TH1D *fPs = nullptr, *fRs = nullptr;
    { TH1D *a = flav(fP, slNames("h_inclGenJetPt_inclRecoMuonTag_flavor", s), {-5, 5, 17}, Form("fPsT_%s", sysT[s]));
      fPs = (TH1D*) a->Clone(Form("muTagFreqScanPseudo_%s", sysT[s])); fPs->SetDirectory(nullptr); fPs->Divide(a, Gb, 1., 1., "B");
      TFile *fr = s == 0 ? fBpp : fBaa; const TString sf = s == 0 ? "" : Form("_C%d", s);
      TH1D *t2 = flav(fr, {"h_inclGenJetPt_inclRecoMuonTag_flavor" + sf}, {-5, 5, 17}, Form("fRsT_%s", sysT[s])), *a2 = flav(fr, {"h_inclGenJetPt_flavor" + sf}, {-5, 5, 17}, Form("fRsA_%s", sysT[s]));
      fRs = (TH1D*) t2->Clone(Form("muTagFreqScanResp_%s", sysT[s])); fRs->SetDirectory(nullptr); fRs->Divide(t2, a2, 1., 1., "B"); }
    TH1D *BtruPs = (TH1D*) Utru->Clone(Form("BtruPs_%s", sysT[s])); BtruPs->SetDirectory(nullptr); BtruPs->Divide(fPs);
    // ---- 3'/4'. b unfolding + tag frequency with the NEW (2026-11-12, analysis-tag) responses
    auto unfB = [&](TH2D *R, const char *lab, TH1D *&uF, TH1D *&uT){
      TH2D *c = (TH2D*) R->Clone(Form("Rc%s_%s", lab, sysT[s])); c->SetDirectory(nullptr);
      clipResponseOutliers(c, 100., true, Form("%s new%s", sysT[s], lab));
      if(jerNominal){ TH2D *sm = jerSmear::nominal(c, Form("RcJ%s_%s", lab, sysT[s])); delete c; c = sm; }
      TH2D *x = rebin2DTo(c, extE, Form("RcX%s_%s", lab, sysT[s]));
      uF = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(x, mFit, NE, E, bRecoFloorPF(), N, Form("UfitN%s_%s", lab, sysT[s]));
      uT = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(x, mTru, NE, E, bRecoFloorPF(), N, Form("UtruN%s_%s", lab, sysT[s]));
    };
    // NEW RESPONSES: pp the new response and its own f; PbPb the new P+H DiJet response with f = new f_pp x muEff / 0.9708
    TH2D *RN = RppN; TH1D *fOwnN = fPPN;
    if(s > 0){
      std::vector<TString> tn, an;
      for(int i = pbc::slc[s-1][0]; i <= pbc::slc[s-1][1]; i++){ tn.push_back(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", i)); an.push_back(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d", i)); }
      RN = sumFiles({fBaaN}, tn, Form("RbN_%s", sysT[s])); TH2D *An = sumFiles({fBaaN}, an, Form("RbNall_%s", sysT[s]));
      if(!RN || !An) return;
      fOwnN = fFromResp(RN, An, Form("h_muTagFreqOwnNew_%s", sysT[s]));
    }
    TH1D *fN = (TH1D*) fPPN->Clone(Form("muTagFreqNew_%s", sysT[s])); fN->SetDirectory(nullptr);
    if(s > 0) fN->Scale(muEffSim[s-1]/effMuPP);   // the chain's PbPb transfer, f_pp x muEff / 0.9708
    TH1D *UfitN = nullptr, *UtruN = nullptr;
    unfB(RN, "", UfitN, UtruN);
    TH1D *BfitN = divR(UfitN, fN, Form("BfitN_%s", sysT[s])), *BtruN = divR(UtruN, fN, Form("BtruN_%s", sysT[s]));
    for(int b = 1; b < NE; b++){ BfitN->SetBinError(b, UfitN->GetBinError(b)/std::max(fN->GetBinContent(b), 1e-12)); BtruN->SetBinError(b, UtruN->GetBinError(b)/std::max(fN->GetBinContent(b), 1e-12)); }   // f's stat as above: not here
    TH1D *hRbN = divR(BtruN, Gb, Form("h_R_bUnfNew_%s", sysT[s]));
    TH1D *hRbNown = divR(UtruN, fOwnN, Form("h_R_bUnfNewOwnF_tmp_%s", sysT[s])); { TH1D *t = divR(hRbNown, Gb, Form("h_R_bUnfNewOwnF_%s", sysT[s])); delete hRbNown; hRbNown = t; }
    TH1D *hRpN = divR(BfitN, BtruN, Form("h_R_purNew_%s", sysT[s]));
    // ---- 5. inclusive
    TH2D *RI = s == 0 ? (TH2D*) ((TH2D*) fIpp->Get("h_matchedRecoJetPt_genJetPt_allJets"))->Clone("RI_pp") : sum2(fIaa, slNames("h_matchedRecoJetPt_genJetPt_allJets", s), Form("RI_%s", sysT[s]));
    if(!RI){ printf("ERROR: inclusive response %s\n", sysT[s]); return; }
    RI->SetDirectory(nullptr);
    if(jerNominal){ TH2D *sm = jerSmear::nominal(RI, Form("RIJ_%s", sysT[s])); delete RI; RI = sm; }
    TH1D *Ipl = native(fP, slNames("h_inclRecoJetPt_flavor", s), Form("Ipl_%s", sysT[s]));
    TH1D *UIpl = toEdges(unfoldIncl(RI, Ipl, nIterIncl[s], inclFloor, Form("UIplN_%s", sysT[s])), Form("UIpl_%s", sysT[s]));
    TH1D *RIpl = divR(UIpl, Ga, Form("RIpl_%s", sysT[s])), *RIcm = nullptr;
    if(s > 0){
      TH1D *Icm = native(fCM, slNames("h_inclRecoJetPt_flavor", s), Form("Icm_%s", sysT[s]));
      TH1D *Gcm = flav(fCM, slNames("h_inclGenJetPt_flavor", s), {}, Form("Gcm_%s", sysT[s]));
      TH1D *UIcm = toEdges(unfoldIncl(RI, Icm, nIterIncl[s], inclFloor, Form("UIcmN_%s", sysT[s])), Form("UIcm_%s", sysT[s]));
      RIcm = divR(UIcm, Gcm, Form("RIcm_%s", sysT[s]));
    }
    // PbPb: the data's stitched spectrum in MC -- calo-matched reco below the MinBias -> Jet80 switch, plain-PF above,
    // the calo-matched sample normalized to the plain one by the gen jets over 100-300 GeV (the ideal stitch factor),
    // unfolded once with the chain's calo-matched response, against the plain sample's gen jets
    TH1D *RIn = nullptr;
    if(s == 0){ RIn = (TH1D*) RIpl->Clone(Form("h_R_incl_%s", sysT[s])); RIn->SetDirectory(nullptr); }
    else {
      TH1D *Icm = native(fCM, slNames("h_inclRecoJetPt_flavor", s), Form("IcmS_%s", sysT[s]));
      TH1D *Gpl5 = native(fP, slNames("h_inclGenJetPt_flavor", s), Form("Gpl5_%s", sysT[s])), *Gcm5 = native(fCM, slNames("h_inclGenJetPt_flavor", s), Form("Gcm5_%s", sysT[s]));
      const double k = Gpl5->Integral(Gpl5->FindBin(100.01), Gpl5->FindBin(299.99))/Gcm5->Integral(Gcm5->FindBin(100.01), Gcm5->FindBin(299.99));
      TH1D *Ist = (TH1D*) Ipl->Clone(Form("Ist_%s", sysT[s])); Ist->SetDirectory(nullptr);
      for(int i = 1; i <= Ist->GetNbinsX(); i++) if(Ist->GetBinCenter(i) < tsJ80Lo[s]){ Ist->SetBinContent(i, k*Icm->GetBinContent(i)); Ist->SetBinError(i, k*Icm->GetBinError(i)); }
      TH1D *UIst = toEdges(unfoldIncl(RI, Ist, nIterIncl[s], inclFloor, Form("UIstN_%s", sysT[s])), Form("UIst_%s", sysT[s]));
      RIn = divR(UIst, Ga, Form("h_R_incl_%s", sysT[s]));
      printf("  inclusive pseudo-data: calo-matched P+H x %.4g below %.0f GeV, plain P+H above\n", k, tsJ80Lo[s]);
    }
    // ---- fractions and ratios
    TH1D *Ich = (TH1D*) Ga->Clone(Form("Ichain_%s", sysT[s])); Ich->SetDirectory(nullptr);
    for(int b = 1; b < NE; b++){ Ich->SetBinContent(b, Ga->GetBinContent(b)*RIn->GetBinContent(b)); Ich->SetBinError(b, Ga->GetBinContent(b)*RIn->GetBinError(b)); }
    hFb[s] = divR(Bfit, Ich, Form("h_fb_chain_%s", sysT[s])); hFg[s] = (TH1D*) Gb->Clone(Form("h_fb_gen_%s", sysT[s])); hFg[s]->SetDirectory(nullptr); hFg[s]->Divide(Gb, Ga, 1., 1., "B");
    hRt[s] = divR(hFb[s], hFg[s], Form("h_R_total_%s", sysT[s]));
    hRp[s] = divR(Bfit, Btru, Form("h_R_pur_%s", sysT[s]));
    hRb[s] = divR(Btru, Gb, Form("h_R_bUnf_%s", sysT[s]));
    hRi[s] = RIn;
    hRown[s] = divR(BtruOwn, Gb, Form("h_R_bOwnF_%s", sysT[s]));
    hRu[s] = divR(BtruPs, Gb, Form("h_R_unf_%s", sysT[s]));   // unfolding with the pseudo-data sample's own tag frequency
    hRf[s] = (TH1D*) fPs->Clone(Form("h_R_tagFreq_%s", sysT[s])); hRf[s]->SetDirectory(nullptr);   // B ~ 1/f: f(pseudo) / f(chain)
    for(int b = 1; b < NE; b++){ const double v = f->GetBinContent(b); hRf[s]->SetBinContent(b, v > 0. ? fPs->GetBinContent(b)/v : 0.); hRf[s]->SetBinError(b, 0.); }
    TH1D *hRps = hRu[s];
    // definition-consistent b unfolding + tag frequency, independent halves (PbPb; both directions, averaged)
    double rh[2][NE] = {};
    if(s > 0) for(int d = 0; d < 2; d++){
      TFile *fr = fHalf[d], *fp = fHalf[1 - d];
      TH2D *Re = sum2(fr, slNames("h_matchedRecoJetPt_genJetPt_bJets", s), Form("ReH%d_%s", d, sysT[s])), *Ro = sum2(fp, slNames("h_matchedRecoJetPt_genJetPt_bJets", s), Form("RoH%d_%s", d, sysT[s]));
      // slNames gives <base>_C<i>; the tagged matrices are <base>_C<i>_muTagged
      delete Re; delete Ro; Re = nullptr; Ro = nullptr;
      for(int i = pbc::slc[s-1][0]; i <= pbc::slc[s-1][1]; i++){
        TH2D *a = (TH2D*) fr->Get(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", i)), *b = (TH2D*) fp->Get(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", i));
        if(!a || !b){ printf("ERROR: tagged b matrix slice %d in the halves\n", i); return; }
        if(!Re){ Re = (TH2D*) a->Clone(Form("ReH%d_%s", d, sysT[s])); Re->SetDirectory(nullptr); Ro = (TH2D*) b->Clone(Form("RoH%d_%s", d, sysT[s])); Ro->SetDirectory(nullptr); }
        else { Re->Add(a); Ro->Add(b); }
      }
      TH1D *fE = nullptr;
      { TH1D *g = Re->ProjectionY(Form("fEg%d_%s", d, sysT[s]), 0, Re->GetNbinsX() + 1); g->SetDirectory(nullptr);
        TH1D *t = toEdges(g, Form("fEt%d_%s", d, sysT[s])), *a = flav(fr, slNames("h_inclGenJetPt_flavor", s), {-5, 5, 17}, Form("fEa%d_%s", d, sysT[s]));
        fE = (TH1D*) t->Clone(Form("fE%d_%s", d, sysT[s])); fE->SetDirectory(nullptr); fE->Divide(t, a, 1., 1., "B"); }
      TH1D *pdo = nullptr; { TH1D *x = Ro->ProjectionX(Form("pdx%d_%s", d, sysT[s]), 0, Ro->GetNbinsY() + 1); x->SetDirectory(nullptr); pdo = toEdges(x, Form("pdo%d_%s", d, sysT[s])); }
      TH1D *Gbo = flav(fp, slNames("h_inclGenJetPt_flavor", s), {-5, 5, 17}, Form("Gbo%d_%s", d, sysT[s]));
      clipResponseOutliers(Re, 100., false, sysT[s]);
      if(jerNominal){ TH2D *sm = jerSmear::nominal(Re, Form("ReJ%d_%s", d, sysT[s])); delete Re; Re = sm; }
      TH2D *ReX = rebin2DTo(Re, extE, Form("ReX%d_%s", d, sysT[s]));
      TH1D *Uh = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(ReX, pdo, NE, E, bRecoFloorPF(), bNIterPbPb[s-1], Form("Uh%d_%s", d, sysT[s]));
      for(int b = 1; b < NE; b++) rh[d][b] = (fE->GetBinContent(b) > 0. && Gbo->GetBinContent(b) > 0.) ? Uh->GetBinContent(b)/fE->GetBinContent(b)/Gbo->GetBinContent(b) : 0.;
    }
    if(s > 0){ hRh[s] = (TH1D*) Gb->Clone(Form("h_R_unfHalves_%s", sysT[s])); hRh[s]->SetDirectory(nullptr); hRh[s]->Reset();
      for(int b = 1; b < NE; b++){ hRh[s]->SetBinContent(b, 0.5*(rh[0][b] + rh[1][b])); hRh[s]->SetBinError(b, 0.5*fabs(rh[0][b] - rh[1][b])); }
      printf("  b unfolding + f, analysis-tag response halves (even->odd | odd->even):");
      for(int b = 1; b < NE; b++) if(rep(b)) printf("  %3.0f-%3.0f %.3f | %.3f", E[b-1], E[b], rh[0][b], rh[1][b]); printf("\n"); }
    for(int b = 1; b < NE; b++){   // the purity fit's precision at the DATA's size (Asimov, every system)
      int w = -1; for(int k = 0; k < NW; k++) if(fabs(E[b-1] - wLo[k]) < 1e-6) w = k;
      hRp[s]->SetBinError(b, w >= 0 && pFit[s][w] > 0. ? hRp[s]->GetBinContent(b)*pFitEmc[s][w]/pFit[s][w] : 0.); }
    // CONSISTENT closure: the same purity and inclusive, the b unfolding + f with a response of the SAME muon tag as the
    // pseudo-data -- PbPb the analysis-tag halves; pp has no analysis-tag response yet, so the February response with
    // the pseudo-data sample's own f (h_inclGenJetPt_inclRecoMuonTag_flavor)
    TH1D *Ru = s > 0 ? hRh[s] : hRu[s];
    hRc[s] = (TH1D*) hRt[s]->Clone(Form("h_R_consistent_%s", sysT[s])); hRc[s]->SetDirectory(nullptr);
    for(int b = 1; b < NE; b++){
      const double p_ = hRp[s]->GetBinContent(b), u = Ru->GetBinContent(b), i_ = RIn->GetBinContent(b);
      if(p_ <= 0. || u <= 0. || i_ <= 0.){ hRc[s]->SetBinContent(b, 0.); hRc[s]->SetBinError(b, 0.); continue; }
      const double v = p_*u/i_;
      hRc[s]->SetBinContent(b, v);
      hRc[s]->SetBinError(b, v*sqrt(pow(hRp[s]->GetBinError(b)/p_, 2) + pow((s > 0 ? Ru->GetBinError(b) : 0.)/u, 2) + pow(RIn->GetBinError(b)/i_, 2)));
    }
    printf("  b unfolding N = %d, floor %.0f%s; inclusive N = %d, floor %.0f\n", N, bRecoFloorPF(), jerNominal ? ", JER x1.10" : "", nIterIncl[s], inclFloor);
    printf("  CONSISTENT closure (purity x b unfolding with a same-tag response / inclusive):");
    for(int b = 1; b < NE; b++) if(rep(b)) printf("  %3.0f-%3.0f %.3f +- %.3f", E[b-1], E[b], hRc[s]->GetBinContent(b), hRc[s]->GetBinError(b)); printf("\n");
    printf("  bin       f_b gen   f_b chain  | R_total | R_pur  R_bUnf  R_incl%s | f: chain  resp.own  scan(resp)  scan(pseudo) | R_bUnf with f resp.own, scan(pseudo)\n", s > 0 ? " (stitched; plain | calo-matched alone)" : "");
    for(int b = 1; b < NE; b++){ if(!rep(b)) continue;
      printf("  %3.0f-%3.0f  %6.3f%%  %6.3f%%   | %.3f +- %.3f | %.3f  %.3f  %.3f", E[b-1], E[b], 100.*hFg[s]->GetBinContent(b), 100.*hFb[s]->GetBinContent(b),
             hRt[s]->GetBinContent(b), hRt[s]->GetBinError(b), hRp[s]->GetBinContent(b), hRb[s]->GetBinContent(b), hRi[s]->GetBinContent(b));
      if(RIcm) printf(" (%.3f | %.3f)", RIpl->GetBinContent(b), RIcm->GetBinContent(b));
      printf(" | %.4f  %.4f  %.4f  %.4f | %.3f  %.3f\n", f->GetBinContent(b), fOwn->GetBinContent(b), fRs->GetBinContent(b), fPs->GetBinContent(b), hRown[s]->GetBinContent(b), hRps->GetBinContent(b));
    }
    // NEW-RESPONSE CHAIN (the closure of the chain with the 2026-11-12 responses): R = R_pur x R_bUnf / R_incl, each
    // uncertainty: purity fit at the data's size (Asimov), unfolded tagged b and inclusive at MC statistics, in quadrature
    for(int b = 1; b < NE; b++){ int w = -1; for(int k = 0; k < NW; k++) if(fabs(E[b-1] - wLo[k]) < 1e-6) w = k;
      hRpN->SetBinError(b, w >= 0 && pFit[s][w] > 0. ? hRpN->GetBinContent(b)*pFitEmc[s][w]/pFit[s][w] : 0.); }
    hRn[s] = (TH1D*) hRt[s]->Clone(Form("h_R_newResp_%s", sysT[s])); hRn[s]->SetDirectory(nullptr);
    hFn[s] = (TH1D*) hFg[s]->Clone(Form("h_fb_chainNew_%s", sysT[s])); hFn[s]->SetDirectory(nullptr);
    hRpNs[s] = hRpN; hRbNs[s] = hRbN;
    for(int b = 1; b < NE; b++){
      const double p_ = hRpN->GetBinContent(b), u = hRbN->GetBinContent(b), i_ = RIn->GetBinContent(b);
      if(p_ <= 0. || u <= 0. || i_ <= 0.){ hRn[s]->SetBinContent(b, 0.); hRn[s]->SetBinError(b, 0.); hFn[s]->SetBinContent(b, 0.); hFn[s]->SetBinError(b, 0.); continue; }
      const double v = p_*u/i_, e = v*sqrt(pow(hRpN->GetBinError(b)/p_, 2) + pow(hRbN->GetBinError(b)/u, 2) + pow(RIn->GetBinError(b)/i_, 2));
      hRn[s]->SetBinContent(b, v); hRn[s]->SetBinError(b, e);
      hFn[s]->SetBinContent(b, v*hFg[s]->GetBinContent(b)); hFn[s]->SetBinError(b, e*hFg[s]->GetBinContent(b));
    }
    printf("  NEW RESPONSES (%s): chain / truth = R_pur x R_bUnf / R_incl\n", s > 0 ? "2026-11-12 analysis-tag P+H DiJet response, f = new f_pp x muEff / 0.9708" : "2026-11-12 analysis-tag response, even + odd");
    printf("  bin      | R_total        | R_pur  R_bUnf  R_incl | R_bUnf with f: own  pseudo | f: chain  own  scan(pseudo)\n");
    for(int b = 1; b < NE; b++){ if(!rep(b)) continue;
      printf("  %3.0f-%3.0f  | %.3f +- %.3f | %.3f  %.3f  %.3f | %.3f", E[b-1], E[b], hRn[s]->GetBinContent(b), hRn[s]->GetBinError(b),
             hRpN->GetBinContent(b), hRbN->GetBinContent(b), RIn->GetBinContent(b), hRbNown->GetBinContent(b));
      printf("  %.3f", fPs->GetBinContent(b) > 0. ? hRbN->GetBinContent(b)*fN->GetBinContent(b)/fPs->GetBinContent(b) : 0.);
      printf(" | %.4f  %.4f  %.4f\n", fN->GetBinContent(b), fOwnN->GetBinContent(b), fPs->GetBinContent(b));
    }
    out->cd(); for(TH1D *h : {T, Ttr, Ptrue, Puse, Gb, Ga, Ufit, Utru, f, fOwn, Bfit, Btru, hFb[s], hFg[s], hRt[s], hRp[s], hRb[s], hRi[s], hRown[s], hRf[s], hRu[s], hRc[s], fPs, fRs, RIpl,
                               fN, fOwnN, UfitN, UtruN, hRpN, hRbN, hRbNown, hRn[s], hFn[s]}) h->Write();
    if(hRh[s]) hRh[s]->Write();
    if(RIcm) RIcm->Write();
  }
  { out->cd(); TNamed info("info", Form("MC closure of the PF b-jet chain to the b-jet fraction (mcClosureBJetFraction_PF.C): pseudo-data %s (pp), %s (PbPb); g->bb %s; JER nominal %s; R_total = R_pur x R_bUnf / R_incl, R_bUnf = R_tagFreq x R_unf",
                                         mcName, Form(phFmt, "DiJet"), gsMode.Data(), jerNominal ? "on" : "off")); info.Write(); }
  out->Close();

  // ---------------- figure: pp, 50-80 ... 0-10%; b fraction over the closure ratios
  const int NCOL = 5, col2sys[NCOL] = {0, 4, 3, 2, 1};
  const char *colName[NCOL] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  TCanvas *cv = new TCanvas("cvMC", "", 2300, 1150);
  const double lm = 0.06, rm = 0.01, bm = 0.13, tm = 0.08;
  GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
  const double inner = 1. - bm - tm, yS = bm + 0.50*inner;
  auto clip = [&](TH1D *h, const char *n){ TH1D *o = (TH1D*) h->Clone(n); o->SetDirectory(nullptr); for(int b = 1; b < NE; b++) if(!rep(b) || o->GetBinContent(b) <= 0.){ o->SetBinContent(b, -999.); o->SetBinError(b, 0.); } return o; };
  TLegend *lgT = nullptr, *lgB = nullptr;
  for(int p = 0; p < NCOL; p++){
    const int s = col2sys[p];
    TPad *pt = g.at(p, 0), *pb = g.at(p, 1);
    const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
    pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
    pt->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., 5.0); g.styleFrame(fr, p, 0, 0.05);
    fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(p == 0 ? 0.065 : 0.); fr->GetYaxis()->SetNdivisions(505);
    TH1D *gen = clip(hFg[s], Form("dg%d", p)), *chn = clip(hFb[s], Form("dc%d", p)), *cns = clip(hFg[s], Form("dk%d", p));
    for(int b = 1; b < NE; b++) if(cns->GetBinContent(b) > 0. && hFn[s]->GetBinContent(b) > 0.){
      cns->SetBinContent(b, hFn[s]->GetBinContent(b)); cns->SetBinError(b, hFn[s]->GetBinError(b)); }
    gen->Scale(100.); chn->Scale(100.); cns->Scale(100.);
    for(int b = 1; b < NE; b++) if(gen->GetBinContent(b) < 0.){ gen->SetBinContent(b, -999.); chn->SetBinContent(b, -999.); cns->SetBinContent(b, -999.); }
    for(int b = 1; b < NE; b++) chn->SetBinError(b, 0.);
    styleLine(gen, "#8C8C8C", 4); gen->SetLineStyle(7); gen->Draw("HIST SAME");
    styleH(chn, hexData, markOpenCircle, 2.2); chn->SetLineWidth(3); chn->Draw("P X0 SAME");
    styleH(cns, hexData, markFilledCircle, 2.4); cns->SetLineWidth(3); cns->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
    g.text(p, 0, 0.09, colName[p], 0.075, 62);
    if(p == 0){   // legends inside the left-most panels, below the points
      lgT = makeLegend(g.frameLeft(0) + 0.05, 0.05, 0.97, 0.40, 0.058);
      lgT->AddEntry(cns, "analysis #mu tag", "pe"); lgT->AddEntry(chn, "jet-tree #mu tag", "p"); lgT->AddEntry(gen, "MC truth", "l"); lgT->Draw(); }
    pb->cd();
    TH1F *fr2 = gPad->DrawFrame(80., 0.4, 200., 1.6); g.styleFrame(fr2, p, 1, 0.07);
    fr2->GetYaxis()->SetLabelSize(p == 0 ? 0.065 : 0.); fr2->GetXaxis()->SetLabelSize(0.065); fr2->GetYaxis()->SetNdivisions(505); fr2->GetXaxis()->SetTickLength(0.05);
    TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->SetLineColor(kGray + 2); u->Draw();
    TH1D *rT = clip(hRt[s], Form("rt%d", p)), *rC = clip(hRn[s], Form("rc%d", p)), *rP = clip(hRpNs[s], Form("rp%d", p)), *rB = clip(hRbNs[s], Form("rb%d", p)), *rI = clip(hRi[s], Form("ri%d", p));
    TH1D *rIinv = (TH1D*) rI->Clone(Form("rii%d", p)); rIinv->SetDirectory(nullptr);
    for(int b = 1; b < NE; b++) if(rI->GetBinContent(b) > 0.){ rIinv->SetBinContent(b, 1./rI->GetBinContent(b)); rIinv->SetBinError(b, 0.); }
    for(int b = 1; b < NE; b++) rT->SetBinError(b, 0.);
    for(int b = 1; b < NE; b++){ rP->SetBinError(b, 0.); rB->SetBinError(b, 0.); }   // components: central values; the uncertainty is on the total
    styleH(rP, okabeHex[1], markFilledSquare, 1.9);  rP->SetLineWidth(3); rP->Draw("P X0 SAME");
    styleH(rB, okabeHex[5], markFilledDiamond, 2.6); rB->SetLineWidth(3); rB->Draw("P X0 SAME");
    styleH(rIinv, okabeHex[3], markCross, 2.3); rIinv->SetLineWidth(3); rIinv->Draw("P X0 SAME");
    styleH(rT, hexData, markOpenCircle, 2.2); rT->SetLineWidth(3); rT->Draw("P X0 SAME");
    styleH(rC, hexData, markFilledCircle, 2.4); rC->SetLineWidth(3); rC->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
    if(p == 0){   // y 0.4-0.9 is empty in pp (its points sit at 0.95-1.01)
      lgB = makeLegend(g.frameLeft(0) + 0.05, g.frameBottom(1) + 0.02, 0.97, g.frameBottom(1) + 0.02 + 0.31, 0.046);
      lgB->AddEntry(rC, "analysis #mu tag", "pe"); lgB->AddEntry(rP, "purity fit", "p");
      lgB->AddEntry(rB, "b unfolding", "p"); lgB->AddEntry(rIinv, "1 / inclusive unfolding", "p"); lgB->AddEntry(rT, "jet-tree #mu tag", "p"); lgB->Draw(); }
  }
  cv->cd();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.015, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b jets / inclusive jets (%)"); a.DrawLatex(0.016, yS - 0.01, "chain / truth");
  g.cmsLabel(cv, "Simulation Internal", Form("b-jet chain on MC: PYTHIA (pp), PYTHIA+HYDJET (PbPb)%s%s", gsMode == "rel" ? ", g#rightarrowb#bar{b} #times 1.175" : "", jerNominal ? ", JER #times 1.10" : ""), 1.2);
  const TString figDir = Form("%s/figures/bJetsPerZ_PFJets_mcClosure/", repoD); gSystem->mkdir(figDir, true);
  savePdfTight(cv, figDir + "bJetFraction_mcClosure_PF" + tag + ".pdf");
  printf("\nwrote %s and %sbJetFraction_mcClosure_PF%s.pdf\n", outRoot.Data(), figDir.Data(), tag.Data());
}
