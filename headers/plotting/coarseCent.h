#pragma once
// Coarse centrality classes and the fine-slice sums that build them.
//
// This mapping was duplicated in 31 macros before this header existed. Two
// forms were in use and both are kept, because both are correct for their
// callers:
//
//   NCoarse = 4   classes only:              0-10, 10-30, 30-50, 50-80
//   NCoarse5 = 5  inclusive bin prepended:   0-80 (from the input's own C0),
//                                            then the four above
//
// The 5-form's first entry maps to slice 0, i.e. the scan's own inclusive
// histogram, NOT a sum of slices 1-16. Those differ: C0 is filled for every
// event, while slices 1-16 cover only the hiBin range the centrality binning
// spans. Summing 1-16 to make an inclusive bin is a real (and silent) error.
//
// Slice indices refer to the ultraFine (5%) binning, NCentralityIndices = 17.
// A 4CentBins scan has 5 slices and this mapping does NOT apply to it -- check
// how many h_vz_C* keys a file carries before trusting a coarse merge.

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"

// Not const since 2026-10-15: setCoarseSchemeATLAS() below swaps in the ATLAS
// classes. Nothing changes unless a macro calls it.
const int   NCoarse = 4;
int         coarseSliceLo[NCoarse] = { 1,  3,  7, 11};
int         coarseSliceHi[NCoarse] = { 2,  6, 10, 16};
const char *coarseLabel[NCoarse]   = { "0-10%", "10-30%", "30-50%", "50-80%" };
const char *coarseTag[NCoarse]     = { "0to10pct", "10to30pct", "30to50pct", "50to80pct" };
int         coarseHiBinLo[NCoarse] = {  0,  20,  60, 100};
int         coarseHiBinHi[NCoarse] = { 20,  60, 100, 160};

const int   NCoarse5 = 5;
const int   coarseSliceLo5[NCoarse5] = { 0,  1,  3,  7, 11};
const int   coarseSliceHi5[NCoarse5] = { 0,  2,  6, 10, 16};
const char *coarseLabel5[NCoarse5]   = { "0-80% (incl.)", "0-10%", "10-30%", "30-50%", "50-80%" };

// Events in a coarse class. vzBase selects the denominator:
//   "h_vz"            all events        -- for ungated numerators
//   "h_vz_triggerOn"  triggered events  -- for numerators gated on
//                                          evtTriggerDecision
//
// Getting this pairing wrong is the single easiest mistake in this codebase:
// h_vz is filled before evtTriggerDecision is even computed, so a gated
// numerator over h_vz understates the rate by the trigger fraction -- which is
// itself strongly centrality dependent (0.120 in 0-10% down to 0.025 in
// 50-80%), so it does not even cancel in a ratio across classes.
//
// Caveat on h_vz_triggerOn: it is filled on the raw bit HLT_HIL3Mu12_v1 == 1,
// while evtTriggerDecision additionally requires a non-zero prescale via
// triggerIsOn(). It is therefore a slight overestimate of the true denominator.
//
// Returns -1 if any slice is missing -- a partial sum would be silently wrong.
inline double coarseEvents(TFile *f, int lo, int hi, const char *vzBase = "h_vz")
{
  double n = 0.;
  for(int si = lo; si <= hi; si++){
    TH1D *h = nullptr;
    f->GetObject(Form("%s_C%d", vzBase, si), h);
    if(!h) return -1.;
    n += h->Integral();
  }
  return n;
}
inline double coarseEvents(TFile *f, int ci, const char *vzBase = "h_vz")
{ return coarseEvents(f, coarseSliceLo[ci], coarseSliceHi[ci], vzBase); }

// Sum a TH1/TH2 over a coarse class. Returns nullptr if ANY slice is missing,
// rather than a partial sum that would be mis-normalised against a complete
// event count. Caller owns the result (SetDirectory(nullptr) is applied).
//
// tag only has to make the returned histogram's name unique within the macro;
// ROOT will warn about duplicate names otherwise.
inline TH2D* coarseSum2(TFile *f, const char *base, int ci, const char *tag)
{
  TH2D *s = nullptr;
  for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){
    TH2D *h = nullptr;
    f->GetObject(Form("%s_C%d", base, si), h);
    if(!h){ if(s) delete s; return nullptr; }
    if(!s){ s = (TH2D*) h->Clone(Form("cs2_%s_%s_%d", base, tag, ci)); s->SetDirectory(nullptr); }
    else s->Add(h);
  }
  return s;
}
inline TH1D* coarseSum1(TFile *f, const char *base, int ci, const char *tag)
{
  TH1D *s = nullptr;
  for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){
    TH1D *h = nullptr;
    f->GetObject(Form("%s_C%d", base, si), h);
    if(!h){ if(s) delete s; return nullptr; }
    if(!s){ s = (TH1D*) h->Clone(Form("cs1_%s_%s_%d", base, tag, ci)); s->SetDirectory(nullptr); }
    else s->Add(h);
  }
  return s;
}

// Project the X axis of a summed TH2 in a Y (usually jet pT) window.
//
// FindBin on the low edge is right; on the high edge it returns the bin that
// STARTS at hi, which must be excluded -- hence the epsilon offsets. Getting
// this wrong silently widens every window by one bin.
inline TH1D* projectY(TH2D *h, double lo, double hi, const char *name)
{
  int b1 = h->GetYaxis()->FindBin(lo + 1e-6);
  int b2 = h->GetYaxis()->FindBin(hi - 1e-6);
  TH1D *p = h->ProjectionX(name, b1, b2);
  p->SetDirectory(nullptr);
  return p;
}

// ---- ATLAS centrality classes (2026-10-15) ----------------------------------------
// setCoarseSchemeATLAS(fData) makes "class ci" mean, in every helper above and in
// any macro looping over coarseSliceLo/Hi:
//   C1 = 0-20% (slices 1-4), C2 = 20-50% (5-10), C3 = 50-80% (11-16),
//   C4 = 0-80% (1-16; a SUM of slices, not the scan's own C0 -- as the inclusive
//        chain's "ATLAS" mode, inclusiveJetsPerZSys_PF.C)
// for comparisons with arXiv:2204.13530 (ATLAS b-jet R_AA and the LIDO model).
//
// Files with the four NOMINAL classes only (no ultraFineCentBins in the name, e.g.
// the PFJets PYTHIA+HYDJET templates and b response) cannot be split. For those,
// class ci is APPROXIMATED by mixing the nominal classes that overlap it,
// coarseMixW[ci][k] = Z(slices of ci inside nominal class k) / Z(slices of ci),
// Z = opposite-sign dimuons at 60-120 GeV per slice in fData (h_dimuonMass_C<s>):
// the data's hard-process population, so each nominal class enters with the share
// of the class's jets it stands in for (weights printed by the setter);
// 50-80% is exact. nominalMix applies it, each
// nominal class normalised per MC event first (normHist, see there).
// Default (no call): identity weights, and nominalMix returns class ci + 1 as is.
bool   coarseSchemeATLAS = false;
double coarseMixW[NCoarse][NCoarse] = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
inline bool setCoarseSchemeATLAS(TFile *fData)
{
  const int nomLo[NCoarse] = {1, 3, 7, 11}, nomHi[NCoarse] = {2, 6, 10, 16};
  const int lo[NCoarse] = {1, 5, 11, 1}, hi[NCoarse] = {4, 10, 16, 16};
  static const char *lab[NCoarse] = {"0-20%", "20-50%", "50-80%", "0-80%"};
  static const char *tg[NCoarse]  = {"0to20pct", "20to50pct", "50to80pct", "0to80pct"};
  double zSl[17] = {0};
  for(int s = 1; s <= 16; s++){
    TH1D *h = nullptr; fData->GetObject(Form("h_dimuonMass_C%d", s), h);
    if(!h){ printf("ERROR: h_dimuonMass_C%d missing in %s\n", s, fData->GetName()); return false; }
    zSl[s] = h->Integral(h->FindBin(60. + 1e-6), h->FindBin(120. - 1e-6));
  }
  for(int c = 0; c < NCoarse; c++){
    coarseSliceLo[c] = lo[c]; coarseSliceHi[c] = hi[c]; coarseLabel[c] = lab[c]; coarseTag[c] = tg[c];
    coarseHiBinLo[c] = 10*(lo[c] - 1); coarseHiBinHi[c] = 10*hi[c];
    double tot = 0.;
    for(int s = lo[c]; s <= hi[c]; s++) tot += zSl[s];
    printf("ATLAS class %-6s (slices %2d-%2d): nominal-class MC mix", lab[c], lo[c], hi[c]);
    for(int k = 0; k < NCoarse; k++){
      double z = 0.;
      for(int s = TMath::Max(lo[c], nomLo[k]); s <= TMath::Min(hi[c], nomHi[k]); s++) z += zSl[s];
      coarseMixW[c][k] = tot > 0. ? z/tot : 0.;
      if(coarseMixW[c][k] > 0.) printf("  %.3f x C%d", coarseMixW[c][k], k + 1);
    }
    printf("\n");
  }
  coarseSchemeATLAS = true;
  return true;
}

// Class ci of a NOMINAL-class file (histograms base_C1..C4 via fmt "..._C%d..."):
// sum_k coarseMixW[ci][k] x H_k / N_k x N_tot, N_k = integral of normFmt for class
// k (an every-event quantity: with one embedded PYTHIA event per event, gen jets
// of all flavors per class are proportional to the events), N_tot = the N_k summed
// over the mixed classes, so the result keeps the scale of raw counts. Every
// histogram of a class gets the SAME factor, so flavor fractions within a class
// are untouched. Identity weights: H_{ci+1} cloned, nothing scaled.
template <class H>
inline H* nominalMix(TFile *f, const char *fmt, int ci, const char *tag,
                     const char *normFmt = "h_inclGenJetPt_flavor_C%d")
{
  int nUsed = 0; for(int k = 0; k < NCoarse; k++) if(coarseMixW[ci][k] > 0.) nUsed++;
  if(nUsed == 1 && coarseMixW[ci][ci] == 1.){
    H *h = nullptr; f->GetObject(Form(fmt, ci + 1), h);
    if(!h) return nullptr;
    H *c = (H*) h->Clone(Form("nmix_%s_%d", tag, ci)); c->SetDirectory(nullptr); return c;
  }
  double N[NCoarse] = {0}, Ntot = 0.;
  for(int k = 0; k < NCoarse; k++){
    if(coarseMixW[ci][k] <= 0.) continue;
    TH1 *n = nullptr; f->GetObject(Form(normFmt, k + 1), n);
    if(!n || n->Integral() <= 0.){ printf("ERROR: %s missing in %s\n", Form(normFmt, k + 1), f->GetName()); return nullptr; }
    N[k] = n->Integral(); Ntot += N[k];
  }
  H *s = nullptr;
  for(int k = 0; k < NCoarse; k++){
    if(coarseMixW[ci][k] <= 0.) continue;
    H *h = nullptr; f->GetObject(Form(fmt, k + 1), h);
    if(!h){ delete s; return nullptr; }
    const double a = coarseMixW[ci][k]*Ntot/N[k];
    if(!s){ s = (H*) h->Clone(Form("nmix_%s_%d", tag, ci)); s->SetDirectory(nullptr); s->Sumw2(); s->Scale(a); }
    else s->Add(h, a);
  }
  return s;
}
