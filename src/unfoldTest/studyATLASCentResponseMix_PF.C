// How much does building an ATLAS centrality class (0-20 / 20-50%) from MIXED
// nominal classes bias the reverse-unfolded b-jet spectrum? Created 2026-10-15 for
// reverseUnfoldSys_ATLASCent_PF.C, whose February response exists in the nominal
// classes only and is mixed (coarseCent.h setCoarseSchemeATLAS / nominalMix).
//
// Test on the 2026-10-08 event-weighted anaMuTag response rescan, which HAS 5%
// slices: the same ATLAS-class data (bJetPt_meas_C<n> of the _ATLASCent chain)
// reverse-unfolded (rvu::reverseUnfold, "pow", "extrap", as the nominal) with
//   exact  the rescan's matrix summed over the ATLAS class's own slices
//   mixed  the rescan's nominal classes (slices summed per nominal class), mixed
//          with the chain's Z weights and per-class gen-jet normalisation
// and printed as mixed / exact per pT bin. Same events and weights in both, so the
// ratio isolates the class mixing (the event weights differ between nominal
// classes, which is part of what the mix does too). Response only: the purity
// templates are mixed the same way and are NOT tested here (no plain-PF ultraFine
// template scan exists).
//
// Usage, from src/unfoldTest/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' studyATLASCentResponseMix_PF.C
#include "../../headers/functions/jetCollectionInputs.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/functions/dataDrivenPrior.h"
#include "TF1.h"
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "../../headers/functions/bJetUnfoldExt.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/reverseUnfoldReweightCore.h"

void studyATLASCentResponseMix_PF(){
  setJetCollection("PFJets");
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString rescan = Form("%s/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_"
                              "jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-8_ultraFineCentBins.root", base);
  const char *mat = "h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", *norm = "h_inclGenJetPt_flavor_C%d";
  TFile *fS = TFile::Open(rescan), *fC = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity_ATLASCent.root", base));
  TFile *fD = TFile::Open(dataPathPbPb);
  for(TFile *f : {fS, fC, fD}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  if(!setCoarseSchemeATLAS(fD)) return;
  const int nomLo[4] = {1, 3, 7, 11}, nomHi[4] = {2, 6, 10, 16};
  auto sum2 = [&](const char *fmt, int lo, int hi, const char *name){ TH2D *s = nullptr;
    for(int si = lo; si <= hi; si++){ TH2D *h = nullptr; fS->GetObject(Form(fmt, si), h); if(!h) return (TH2D*) nullptr;
      if(!s){ s = (TH2D*) h->Clone(name); s->SetDirectory(nullptr); } else s->Add(h); } return s; };
  auto sumN = [&](int lo, int hi){ double n = 0.; for(int si = lo; si <= hi; si++){ TH1 *h = nullptr; fS->GetObject(Form(norm, si), h); if(h) n += h->Integral(); } return n; };
  for(int ci = 0; ci < 3; ci++){
    TH1D *meas = nullptr; fC->GetObject(Form("bJetPt_meas_C%d", ci + 1), meas);
    if(!meas){ printf("ERROR: bJetPt_meas_C%d missing\n", ci + 1); return; }
    TH2D *Rex = sum2(mat, coarseSliceLo[ci], coarseSliceHi[ci], Form("Rex_%d", ci));
    double N[4] = {0}, Ntot = 0.; for(int k = 0; k < 4; k++) if(coarseMixW[ci][k] > 0.){ N[k] = sumN(nomLo[k], nomHi[k]); Ntot += N[k]; }
    TH2D *Rmx = nullptr;
    for(int k = 0; k < 4; k++){ if(coarseMixW[ci][k] <= 0.) continue;
      TH2D *h = sum2(mat, nomLo[k], nomHi[k], Form("Rk_%d_%d", ci, k)); const double a = coarseMixW[ci][k]*Ntot/N[k];
      if(!Rmx){ Rmx = (TH2D*) h->Clone(Form("Rmx_%d", ci)); Rmx->SetDirectory(nullptr); Rmx->Scale(a); } else Rmx->Add(h, a); }
    if(!Rex || !Rmx){ printf("ERROR: rescan matrices missing\n"); return; }
    clipResponseOutliers(Rex, 100., false, Form("ex%d", ci)); clipResponseOutliers(Rmx, 100., false, Form("mx%d", ci));
    rvu::RU ex = rvu::reverseUnfold(Rex, meas, "pow", "extrap", Form("ex_%d", ci));
    rvu::RU mx = rvu::reverseUnfold(Rmx, meas, "pow", "extrap", Form("mx_%d", ci));
    printf("%-7s mixed / exact response, reverse-unfolded truth:", coarseLabel[ci]);
    for(int b = 1; b <= ex.T->GetNbinsX(); b++){ double e = ex.T->GetBinContent(b); if(ex.T->GetBinLowEdge(b) < 80. - 1e-6 || ex.T->GetBinLowEdge(b) >= 200. - 1e-6 || e <= 0.) continue;
      printf("  %3.0f-%3.0f %.3f", ex.T->GetBinLowEdge(b), ex.T->GetBinLowEdge(b) + ex.T->GetBinWidth(b), mx.T->GetBinContent(b)/e); }
    printf("\n");
  }
}
