// b-jet R_Z and the double ratio R_Z(b) / R_Z(incl) in the ATLAS centrality classes
// 0-20 / 20-50 / 50-80% (C1..C3; C4 = 0-80%), reverse unfolding, PF MBcaloMatched --
// for the comparison with the LIDO model of arXiv:2204.13530 (plotBJetRZ_vsATLAS_PF.C,
// plotDoubleRatio_vsATLAS_PF.C, variant "reverseUnfold_ATLASCent"). Created 2026-10-15
// (user) after reverseUnfoldSys_PF.C, whose nominal it follows.
//
// APPROXIMATE, from existing files (no rescan):
//   data       exact: the 5% slices of the ATLAS classes
//   purity     bPuritySys_PFJets_PbPb_ATLASCent.root (systematics_caloJets_PbPb.C(
//              "PFJets","ATLAS")): the February PYTHIA+HYDJET templates exist in the
//              nominal classes only, so 0-20% and 20-50% use templates MIXED from the
//              overlapping nominal classes (coarseCent.h setCoarseSchemeATLAS: Z-weighted,
//              0-20% = 0.59 x 0-10% + 0.41 x 10-30%, 20-50% = 0.52 x 10-30% + 0.48 x
//              30-50%); 50-80% exact
//   response   the February muon-tagged b response, mixed the same way
//   inclusive  inclusiveJetsPerZSys_PF.C(true,"MBcaloMatched","","","ATLAS","caloMatched",
//              true): exact slices, but with the calo-matched ultraFine Jet80/Jet100
//              legs (the nominal's plain 2026-05-05 legs exist in nominal classes only;
//              they carry the old hiBin convention): inclusive 50-80% is +3.5-4.5% vs
//              nominal, so the double ratio's 50-80% is 4% below the nominal's
//   N_Z        exact (per slice; 50-80% equals the nominal's)
// VALIDATION printed: the ATLAS 50-80% b-jet R_Z must equal the nominal 50-80% (same
// slices, same MC class), exactly.
//
// Central values: the ATLAS chain's r_b_PbPbOverPP_C<n> / r_bOverIncl_PbPbOverPP_C<n>
// x k_PbPb / k_pp, k = reverse truth / Bayes unfolded (reverseUnfoldReweight_PF_PbPb.C
// cent "ATLAS"; pp: reverseUnfold_PFJets_pp.root), as reverseUnfoldSys_PF.C.
// Stat.: the reverse method's own (PbPb and pp in quadrature), on the double ratio
// plus the inclusive PbPb/pp stat. of the ATLAS inclusive file.
// SYSTEMATICS ARE BORROWED, NOT EVALUATED: per bin, the largest total relative
// systematic of the nominal classes the ATLAS class overlaps (nominal reverse file;
// 0-20% <- 0-10%, 10-30%; 20-50% <- 10-30%, 30-50%; 50-80% <- 50-80%; 0-80% <- all).
// Not covered: the template / response class mixing itself.
//
// Output  rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold_ATLASCent.root
//         h_nom_b_PbPbOverPP_C<n>, h_nom_bOverIncl_PbPbOverPP_C<n> (errors = stat.),
//         h_statRel_*, h_sysRel_total_* (borrowed)
// Usage, from src/calculateBJetsPerZ/, after bJetChain_caloJets_PbPb.C("dedicated",
// "PFJets","","ATLAS") and reverseUnfoldReweight_PF_PbPb.C(..., "ATLAS"):
//   root -l -b -q reverseUnfoldSys_ATLASCent_PF.C
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TMath.h"
#include <cmath>

void reverseUnfoldSys_ATLASCent_PF(){
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fC   = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity_ATLASCent.root", base));
  TFile *fRP  = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/reverseUnfold_PFJets_PbPb_ATLASCent.root", base));
  TFile *fRpp = TFile::Open(Form("%s/rootFiles/CorrectedBJetSpectra/Data/reverseUnfold_PFJets_pp.root", base));
  TFile *fI   = TFile::Open(Form("%s/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_ATLASCent_caloMatched_bjetAxis.root", base));
  TFile *fN   = TFile::Open(Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold.root", base));
  for(TFile *f : {fC, fRP, fRpp, fI, fN}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  const TString outPath = Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold_ATLASCent.root", base);
  const char *lab[4] = {"0-20%", "20-50%", "50-80%", "0-80%"};
  // nominal classes (1-based) each ATLAS class overlaps: the borrowed systematic
  const std::vector<std::vector<int>> overlap = {{1, 2}, {2, 3}, {4}, {1, 2, 3, 4}};

  auto get = [](TFile *f, const TString &n){ TH1D *h = nullptr; f->GetObject(n, h); if(!h) printf("ERROR: %s missing in %s\n", n.Data(), f->GetName()); return h; };
  // pp reverse / Bayes and its stat.
  TH1D *Tpp = get(fRpp, "bJetPt_reverse_pp"), *Upp = get(fRpp, "bJetPt_bayes_pp");
  if(!Tpp || !Upp) return;
  const int NB = Tpp->GetNbinsX();

  TFile *fo = TFile::Open(outPath, "RECREATE");
  for(int c = 1; c <= 4; c++){
    TH1D *T = get(fRP, Form("bJetPt_reverse_C%d", c)), *U = get(fC, Form("bJetPt_unf_C%d", c));
    TH1D *rb = get(fC, Form("r_b_PbPbOverPP_C%d", c)), *rbi = get(fC, Form("r_bOverIncl_PbPbOverPP_C%d", c));
    TH1D *iSt = get(fI, Form("h_statRel_PbPbOverPP_C%d_bjet", c));
    if(!T || !U || !rb || !rbi || !iSt) return;
    for(int q = 0; q < 2; q++){
      const TString t = q == 0 ? Form("b_PbPbOverPP_C%d", c) : Form("bOverIncl_PbPbOverPP_C%d", c);
      TH1D *src = q == 0 ? rb : rbi;
      TH1D *v  = (TH1D*) src->Clone("h_nom_" + t); v->SetDirectory(nullptr); v->Reset();
      TH1D *st = (TH1D*) v->Clone("h_statRel_" + t), *sy = (TH1D*) v->Clone("h_sysRel_total_" + t);
      st->SetTitle("stat.;#it{p}_{T}^{jet} [GeV];relative uncertainty");
      sy->SetTitle("total systematic, BORROWED from the overlapping nominal classes;#it{p}_{T}^{jet} [GeV];relative uncertainty");
      for(int i = 1; i <= NB; i++){
        const double t0 = T->GetBinContent(i), u0 = U->GetBinContent(i), tp = Tpp->GetBinContent(i), up = Upp->GetBinContent(i), y = src->GetBinContent(i);
        if(t0 <= 0. || u0 <= 0. || tp <= 0. || up <= 0. || y <= 0.) continue;
        const double k = (t0/u0)/(tp/up);
        double s2 = pow(T->GetBinError(i)/t0, 2) + pow(Tpp->GetBinError(i)/tp, 2);
        if(q == 1) s2 += pow(iSt->GetBinContent(i), 2);
        double sys = 0.;
        for(int n : overlap[c-1]){ TH1D *h = get(fN, Form("h_sysRel_total_%s_C%d", q == 0 ? "b_PbPbOverPP" : "bOverIncl_PbPbOverPP", n)); if(h) sys = TMath::Max(sys, h->GetBinContent(i)); }
        v->SetBinContent(i, y*k); v->SetBinError(i, y*k*sqrt(s2)); st->SetBinContent(i, sqrt(s2)); sy->SetBinContent(i, sys);
      }
      fo->cd(); v->Write(); st->Write(); sy->Write();
      printf("%-28s %s\n", t.Data(), lab[c-1]);
      for(int i = 1; i <= NB; i++) if(v->GetBinContent(i) > 0. && v->GetBinLowEdge(i) >= 80. - 1e-6 && v->GetBinLowEdge(i) < 200. - 1e-6)
        printf("   %3.0f-%3.0f  %.3f  stat %4.1f%%  sys %4.1f%% (borrowed)\n", v->GetBinLowEdge(i), v->GetBinLowEdge(i) + v->GetBinWidth(i), v->GetBinContent(i), 100*st->GetBinContent(i), 100*sy->GetBinContent(i));
    }
  }
  // validation: ATLAS 50-80% (C3) against the nominal 50-80% (C4)
  { TH1D *a = (TH1D*) fo->Get("h_nom_b_PbPbOverPP_C3"), *n = get(fN, "h_nom_b_PbPbOverPP_C4"), *ai = (TH1D*) fo->Get("h_nom_bOverIncl_PbPbOverPP_C3"), *ni = get(fN, "h_nom_bOverIncl_PbPbOverPP_C4");
    double mb = 0., mi = 0., ms = 0.;
    for(int i = 1; i <= NB; i++) if(n->GetBinContent(i) > 0. && a->GetBinContent(i) > 0.){
      mb = TMath::Max(mb, fabs(a->GetBinContent(i)/n->GetBinContent(i) - 1.));
      ms = TMath::Max(ms, fabs(a->GetBinError(i)/a->GetBinContent(i) - n->GetBinError(i)/n->GetBinContent(i)));
      if(ni->GetBinContent(i) > 0.) mi = TMath::Max(mi, fabs(ai->GetBinContent(i)/ni->GetBinContent(i) - 1.)); }
    printf("\nVALIDATION 50-80%%: b R_Z ATLAS-mode / nominal - 1: max %.2e (must be ~0); rel. stat. difference max %.2e\n"
           "                  double ratio ATLAS-mode / nominal - 1: max %.3f (the inclusive Jet80/Jet100 legs, expected ~ -0.04)\n", mb, ms, mi); }
  fo->cd();
  TNamed("method", "ATLAS classes (C1..C4 = 0-20/20-50/50-80/0-80%), reverse unfolding; APPROXIMATE: nominal-class PYTHIA+HYDJET templates and b response mixed "
                   "(Z-weighted) for 0-20 and 20-50%, inclusive with calo-matched ultraFine Jet80/Jet100; systematics BORROWED (max of overlapping nominal classes). "
                   "See reverseUnfoldSys_ATLASCent_PF.C").Write();
  fo->Close();
  printf("wrote %s\n", outPath.Data());
}
