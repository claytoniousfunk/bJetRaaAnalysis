// Chain purity files on the 7-bin axis with the SIMPLE SURFACE FIT central values (2026-11-19, user: "make 7 bins,
// simple surface fit the nominal. Show me the RZ plots ... don't need to rerun the whole systematics chain, I just want
// to see the central values").
// Input: the 7-bin 4-category nominal purity files (bPuritySys_*_csvV2_2D7bins.root) and the 7-bin simple surface fit
//   (rootFiles/systematics/simpleSurface/simpleSurface_PF_nominal_7bins.root, from
//    root -l -b -q -e '#define BJET_PT_7BINS 1' 'systematics_simpleSurface_PF.C("nominal")'  in src/systematics/).
// Output: bPuritySys_total_PFJets_pp_csvV2_2D7binsSurf.root, bPuritySys_PFJets_PbPb_csvV2_2D7binsSurf.root (+ _nIterOpt
//   symlinks), read by the chain with BJET_PURITY_VARIANT=csvV2__2D7binsSurf.
// 80-300 GeV: the surface purity and its stat. error; buffer bins = the 4-category value x the surface / 4-category ratio
// of the adjacent window (80-90 GeV below, 200-300 GeV above). EVERY systematic histogram is copied from the 4-category files unchanged (relative values,
// BORROWED); h_sysAbs_total and h_bPurity_sysAbs are rebuilt on the new central value. The surface fit's own sources
// (systematics_simpleSurface_PF.C) exist on the 4-bin windows only.
// Usage, from src/plots/bPurity/:  root -l -b -q makeSurfacePurityFiles7bins_PF.C
#include "TFile.h"
#include "TKey.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TString.h"
#include "TSystem.h"

void makeSurfacePurityFiles7bins_PF(TString inTag = "_csvV2_2D7bins", TString outTag = "_csvV2_2D7binsSurf", TString nomTag = "_7bins"){   // nomTag "_tvf_7bins" = the TVirtualFitter surface fit (2026-11-30)
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis", sd = repo + "/rootFiles/systematics/";
  TFile *fS = TFile::Open(sd + "simpleSurface/simpleSurface_PF_nominal" + nomTag + ".root");
  if(!fS){ printf("ERROR: run the 7-bin simple surface fit first\n"); return; }
  const char *sys[5] = {"pp", "C1", "C2", "C3", "C4"};
  for(int pass = 0; pass < 2; pass++){
    const TString in = sd + (pass == 0 ? "bPuritySys_total_PFJets_pp" : "bPuritySys_PFJets_PbPb") + inTag + ".root";
    const TString out = sd + (pass == 0 ? "bPuritySys_total_PFJets_pp" : "bPuritySys_PFJets_PbPb") + outTag + ".root";
    TFile *fi = TFile::Open(in); if(!fi){ printf("ERROR: %s\n", in.Data()); return; }
    TFile *fo = TFile::Open(out, "RECREATE");
    // copy everything, then overwrite the central values
    for(auto k : *fi->GetListOfKeys()){ TObject *o = ((TKey*) k)->ReadObj(); fo->cd(); if(TString(k->GetName()) == "info") continue; o->Write(k->GetName()); }
    const int i0 = pass == 0 ? 0 : 1, i1 = pass == 0 ? 1 : 5;
    for(int s = i0; s < i1; s++){
      const TString sfx = pass == 0 ? "" : TString("_") + sys[s];
      TH1D *p = (TH1D*) fi->Get("h_bPurity_nominal" + sfx), *rel = (TH1D*) fi->Get("h_sysRel_total" + sfx);
      TH1D *hS = (TH1D*) fS->Get(Form("h_bPurity_%s", sys[s]));
      if(!p || !rel || !hS){ printf("ERROR: inputs %s\n", sys[s]); return; }
      TH1D *q = (TH1D*) p->Clone("h_bPurity_nominal" + sfx); q->SetDirectory(nullptr);
      const double rLow = hS->GetBinContent(1)/p->GetBinContent(p->FindBin(85.));
      const int nS = hS->GetNbinsX(); const double pHi = p->GetBinContent(p->FindBin(250.)), rHigh = pHi > 0. ? hS->GetBinContent(nS)/pHi : 1.;
      printf("%s:", sys[s]);
      for(int i = 1; i <= q->GetNbinsX(); i++){
        const double c = q->GetBinCenter(i);
        if(c > 80. && c < 300.){ const int b = hS->FindBin(c); q->SetBinContent(i, hS->GetBinContent(b)); q->SetBinError(i, hS->GetBinError(b)); }
        else { const double r = c < 80. ? rLow : rHigh; q->SetBinContent(i, p->GetBinContent(i)*r); q->SetBinError(i, p->GetBinError(i)*r); }
        printf("  %.0f-%.0f %.3f (4cat %.3f)", q->GetBinLowEdge(i), q->GetBinLowEdge(i + 1), q->GetBinContent(i), p->GetBinContent(i));
      }
      printf("\n");
      TH1D *abs = (TH1D*) rel->Clone("h_sysAbs_total" + sfx), *pa = (TH1D*) q->Clone("h_bPurity_sysAbs" + sfx);
      for(int i = 1; i <= q->GetNbinsX(); i++){ const double a = rel->GetBinContent(i)*q->GetBinContent(i); abs->SetBinContent(i, a); pa->SetBinError(i, a); }
      fo->cd(); q->Write("", TObject::kOverwrite); abs->Write("", TObject::kOverwrite); pa->Write("", TObject::kOverwrite);
    }
    fo->cd(); TNamed info("info", "PF b purity, 7 bins: SIMPLE SURFACE FIT central values (25 x 25 cells, f_b free, c / light at MC) on 80-300 GeV, buffer bins = 4-category x the 80-90 GeV ratio; every systematic BORROWED from the 4-category _csvV2_2D7bins file. Central-value study, 2026-11-19"); info.Write();
    fo->Close(); fi->Close();
    gSystem->Exec(Form("cd %s && ln -sf %s %s", sd.Data(), gSystem->BaseName(out), TString(gSystem->BaseName(out)).ReplaceAll(".root", "_nIterOpt.root").Data()));
    printf("wrote %s\n", out.Data());
  }
}
