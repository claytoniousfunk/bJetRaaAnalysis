// VARIANT purity files (2026-12-07, user): the 7-bin nominal with the unfolding buffer bins 60-70 and 70-80 GeV taken
// from the surface fit run there (studySurfaceFitLowPt_PF.C), value and fit error, instead of the rescaled pTrel-only
// purity. Relative systematics are kept; h_sysAbs_total and h_bPurity_sysAbs rebuilt in those two bins. 50-60 GeV
// (below the 60 GeV reco floor) and everything from 80 GeV up are unchanged.
// Output: rootFiles/systematics/bPuritySys_{total_PFJets_pp,PFJets_PbPb}_csvV2_2D7binsDirectBuf.root (+ _nIterOpt links),
// read with BJET_PURITY_VARIANT=csvV2__2D7binsDirectBuf BJET_NITER=opt. NOT nominal.
// Usage (from src/plots/bPurity/):  root -l -b -q makeDirectBufferPurityFiles_PF.C
#include "TFile.h"
#include "TKey.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TString.h"
#include "TSystem.h"

void makeDirectBufferPurityFiles_PF(){
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis", sd = repo + "/rootFiles/systematics/";
  TFile *fD = TFile::Open(repo + "/rootFiles/bPurityResults/surfaceFitLowPt_PF.root");
  if(!fD){ printf("ERROR: run studySurfaceFitLowPt_PF.C first\n"); return; }
  const char *sys[5] = {"pp", "C1", "C2", "C3", "C4"};
  for(int pass = 0; pass < 2; pass++){
    const TString base = sd + (pass == 0 ? "bPuritySys_total_PFJets_pp" : "bPuritySys_PFJets_PbPb");
    TFile *fi = TFile::Open(base + "_csvV2_2D7bins.root"); if(!fi){ printf("ERROR: nominal file\n"); return; }
    const TString out = base + "_csvV2_2D7binsDirectBuf.root";
    TFile *fo = TFile::Open(out, "RECREATE");
    for(auto k : *fi->GetListOfKeys()){ if(TString(k->GetName()) == "info") continue; TObject *o = ((TKey*) k)->ReadObj(); fo->cd(); o->Write(k->GetName()); }
    for(int s = pass == 0 ? 0 : 1; s < (pass == 0 ? 1 : 5); s++){
      const TString sfx = pass == 0 ? "" : TString("_") + sys[s];
      TH1D *p = (TH1D*) fi->Get("h_bPurity_nominal" + sfx), *rel = (TH1D*) fi->Get("h_sysRel_total" + sfx);
      TH1D *ab = (TH1D*) fi->Get("h_sysAbs_total" + sfx), *pa = (TH1D*) fi->Get("h_bPurity_sysAbs" + sfx);
      TH1D *d = (TH1D*) fD->Get(Form("h_purDirect_%s", sys[s]));
      if(!p || !rel || !ab || !pa || !d){ printf("ERROR: inputs %s\n", sys[s]); return; }
      printf("%-3s", sys[s]);
      for(double c : {65., 75.}){
        const int i = p->FindBin(c), j = d->FindBin(c);
        if(fabs(p->GetBinLowEdge(i) - d->GetBinLowEdge(j)) > 1e-6 || fabs(p->GetBinWidth(i) - d->GetBinWidth(j)) > 1e-6){ printf("ERROR: bin mismatch at %g\n", c); return; }
        const double old = p->GetBinContent(i), v = d->GetBinContent(j), e = d->GetBinError(j), a = rel->GetBinContent(i)*v;
        p->SetBinContent(i, v); p->SetBinError(i, e); ab->SetBinContent(i, a); pa->SetBinContent(i, v); pa->SetBinError(i, a);
        printf("   %.0f GeV: %.3f -> %.3f", c, old, v);
      }
      printf("\n");
      fo->cd(); p->Write(p->GetName(), TObject::kOverwrite); ab->Write(ab->GetName(), TObject::kOverwrite); pa->Write(pa->GetName(), TObject::kOverwrite);
    }
    fo->cd(); TNamed info("info", "VARIANT of the 7-bin nominal PF b purity: buffer bins 60-70 and 70-80 GeV from the surface fit run there (2026-12-07). Not nominal."); info.Write();
    fo->Close(); fi->Close();
    gSystem->Exec(Form("cd %s && ln -sf %s %s", sd.Data(), gSystem->BaseName(out), TString(gSystem->BaseName(out)).ReplaceAll(".root", "_nIterOpt.root").Data()));
    printf("wrote %s\n", out.Data());
  }
}
