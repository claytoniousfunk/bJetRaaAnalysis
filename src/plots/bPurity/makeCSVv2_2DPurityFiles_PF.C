// pp and PbPb PF b-purity files for the b-jet chain from the 2D muon ptRel x CSVv2 fit (2026-11-12, user:
// "with the 2d fit, run the whole chain and compare the RZb nominal vs 2d"). Copy of makeTagUntagPurityFiles_PF.C
// with the 2D fit as the source and the CSVv2-loose nominal files as the base.
//   source  h_bPurity2D_MC_HistFactory_<pp|C1..C4> of fitPtRelCSVv2_2D_ppPbPb_PF.C("4cat"): the NOMINAL 2D fit
//           (HistFactory, MC tagger shapes, c / light at MC), b fraction of ALL muon-tagged jets, 80-300 GeV
//   base    rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2loose.root, bPuritySys_PFJets_PbPb_csvV2loose.root
//           (the chain's nominal purity, CSVv2 > 0.54 cut + tagged-jet ptRel fit)
// Per chain bin: inside 80-300 GeV the 2D value (error = the 2D fit's); below / above it the nominal purity times
// the edge-window ratio 2D / nominal (unfolding buffer bins, not reported). h_bPurity_sysAbs[_C<n>] (content =
// the purity) rescaled by the same ratio; every systematic source copied from the nominal unchanged (BORROWED).
// Variant: BJET_PURITY_VARIANT=csvV2_loose_2DHF, i.e. files
//   rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2loose_2DHF.root
//   rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2loose_2DHF.root
// Usage, from src/plots/bPurity/:  root -l -b -q 'makeCSVv2_2DPurityFiles_PF.C'
#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"
#include "TNamed.h"

void makeCSVv2_2DPurityFiles_PF(TString src2D = "ptRelCSVv2_2D_PF_ppPbPb_4cat_fit5.root", TString hName = "h_bPurity2D_MC_HistFactory", TString vt = "loose_2DHF"){
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString inName = repo + "/rootFiles/bPurityResults/" + src2D;
  TFile *fI = TFile::Open(inName);
  TFile *fNpp = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2loose.root"), *fNpb = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2loose.root");
  if(!fI || !fNpp || !fNpb){ printf("ERROR: inputs (%s)\n", inName.Data()); return; }
  // nominal pN with the fitted pc inside its range, edge ratios outside
  auto fill = [](TH1D *pN, TH1D *pc, const char *name, const char *lab){
    TH1D *p = (TH1D*) pN->Clone(name); p->SetDirectory(nullptr);
    const int last = pc->GetNbinsX();
    const double n1 = pN->GetBinContent(pN->FindBin(pc->GetBinCenter(1))), n2 = pN->GetBinContent(pN->FindBin(pc->GetBinCenter(last)));
    const double rLo = n1 > 0. ? pc->GetBinContent(1)/n1 : 1., rHi = n2 > 0. ? pc->GetBinContent(last)/n2 : 1.;
    printf("%-4s:", lab);
    for(int i = 1; i <= p->GetNbinsX(); i++){
      const double c = p->GetBinCenter(i);
      if(c < pc->GetXaxis()->GetXmin()){ p->SetBinContent(i, pN->GetBinContent(i)*rLo); p->SetBinError(i, pN->GetBinError(i)*rLo); }
      else if(c > pc->GetXaxis()->GetXmax()){ p->SetBinContent(i, pN->GetBinContent(i)*rHi); p->SetBinError(i, pN->GetBinError(i)*rHi); }
      else {
        const int j = pc->FindBin(c);
        if(fabs(pc->GetBinLowEdge(j) - p->GetBinLowEdge(i)) > 1e-6 || fabs(pc->GetXaxis()->GetBinUpEdge(j) - p->GetXaxis()->GetBinUpEdge(i)) > 1e-6){
          printf("\nERROR: chain bin %g-%g is not a 2D-fit window\n", p->GetBinLowEdge(i), p->GetXaxis()->GetBinUpEdge(i)); return (TH1D*) nullptr; }
        p->SetBinContent(i, pc->GetBinContent(j)); p->SetBinError(i, pc->GetBinError(j));
      }
      printf(" [%g,%g] %.3f(%.3f)", p->GetBinLowEdge(i), p->GetBinLowEdge(i + 1), p->GetBinContent(i), pN->GetBinContent(i));
    }
    printf("\n");
    return p;
  };
  auto rescaleSysAbs = [](TH1 *s, TH1 *pN, TH1 *p){   // h_bPurity_sysAbs: content = the purity, error = the systematic
    TH1D *s2 = (TH1D*) s->Clone(s->GetName()); s2->SetDirectory(nullptr);
    for(int i = 1; i <= s2->GetNbinsX(); i++){ const double r = pN->GetBinContent(i) > 0. ? p->GetBinContent(i)/pN->GetBinContent(i) : 1.;
      s2->SetBinContent(i, s2->GetBinContent(i)*r); s2->SetBinError(i, s2->GetBinError(i)*r); }
    return s2;
  };
  const TString infoTxt = Form("b purity of all muon-tagged jets from the 2D muon ptRel x CSVv2 fit (%s, %s), 80-300 GeV; buffer bins = CSVv2-loose nominal x the edge-window ratio; systematics copied from the CSVv2-loose nominal file (borrowed)", hName.Data(), inName.Data());
  printf("purity 2D (nominal CSVv2 loose) per chain bin\n");
  // ---- pp
  {
    TH1D *pN = (TH1D*) fNpp->Get("h_bPurity_nominal"), *pc = (TH1D*) fI->Get(hName + "_pp");
    if(!pN || !pc){ printf("ERROR: pp histograms\n"); return; }
    TH1D *p = fill(pN, pc, "h_bPurity_nominal", "pp"); if(!p) return;
    TFile *fo = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2" + vt + ".root", "RECREATE");
    TIter it(fNpp->GetListOfKeys()); TKey *k;
    while((k = (TKey*) it())){ const TString n = k->GetName(); if(n == "h_bPurity_nominal" || n == "info") continue;
      TObject *o = k->ReadObj(); fo->cd();
      if(n == "h_bPurity_sysAbs") rescaleSysAbs((TH1*) o, pN, p)->Write(n); else o->Write(n); }
    fo->cd(); p->Write(); TNamed info("info", (TString("pp PF ") + infoTxt).Data()); info.Write(); fo->Close();
  }
  // ---- PbPb, h_bPurity_nominal_C1..C4
  {
    TH1D *pNC[5] = {}, *pC[5] = {};
    for(int c = 1; c <= 4; c++){
      pNC[c] = (TH1D*) fNpb->Get(Form("h_bPurity_nominal_C%d", c)); TH1D *pc = (TH1D*) fI->Get(Form("%s_C%d", hName.Data(), c));
      if(!pNC[c] || !pc){ printf("ERROR: C%d histograms\n", c); return; }
      pC[c] = fill(pNC[c], pc, Form("h_bPurity_nominal_C%d", c), Form("C%d", c)); if(!pC[c]) return;
    }
    TFile *fo = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2" + vt + ".root", "RECREATE");
    TIter it(fNpb->GetListOfKeys()); TKey *k;
    while((k = (TKey*) it())){
      const TString n = k->GetName(); if(n == "info") continue;
      TObject *o = k->ReadObj(); fo->cd();
      if(n.BeginsWith("h_bPurity_nominal_C")) pC[TString(n(n.Length() - 1, 1)).Atoi()]->Write(n);
      else if(n.BeginsWith("h_bPurity_sysAbs_C")){ const int c = TString(n(n.Length() - 1, 1)).Atoi(); rescaleSysAbs((TH1*) o, pNC[c], pC[c])->Write(n); }
      else o->Write(n);
    }
    fo->cd(); TNamed info("info", (TString("PbPb PF ") + infoTxt).Data()); info.Write(); fo->Close();
  }
  printf("variant BJET_PURITY_VARIANT=csvV2_%s\n", vt.Data());
}
