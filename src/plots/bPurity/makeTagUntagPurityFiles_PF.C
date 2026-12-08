// pp and PbPb PF b-purity files for the b-jet chain from SEPARATE fits to the CSVv2-tagged and untagged jets
// (2026-10-27, user: "hows the rz look", after "use the ip3d fits for the points above 150 GeV and combine into a
// single result"). The purity of ALL muon-tagged jets, P = (f_b^tag N^tag + f_b^untag N^untag) / N, which equals
// P_tag f_pass / eps_b with the b-tag efficiency measured in data by the same fits (no MC efficiency enters).
// Combines makeCSVv2PurityFile_pp_PF.C / makeCSVv2PurityFile_PF_PbPb.C / makeIP3DPurityFile_pp_PF.C:
//   src = "ptRelIP3D"  h_purAll_data_<sys> of plotCSVv2TagEff_ptRelIP3D_PF.C (ptRel fits below 150 GeV, ln|IP3D| above)
//   src = "ptRel"      h_purAll_data_<sys> of plotCSVv2TagUntag_oneWP_PF.C   (ptRel fits everywhere)
// Per chain bin: inside the fitted range (60-300 GeV) the fitted value; below / above it the nominal purity times
// the edge-window ratio (unfolding buffer bins, not reported). Every other object (systematic sources, totals) is
// copied from the nominal files unchanged (borrowed).
// Variant: BJET_PURITY_VARIANT=csvV2_<wpName>TagUntag (ptRelIP3D) or csvV2_<wpName>TagUntagPtRel (ptRel), wpName
// loose / medium / shapes / tight, i.e. files
//   rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2<wpName>TagUntag[PtRel].root
//   rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2<wpName>TagUntag[PtRel].root
// Usage, from src/plots/bPurity/:  root -l -b -q 'makeTagUntagPurityFiles_PF.C("ptRelIP3D", 0.54)'
#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"
#include "TNamed.h"

void makeTagUntagPurityFiles_PF(TString src = "ptRelIP3D", double wp = 0.54){
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString wpTag = TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data());
  const char *wpName = fabs(wp - 0.54) < 1e-6 ? "loose" : fabs(wp - 0.84) < 1e-6 ? "medium" : fabs(wp - 0.90) < 1e-6 ? "shapes" : fabs(wp - 0.96) < 1e-6 ? "tight" : nullptr;
  if(!wpName){ printf("ERROR: working point %.2f\n", wp); return; }
  TString inName, vt;
  if(src == "ptRelIP3D"){ inName = repo + "/rootFiles/bPurityResults/csvV2TagEff_ptRelIP3D_PF_" + wpTag + ".root"; vt = TString(wpName) + "TagUntag"; }
  else if(src == "ptRel"){ inName = repo + "/rootFiles/bPurityResults/csvV2TagUntag_PF_" + wpTag + "_fit5.root"; vt = TString(wpName) + "TagUntagPtRel"; }
  else { printf("ERROR: src = ptRelIP3D or ptRel\n"); return; }
  TFile *fI = TFile::Open(inName);
  TFile *fNpp = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_total_PFJets_pp.root"), *fNpb = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_PFJets_PbPb.root");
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
      else { const int j = pc->FindBin(c); p->SetBinContent(i, pc->GetBinContent(j)); p->SetBinError(i, pc->GetBinError(j)); }
      printf(" [%g,%g] %.3f(%.3f)", p->GetBinLowEdge(i), p->GetBinLowEdge(i + 1), p->GetBinContent(i), pN->GetBinContent(i));
    }
    printf("\n");
    return p;
  };
  const TString infoTxt = Form("b purity of all muon-tagged jets, (f_b^tag N^tag + f_b^untag N^untag) / N, from separate fits to the CSVv2 > %.2f tagged and untagged jets (%s; %s), 60-300 GeV; buffer bins = nominal x the edge-window ratio; systematics copied from the nominal file (borrowed)", wp, src == "ptRel" ? "ptRel fits" : "ptRel fits below 150 GeV, ln|IP3D| above", inName.Data());
  // ---- pp
  {
    TH1D *pN = (TH1D*) fNpp->Get("h_bPurity_nominal"), *pc = (TH1D*) fI->Get("h_purAll_data_pp");
    if(!pN || !pc){ printf("ERROR: pp histograms\n"); return; }
    TH1D *p = fill(pN, pc, "h_bPurity_nominal", "pp");
    TFile *fo = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2" + vt + ".root", "RECREATE");
    TIter it(fNpp->GetListOfKeys()); TKey *k;
    while((k = (TKey*) it())){ const TString n = k->GetName(); if(n == "h_bPurity_nominal" || n == "info") continue;
      TObject *o = k->ReadObj();
      if(n == "h_bPurity_sysAbs"){ TH1D *s2 = (TH1D*) o->Clone(n); s2->SetDirectory(nullptr);   // content = the purity: rescale
        for(int i = 1; i <= s2->GetNbinsX(); i++){ const double r = pN->GetBinContent(i) > 0. ? p->GetBinContent(i)/pN->GetBinContent(i) : 1.; s2->SetBinContent(i, s2->GetBinContent(i)*r); s2->SetBinError(i, s2->GetBinError(i)*r); }
        fo->cd(); s2->Write(n); }
      else { fo->cd(); o->Write(n); } }
    fo->cd(); p->Write(); TNamed info("info", (TString("pp PF ") + infoTxt).Data()); info.Write(); fo->Close();
  }
  // ---- PbPb, h_bPurity_nominal_C1..C4
  {
    TFile *fo = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2" + vt + ".root", "RECREATE");
    TIter it(fNpb->GetListOfKeys()); TKey *k;
    while((k = (TKey*) it())){
      const TString n = k->GetName(); TObject *o = k->ReadObj();
      if(n.BeginsWith("h_bPurity_nominal_C")){
        const TString C = n(n.Length() - 2, 2);
        TH1D *pc = (TH1D*) fI->Get("h_purAll_data_" + C);
        if(!pc){ printf("ERROR: h_purAll_data_%s\n", C.Data()); return; }
        TH1D *p = fill((TH1D*) o, pc, n, C.Data()); fo->cd(); p->Write();
      } else if(n != "info"){ fo->cd(); o->Write(n); }
    }
    fo->cd(); TNamed info("info", (TString("PbPb PF ") + infoTxt).Data()); info.Write(); fo->Close();
  }
  printf("variant BJET_PURITY_VARIANT=csvV2_%s\n", vt.Data());
}
