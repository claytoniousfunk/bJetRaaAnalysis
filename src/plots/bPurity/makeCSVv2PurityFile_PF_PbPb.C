// PbPb PF b-purity files for the b-jet chain from the CSVv2 cut fits (2026-10-26, user: "calculate the
// inclusive b-jet fraction for all the working points"). PbPb counterpart of makeCSVv2PurityFile_pp_PF.C:
// one file per working point, a copy of the nominal rootFiles/systematics/bPuritySys_PFJets_PbPb.root with
// h_bPurity_nominal_C1..C4 replaced, read by bJetChain_caloJets_PbPb.C when
// BJET_PURITY_VARIANT=csvV2_<wp> (headers/functions/purityVariant.h).
//
// Purity per class and chain bin (ptEdges, 50-500 GeV):
//   80-300 GeV   h_purCorr_C<i> of fitPtRelCSVv2Cut_PF_PbPb.C(<wp>) = P_tag f_pass / eps_b(P+H), with its fit error
//   50-80 GeV    the nominal purity x the 80-100 GeV ratio CSVv2 / nominal   (unfolding buffer bins,
//   300-500 GeV  the nominal purity x the 200-300 GeV ratio                   not reported)
// Every other object (systematic sources, totals) is copied unchanged: borrowed from the ptRel fit, and the
// b-tag efficiency scale factor is not among them.
//
// Output: rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2<wp>.root
// inTag (2026-11-11): the fit file's input tag (p2d::inputTag of the fit driver, e.g. "_gsNat"), read as
//   ptRelCSVv2Cut_PF_PbPb_wp<cut>_fit<max><inTag>.root and appended to the output, as in the pp maker
// Usage, from src/plots/bPurity/:  root -l -b -q 'makeCSVv2PurityFile_PF_PbPb.C(5.0)'
//   (after fitPtRelCSVv2Cut_PF_PbPb.C(<wp>, 5.0) for wp = 0.54, 0.84, 0.90, 0.96)
#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"
#include "TNamed.h"

void makeCSVv2PurityFile_PF_PbPb(double fitMax = 5.0, const char *inTag = ""){
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString nomName = repo + "/rootFiles/systematics/bPuritySys_PFJets_PbPb.root";
  TFile *fN = TFile::Open(nomName);
  if(!fN){ printf("ERROR: %s\n", nomName.Data()); return; }
  const double wp[4] = {0.54, 0.84, 0.90, 0.96}; const char *wpName[4] = {"loose", "medium", "shapes", "tight"};
  for(int p = 0; p < 4; p++){
    const TString csvName = repo + Form("/rootFiles/bPurityResults/ptRelCSVv2Cut_PF_PbPb_wp%s_fit%g%s.root", TString::Format("%.2f", wp[p]).ReplaceAll(".", "p").Data(), fitMax, inTag);
    TFile *fC = TFile::Open(csvName);
    if(!fC){ printf("ERROR: %s (run fitPtRelCSVv2Cut_PF_PbPb.C(%.2f, %g))\n", csvName.Data(), wp[p], fitMax); return; }
    TFile *fo = TFile::Open(repo + Form("/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2%s%s.root", wpName[p], inTag), "RECREATE");
    // copy everything, replacing the four nominal purities
    TIter it(fN->GetListOfKeys()); TKey *k;
    while((k = (TKey*) it())){
      TObject *o = k->ReadObj(); const TString n = k->GetName();
      if(n.BeginsWith("h_bPurity_nominal_C")){
        const TString C = n(n.Length() - 2, 2);
        TH1D *pN = (TH1D*) o, *pc = (TH1D*) fC->Get("h_purCorr_" + C);
        if(!pc){ printf("ERROR: h_purCorr_%s in %s\n", C.Data(), csvName.Data()); return; }
        TH1D *pv = (TH1D*) pN->Clone(n); pv->SetDirectory(nullptr);
        const int lastW = pc->GetNbinsX();
        const double n1 = pN->GetBinContent(pN->FindBin(pc->GetBinCenter(1))), n2 = pN->GetBinContent(pN->FindBin(pc->GetBinCenter(lastW)));
        const double rLo = n1 > 0. ? pc->GetBinContent(1)/n1 : 1., rHi = n2 > 0. ? pc->GetBinContent(lastW)/n2 : 1.;
        printf("CSVv2 %-6s %s:", wpName[p], C.Data());
        for(int i = 1; i <= pv->GetNbinsX(); i++){
          const double c = pv->GetBinCenter(i);
          if(c < pc->GetXaxis()->GetXmin()){ pv->SetBinContent(i, pN->GetBinContent(i)*rLo); pv->SetBinError(i, pN->GetBinError(i)*rLo); }
          else if(c > pc->GetXaxis()->GetXmax()){ pv->SetBinContent(i, pN->GetBinContent(i)*rHi); pv->SetBinError(i, pN->GetBinError(i)*rHi); }
          else { const int j = pc->FindBin(c); pv->SetBinContent(i, pc->GetBinContent(j)); pv->SetBinError(i, pc->GetBinError(j)); }
          printf(" %.3f(%.3f)", pv->GetBinContent(i), pN->GetBinContent(i));
        }
        printf("\n");
        fo->cd(); pv->Write();
      } else if(n != "info"){ fo->cd(); o->Write(n); }
    }
    fo->cd();
    TNamed info("info", Form("PbPb PF b purity from the CSVv2 > %.2f cut fits (fitPtRelCSVv2Cut_PF_PbPb.C, fit 0-%g GeV): P_tag f_pass / eps_b(P+H), 80-300 GeV; buffer bins = nominal x the edge-window ratio. Everything else copied from %s (borrowed).", wp[p], fitMax, nomName.Data()));
    info.Write(); fo->Close();
  }
}
