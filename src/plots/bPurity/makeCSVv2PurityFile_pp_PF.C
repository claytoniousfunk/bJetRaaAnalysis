// pp PF b-purity files for the b-jet chain from the CSVv2 cut fits (2026-10-24, user: "unfold and
// compare to gen"). One file per working point, in the format of the nominal
// rootFiles/systematics/bPuritySys_total_PFJets_pp.root, read by constructBJetSpectrum_caloJets_pp.C
// when BJET_PURITY_VARIANT=csvV2_<wp> (headers/functions/purityVariant.h).
//
// Purity per chain bin (ptEdges, 50-500 GeV):
//   80-300 GeV   h_purCorr_<wp> of fitPtRelCSVv2Cut_pp_PF.C = P_tag f_pass / eps_b(PYTHIA), the purity
//                of ALL muon-tagged jets implied by the cut (data / PYTHIA b-tag efficiency taken as 1);
//                bin error = its fit error
//   50-80 GeV    the nominal purity x the 80-100 GeV ratio CSVv2 / nominal (unfolding buffer bins,
//   300-500 GeV  the nominal purity x the 200-300 GeV ratio            not reported; no CSVv2 fit there)
// Systematics: the nominal file's relative sources (bGS, cMult, fitRangeHigh, JEU, JER, tplStat) are
// copied unchanged. They belong to the ptRel fit of all jets, so for the CSVv2 purity they are
// borrowed, not derived; the b-tag efficiency scale factor, the dominant unknown, is NOT included.
//
// Output: rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2<wp>.root
// inTag (2026-10-29): the fit file's input tag (fitPtRelCSVv2Cut_pp_PF_mu5.C: "_mu5"), read as
//   ptRelCSVv2Cut_PF_pp_fit<max><inTag>.root and appended to the output, bPuritySys_total_PFJets_pp_csvV2<wp><inTag>.root
// Usage, from src/plots/bPurity/:  root -l -b -q 'makeCSVv2PurityFile_pp_PF.C(5.0)'
//   (after fitPtRelCSVv2Cut_pp_PF.C(5.0))
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"

void makeCSVv2PurityFile_pp_PF(double fitMax = 5.0, const char *inTag = ""){
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString nomName = repo + "/rootFiles/systematics/bPuritySys_total_PFJets_pp.root";
  const TString csvName = repo + Form("/rootFiles/bPurityResults/ptRelCSVv2Cut_PF_pp_fit%g%s.root", fitMax, inTag);
  TFile *fN = TFile::Open(nomName), *fC = TFile::Open(csvName);
  if(!fN || !fC){ printf("ERROR: inputs (run fitPtRelCSVv2Cut_pp_PF.C(%g) first)\n", fitMax); return; }
  TH1D *pN = (TH1D*) fN->Get("h_bPurity_nominal");
  const char *src[6] = {"bGS", "cMult", "fitRangeHigh", "JEU", "JER", "tplStat"};
  const char *wp[4] = {"loose", "medium", "shapes", "tight"};
  for(const char *w : wp){
    TH1D *pc = (TH1D*) fC->Get(Form("h_purCorr_%s", w));
    if(!pN || !pc){ printf("ERROR: histograms missing\n"); return; }
    TH1D *p = (TH1D*) pN->Clone("h_bPurity_nominal"); p->SetDirectory(nullptr);
    const double rLo = pc->GetBinContent(1)/pN->GetBinContent(pN->FindBin(pc->GetBinCenter(1)));
    const double rHi = pc->GetBinContent(pc->GetNbinsX())/pN->GetBinContent(pN->FindBin(pc->GetBinCenter(pc->GetNbinsX())));
    printf("CSVv2 %s:", w);
    for(int i = 1; i <= p->GetNbinsX(); i++){
      const double c = p->GetBinCenter(i);
      if(c < pc->GetXaxis()->GetXmin()){ p->SetBinContent(i, pN->GetBinContent(i)*rLo); p->SetBinError(i, pN->GetBinError(i)*rLo); }
      else if(c > pc->GetXaxis()->GetXmax()){ p->SetBinContent(i, pN->GetBinContent(i)*rHi); p->SetBinError(i, pN->GetBinError(i)*rHi); }
      else { const int j = pc->FindBin(c); p->SetBinContent(i, pc->GetBinContent(j)); p->SetBinError(i, pc->GetBinError(j)); }
      printf("  [%g,%g] %.3f (nom %.3f)", p->GetBinLowEdge(i), p->GetBinLowEdge(i+1), p->GetBinContent(i), pN->GetBinContent(i));
    }
    printf("\n");
    TFile *fo = TFile::Open(repo + Form("/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2%s%s.root", w, inTag), "RECREATE");
    p->Write();
    for(const char *k : {"h_sysRel_total", "h_sysAbs_total", "h_bPurity_sysAbs"}){ TH1 *h = (TH1*) fN->Get(k); if(h) h->Write(); }
    for(const char *s : src){ TH1 *h = (TH1*) fN->Get(Form("h_sysRel_%s", s)); if(h) h->Write(); }
    // h_bPurity_sysAbs carries the nominal purity as its content: rescale it to this purity
    TH1D *sa = (TH1D*) fN->Get("h_bPurity_sysAbs");
    if(sa){ TH1D *s2 = (TH1D*) sa->Clone("h_bPurity_sysAbs"); s2->SetDirectory(nullptr);
            for(int i = 1; i <= s2->GetNbinsX(); i++){ const double r = p->GetBinContent(i)/pN->GetBinContent(i); s2->SetBinContent(i, sa->GetBinContent(i)*r); s2->SetBinError(i, sa->GetBinError(i)*r); }
            s2->Write("h_bPurity_sysAbs", TObject::kOverwrite); }
    TNamed info("info", Form("pp PF b purity from the CSVv2 > %s cut fit (fitPtRelCSVv2Cut_pp_PF.C, fit 0-%g GeV): P_tag f_pass / eps_b(PYTHIA), 80-300 GeV; buffer bins = nominal x the edge-window ratio. Relative systematics copied from %s (borrowed).", w, fitMax, nomName.Data()));
    info.Write();
    fo->Close();
  }
}
