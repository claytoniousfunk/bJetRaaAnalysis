// pp PF b-purity files for the b-jet chain from the CSVv2-split muon ln|IP3D| fits (2026-10-27, user: "what is the
// inclusive b-jet fraction measurement when we use ip3d"). Copy of makeCSVv2PurityFile_pp_PF.C. One file per CSVv2
// working point, in the format of the nominal rootFiles/systematics/bPuritySys_total_PFJets_pp.root, read by
// constructBJetSpectrum_caloJets_pp.C when BJET_PURITY_VARIANT=ip3d_<fitTag><wp> (headers/functions/purityVariant.h).
//
// Purity per chain bin (ptEdges, 50-500 GeV):
//   60-300 GeV   h_purAll_<wp>_pp of plotCSVv2TagEffFromIP3DFits_pp_PF.C = (f_b^tag N^tag + f_b^untag N^untag) / N,
//                the purity of ALL muon-tagged jets from separate ln|IP3D| fits to the CSVv2-tagged and untagged jets
//                (raw PYTHIA templates; no b-tag efficiency enters); bin error = the two fit errors combined
//   50-60 GeV    the nominal purity x the 60-80 GeV ratio IP3D / nominal   (unfolding buffer bins,
//   300-500 GeV  the nominal purity x the 200-300 GeV ratio                 not reported)
// Systematics: the nominal file's relative sources copied unchanged (borrowed from the ptRel fit, not derived).
//
// fitTag = the suffix of the efficiency file, e.g. "_3tpl_lcPrior20" -> files
// rootFiles/systematics/bPuritySys_total_PFJets_pp_ip3d3tplLcPrior20<wp>.root, variant ip3d_3tplLcPrior20<wp>
// Usage, from src/plots/bPurity/:  root -l -b -q 'makeIP3DPurityFile_pp_PF.C("_3tpl_lcPrior20")'
//   (after plotCSVv2TagEffFromIP3DFits_pp_PF.C(true, -1., 0.2))
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"

// "_3tpl_lcPrior20" -> "3tplLcPrior20"
TString ip3dVarTag(TString fitTag){
  TString out; bool up = false;
  for(int i = 0; i < fitTag.Length(); i++){ const char c = fitTag[i]; if(c == '_'){ up = out.Length() > 0; continue; } out += up ? (char) toupper(c) : c; up = false; }
  return out;
}

void makeIP3DPurityFile_pp_PF(TString fitTag = "_3tpl_lcPrior20"){
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString nomName = repo + "/rootFiles/systematics/bPuritySys_total_PFJets_pp.root";
  const TString ipName = repo + "/rootFiles/bPurityResults/csvV2TagEffFromIP3DFits_PF_pp" + fitTag + ".root";
  TFile *fN = TFile::Open(nomName), *fI = TFile::Open(ipName);
  if(!fN || !fI){ printf("ERROR: inputs (run plotCSVv2TagEffFromIP3DFits_pp_PF.C first)\n"); return; }
  TH1D *pN = (TH1D*) fN->Get("h_bPurity_nominal");
  const char *src[6] = {"bGS", "cMult", "fitRangeHigh", "JEU", "JER", "tplStat"};
  const char *wp[4] = {"loose", "medium", "shapes", "tight"};
  const TString vt = ip3dVarTag(fitTag);
  for(const char *w : wp){
    TH1D *pc = (TH1D*) fI->Get(Form("h_purAll_%s_pp", w));
    if(!pN || !pc){ printf("ERROR: histograms missing (h_purAll_%s_pp: rerun the efficiency macro)\n", w); return; }
    TH1D *p = (TH1D*) pN->Clone("h_bPurity_nominal"); p->SetDirectory(nullptr);
    const double rLo = pc->GetBinContent(1)/pN->GetBinContent(pN->FindBin(pc->GetBinCenter(1)));
    const double rHi = pc->GetBinContent(pc->GetNbinsX())/pN->GetBinContent(pN->FindBin(pc->GetBinCenter(pc->GetNbinsX())));
    printf("IP3D %s %s:", vt.Data(), w);
    for(int i = 1; i <= p->GetNbinsX(); i++){
      const double c = p->GetBinCenter(i);
      if(c < pc->GetXaxis()->GetXmin()){ p->SetBinContent(i, pN->GetBinContent(i)*rLo); p->SetBinError(i, pN->GetBinError(i)*rLo); }
      else if(c > pc->GetXaxis()->GetXmax()){ p->SetBinContent(i, pN->GetBinContent(i)*rHi); p->SetBinError(i, pN->GetBinError(i)*rHi); }
      else { const int j = pc->FindBin(c); p->SetBinContent(i, pc->GetBinContent(j)); p->SetBinError(i, pc->GetBinError(j)); }
      printf("  [%g,%g] %.3f (nom %.3f)", p->GetBinLowEdge(i), p->GetBinLowEdge(i+1), p->GetBinContent(i), pN->GetBinContent(i));
    }
    printf("\n");
    TFile *fo = TFile::Open(repo + Form("/rootFiles/systematics/bPuritySys_total_PFJets_pp_ip3d%s%s.root", vt.Data(), w), "RECREATE");
    p->Write();
    for(const char *k : {"h_sysRel_total", "h_sysAbs_total"}){ TH1 *h = (TH1*) fN->Get(k); if(h) h->Write(); }
    for(const char *s : src){ TH1 *h = (TH1*) fN->Get(Form("h_sysRel_%s", s)); if(h) h->Write(); }
    // h_bPurity_sysAbs carries the nominal purity as its content: rescale it to this purity
    TH1D *sa = (TH1D*) fN->Get("h_bPurity_sysAbs");
    if(sa){ TH1D *s2 = (TH1D*) sa->Clone("h_bPurity_sysAbs"); s2->SetDirectory(nullptr);
            for(int i = 1; i <= s2->GetNbinsX(); i++){ const double r = p->GetBinContent(i)/pN->GetBinContent(i); s2->SetBinContent(i, sa->GetBinContent(i)*r); s2->SetBinError(i, sa->GetBinError(i)*r); }
            s2->Write(); }
    TNamed info("info", Form("pp PF b purity of all muon-tagged jets from ln|IP3D| fits to the CSVv2 > %s tagged and untagged jets (plotCSVv2TagEffFromIP3DFits_pp_PF.C%s), 60-300 GeV; buffer bins = nominal x the edge-window ratio. Relative systematics copied from %s (borrowed).", w, fitTag.Data(), nomName.Data()));
    info.Write();
    fo->Close();
  }
}
