// pp half of studyBGSLowPt_PF.C (2026-10-09): b purity per window with the nominal
// g->bb share (natural, PF) and with the share +0.175 below 120 GeV, natural above.
// Writes rootFiles/bPurityResults/bGSLowPt_PF_pp.root (h_bPurity_nominal, h_bPurity_bGSLowPt).
// Usage, from src/plots/bPurity/:  root -l -b -q studyBGSLowPt_PF_pp.C
#include "RooMsgService.h"
#include "../../../headers/functions/caloJetBPurityFit_pp.h"
void studyBGSLowPt_PF_pp(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  TH1D *hN = new TH1D("h_bPurity_nominal", ";jet p_{T} [GeV];b purity", NPt, ptEdges), *hL = new TH1D("h_bPurity_bGSLowPt", ";jet p_{T} [GeV];b purity", NPt, ptEdges);
  printf("pp  window   natural g->bb       +0.175 below 120 GeV\n");
  for(int i = 0; i < NPt; i++){
    const double lo = ptEdges[i], hi = ptEdges[i+1];
    TH1D *d = range05(projWin(fD, hName, lo, hi), Form("d%d", i)); if(!fittable(d)) continue;
    Tpl t = buildTemplates(fM, lo, hi); const double e = lightTailEdge(t);
    for(int k = 0; k < 2; k++){
      const double sh = (k == 1 && hi <= 120. + 1e-6) ? 0.175 : bGSShiftNominal();
      TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + sh)); double er, p = purityNominal(d, b, t, fitLo, e, &er);
      (k == 0 ? hN : hL)->SetBinContent(i+1, p); (k == 0 ? hN : hL)->SetBinError(i+1, er); delete b;
    }
    printf("    %3.0f-%3.0f   %.3f +- %.3f       %.3f%s\n", lo, hi, hN->GetBinContent(i+1), hN->GetBinError(i+1), hL->GetBinContent(i+1), hi <= 120. + 1e-6 ? "  (+0.175)" : "");
  }
  TFile *o = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bGSLowPt_PF_pp.root", "RECREATE"); hN->Write(); hL->Write(); o->Close();
}
