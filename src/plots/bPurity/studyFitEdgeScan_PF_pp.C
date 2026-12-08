// pp half of studyFitEdgeScan_PF.C (2026-10-09): purity and chi2/ndf vs the upper ptRel
// fit edge, 3.0 .. 5.0 GeV. Writes rootFiles/bPurityResults/fitEdgeScan_PF_pp.root.
// Usage, from src/plots/bPurity/:  root -l -b -q studyFitEdgeScan_PF_pp.C
#include "RooMsgService.h"
#include "../../../headers/functions/caloJetBPurityFit_pp.h"
#include "templateEdgeScan.h"
void studyFitEdgeScan_PF_pp(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); fitEdgeRule = kEdgeLC98;   // "nominal" column = the pre-2026-10-09 light+c 0.98 edge
  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  TH1D *hp[NEdgeScan], *hc[NEdgeScan];
  for(int k = 0; k < NEdgeScan; k++){ hp[k] = new TH1D(Form("h_purity_edge%.1f", edgeScan[k]), "", NPt, ptEdges); hc[k] = new TH1D(Form("h_chi2ndf_edge%.1f", edgeScan[k]), "", NPt, ptEdges); }
  edgeScanHeader();
  for(int i = 0; i < NPt; i++){ const double lo = ptEdges[i], hi = ptEdges[i+1];
    TH1D *d = range05(projWin(fD, hName, lo, hi), Form("d%d", i)); if(!fittable(d) || lo < 80. - 1e-6) continue;
    Tpl t = buildTemplates(fM, lo, hi); edgeScanRow("pp", lo, hi, d, t, bGSShiftNominal(), 1., hp, hc, i + 1); }
  TFile *o = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/fitEdgeScan_PF_pp.root", "RECREATE");
  for(int k = 0; k < NEdgeScan; k++){ hp[k]->Write(); hc[k]->Write(); } o->Close();
}
