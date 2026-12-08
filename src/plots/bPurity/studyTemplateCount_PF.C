// 2 vs 3 templates by the c-vs-light shape distinctness (2026-10-08 study, user):
// per window, if the c and light ptRel templates are compatible (shape chi2
// p-value >= 0.05) fit b vs light+c (1 parameter); if distinct fit b / c / light
// (2 parameters, the c multiplier Gaussian-constrained around PYTHIA with sigma
// 0.5; the free-c fit is shown too). PbPb here; pp: studyTemplateCount_PF_pp.C.
// Nominal domain (0-5 GeV) and fit edge (light+c 0.98), fake-ptRel as a fixed
// component. Row printer: templateCountStudy.h.
// Usage, from src/plots/bPurity/:  root -l -b -q studyTemplateCount_PF.C
#include "RooMsgService.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"
#include "templateCountStudy.h"
void studyTemplateCount_PF(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  TFile *fD = TFile::Open(dataPathPbPb); PHFiles ph; if(!fD || !openPH(ph)){ printf("ERROR: inputs\n"); return; }
  const double W[5][2] = {{80,100},{100,120},{120,150},{150,200},{200,300}};
  templateCountHeader();
  for(int c = 0; c < NCls; c++) for(auto &w : W){
    TH1D *d = dataWin(fD, c, w[0], w[1]); if(!d || !fittable(d)) continue;
    Tpl t = buildTemplatesPbPb(ph, c, w[0], w[1]);
    templateCountRow(clsTag[c], w[0], w[1], d, t, bGSShiftNominal(), lightTailEdge(t));
  }
}
