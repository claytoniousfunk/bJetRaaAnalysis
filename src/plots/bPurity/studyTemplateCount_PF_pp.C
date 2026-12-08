// pp counterpart of studyTemplateCount_PF.C (2 vs 3 templates by the c-vs-light
// shape distinctness); pp PF data and toy-smeared PYTHIA templates.
// Usage, from src/plots/bPurity/:  root -l -b -q studyTemplateCount_PF_pp.C
#include "RooMsgService.h"
#include "../../../headers/functions/caloJetBPurityFit_pp.h"
#include "templateCountStudy.h"
void studyTemplateCount_PF_pp(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  const double W[6][2] = {{80,100},{100,120},{120,150},{150,200},{200,300},{300,500}};
  templateCountHeader();
  for(auto &w : W){
    TH1D *d = range05(projWin(fD, hName, w[0], w[1]), Form("d%.0f", w[0]));
    Tpl t = buildTemplates(fM, w[0], w[1]);
    templateCountRow("pp", w[0], w[1], d, t, bGSShiftNominal(), lightTailEdge(t));
  }
}
