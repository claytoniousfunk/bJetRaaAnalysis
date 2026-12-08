void cmpRes(){
  const TString D="/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/", n="bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch_smoothSys.root";
  TFile *a=TFile::Open(D+n), *b=TFile::Open(D+"backup_2026-12-07_preOutlier/"+n);
  for(int c=4;c>0;c--){ TH1 *h=(TH1*)a->Get(Form("h_nom_b_PbPbOverPP_C%d",c)), *g=(TH1*)b->Get(Form("h_nom_b_PbPbOverPP_C%d",c)), *s=(TH1*)a->Get(Form("h_sysRel_total_b_PbPbOverPP_C%d",c)), *t=(TH1*)b->Get(Form("h_sysRel_total_b_PbPbOverPP_C%d",c));
    printf("C%d R_Z(b) new/old -1 (%%):",c); for(int i=1;i<=h->GetNbinsX();i++){ if(h->GetBinLowEdge(i)<79||h->GetBinLowEdge(i)>299) continue; printf(" %+.1f",100*(h->GetBinContent(i)/g->GetBinContent(i)-1)); }
    printf("   | total syst change (points):"); for(int i=1;i<=h->GetNbinsX();i++){ if(h->GetBinLowEdge(i)<79||h->GetBinLowEdge(i)>299) continue; printf(" %+.1f",100*(s->GetBinContent(i)-t->GetBinContent(i))); } printf("\n"); }
}
