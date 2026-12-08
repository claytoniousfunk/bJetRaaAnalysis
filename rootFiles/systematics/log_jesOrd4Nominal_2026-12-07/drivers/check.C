void check(){
  const TString D="/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/";
  const TString P="bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins";
  for(TString s : {"","_noRecoFloor_normSep_noStitch","_noRecoFloor_normSep_noStitch_smoothSys"}){
    TFile *a=TFile::Open(D+P+"_nIterOpt"+s+".root"), *b=TFile::Open(D+P+"JESord4_nIterOpt"+s+".root"); if(!b) continue;
    int n=0,nd=0; TIter it(a->GetListOfKeys()); TKey *k;
    while((k=(TKey*)it())){ TH1 *h=dynamic_cast<TH1*>(a->Get(k->GetName())); if(!h) continue; TH1 *g=(TH1*)b->Get(k->GetName()); n++; bool d=!g;
      if(g) for(int j=0;j<=h->GetNbinsX()+1;j++) if(fabs(h->GetBinContent(j)-g->GetBinContent(j))>1e-9*(1+fabs(h->GetBinContent(j)))) d=true; if(d) nd++; }
    printf("nominal%s vs order-4 variant: %d histograms, %d differ\n",s.Data(),n,nd);
  }
}
