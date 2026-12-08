void compare(){
  const TString D="/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/";
  const TString P="bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins", S="_nIterOpt_noRecoFloor_normSep_noStitch";
  for(TString sm : {"","_smoothSys"}){
    TFile *a=TFile::Open(D+P+S+sm+".root"), *b=TFile::Open(D+P+"JESord4"+S+sm+".root");
    int n=0, nJ=0, nT=0, nO=0; TIter it(a->GetListOfKeys()); TKey *k;
    while((k=(TKey*)it())){ TH1 *h=dynamic_cast<TH1*>(a->Get(k->GetName())); if(!h) continue; TH1 *g=(TH1*)b->Get(k->GetName()); TString nm=k->GetName(); n++;
      bool d=!g; if(g) for(int j=0;j<=h->GetNbinsX()+1;j++) if(fabs(h->GetBinContent(j)-g->GetBinContent(j))>1e-9*(1+fabs(h->GetBinContent(j)))) d=true;
      if(!d) continue; if(nm.Contains("JEU")) nJ++; else if(nm.Contains("total")) nT++; else { nO++; printf("   other differs: %s\n",nm.Data()); } }
    printf("\n===== %s: %d histograms, differ: %d JES, %d total, %d other\n", sm=="" ? "RAW" : "SMOOTHED", n, nJ, nT, nO);
    printf("nominal (order 3) -> order 4, %%, bins 80 90 100 110 120 135 150 200 300\n");
    for(TString q : {"b_","b_PbPbOverPP_","bOverIncl_PbPbOverPP_","b_RCP_"}) for(TString s : {"pp","C4","C3","C2","C1"}){
      for(TString what : {"JEU","total"}){
        const TString hn = what=="JEU" ? "h_sysRel_JEU_"+q+s : "h_sysRel_total_"+q+s;
        TH1 *h=(TH1*)a->Get(hn), *g=(TH1*)b->Get(hn); if(!h||!g) continue;
        printf("%-5s %-22s%-3s", what.Data(), q.Data(), s.Data()); double mx=0;
        for(int j=1;j<=h->GetNbinsX();j++){ double x=h->GetBinLowEdge(j); if(x<80||x>=300) continue; double u=100*h->GetBinContent(j), v=100*g->GetBinContent(j); printf(" %4.1f>%4.1f",u,v); if(fabs(v-u)>fabs(mx)) mx=v-u; }
        printf("   max %+.1f\n",mx);
      }
    }
  }
}
