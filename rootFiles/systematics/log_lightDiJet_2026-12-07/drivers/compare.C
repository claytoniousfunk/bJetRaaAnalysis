void compare(){
  const TString D="/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/";
  const TString P="bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins", S="_nIterOpt_noRecoFloor_normSep_noStitch_smoothSys.root";
  TFile *a=TFile::Open(D+P+S), *b=TFile::Open(D+P+"LightDJ"+S);
  printf("bins 80 90 100 110 120 135 150 200 300; nom = nominal\n");
  for(TString q : {"b_","b_PbPbOverPP_","bOverIncl_PbPbOverPP_","b_RCP_"}) for(TString s : {"pp","C4","C3","C2","C1"}){
    TH1 *h=(TH1*)a->Get("h_nom_"+q+s), *g=(TH1*)b->Get("h_nom_"+q+s); if(!h||!g) continue;
    TH1 *t=(TH1*)a->Get("h_sysRel_total_"+q+s), *u=(TH1*)b->Get("h_sysRel_total_"+q+s);
    TString l1, l2, l3; double mxR=0, mxS=0, mxT=0;
    for(int j=1;j<=h->GetNbinsX();j++){ double x=h->GetBinLowEdge(j); if(x<80||x>=300) continue;
      double r=g->GetBinContent(j)/h->GetBinContent(j), st=h->GetBinError(j)/h->GetBinContent(j); l1+=Form(" %.3f",g->GetBinContent(j)); l2+=Form(" %.3f",r);
      if(fabs(r-1)>fabs(mxR)) mxR=r-1; mxS=std::max(mxS,fabs(r-1)/st); if(t&&u){ double d=100*(u->GetBinContent(j)-t->GetBinContent(j)); if(fabs(d)>fabs(mxT)) mxT=d; } }
    printf("%-22s%-3s variant/nom:%s | max %+.1f%%, %.1f stat | total syst. change max %+.1f points\n", q.Data(), s.Data(), l2.Data(), 100*mxR, mxS, mxT);
  }
}
