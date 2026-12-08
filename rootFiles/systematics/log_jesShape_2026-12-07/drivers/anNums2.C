void anNums2(){
  const TString repo="/home/clayton/Analysis/code/bJetRaaAnalysis", D=repo+"/rootFiles/systematics/";
  TFile *f=TFile::Open(D+"bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch.root");
  TIter it(f->GetListOfKeys()); TKey *k;
  while((k=(TKey*)it())){ TString n=k->GetName(); if(!((n.BeginsWith("h_sysRel_JEU_")&&n.Contains("RCP"))||(n.BeginsWith("h_varRel_JEU_")&&n.Contains("incl")))) continue;
    TH1 *h=(TH1*)f->Get(n); printf("%-45s",n.Data()); for(int j=1;j<=h->GetNbinsX();j++){ double a=h->GetBinLowEdge(j); if(a<80||a>=300) continue; printf(" %6.1f",100*h->GetBinContent(j)); } printf("\n"); }
  TFile *a=TFile::Open(repo+"/rootFiles/JEU/jeuShiftMC_bJets_PF_7bins.root"), *b=TFile::Open(repo+"/rootFiles/systematics/log_jesShape_2026-12-07/jeuShiftMC_bJets_PF_7bins.before.root");
  int nd=0,n=0; double mx=0; TIter it2(a->GetListOfKeys());
  while((k=(TKey*)it2())){ TH1 *h=dynamic_cast<TH1*>(a->Get(k->GetName())); if(!h) continue; TH1 *g=(TH1*)b->Get(k->GetName()); n++; if(!g){nd++;continue;} double m=0; for(int j=0;j<=h->GetNbinsX()+1;j++) m=std::max(m,fabs(h->GetBinContent(j)-g->GetBinContent(j))); if(m>1e-9) nd++; mx=std::max(mx,m); }
  printf("jeuShiftMC: %d histograms, %d differ, max abs diff %g\n",n,nd,mx);
}
