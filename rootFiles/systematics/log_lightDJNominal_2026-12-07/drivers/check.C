// new nominal against the LightDJ variant (central values) and against the previous nominal (pp unchanged)
void check(){
  const TString D="/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/", B=D+"backup_2026-12-07_preLightDJ/";
  const TString P="bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins";
  const TString s="_nIterOpt_noRecoFloor_normSep_noStitch_smoothSys.root";
  TFile *a=TFile::Open(D+P+s), *v=TFile::Open(D+P+"LightDJ_nIterOpt_noRecoFloor_normSep_noStitch.root"), *o=TFile::Open(B+P+s);
  if(!o) o=(TFile*)gROOT->GetListOfFiles()->FindObject(B+P+s);
  printf("files %d %d %d\n",!!a,!!v,!!o); if(!a||!o) return;
  double mxV=0; int nV=0,nPP=0,nPPd=0; TString worst;
  TIter it(a->GetListOfKeys()); TKey *k;
  while((k=(TKey*)it())){ TString n=k->GetName(); TH1 *h=dynamic_cast<TH1*>(a->Get(n)); if(!h) continue;
    TH1 *g=v?(TH1*)v->Get(n):nullptr, *p=(TH1*)o->Get(n);
    if(n.BeginsWith("h_nom_")&&g){ nV++; for(int j=1;j<=h->GetNbinsX();j++){ double x=g->GetBinContent(j)?fabs(h->GetBinContent(j)/g->GetBinContent(j)-1):0; if(x>mxV){mxV=x;worst=n;} } }
    if((n.EndsWith("_pp")||n.Contains("_pp_"))&&!n.Contains("PbPbOverPP")&&p){ nPP++; for(int j=1;j<=h->GetNbinsX();j++) if(fabs(h->GetBinContent(j)-p->GetBinContent(j))>1e-9*(1+fabs(p->GetBinContent(j)))){ nPPd++; break; } }
  }
  printf("central values vs variant: %d histograms, max rel diff %.2e %s\n",nV,mxV,worst.Data());
  printf("pp histograms vs previous nominal: %d, %d differ\n",nPP,nPPd);
}
