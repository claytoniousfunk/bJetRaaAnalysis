#include "/home/clayton/Analysis/code/bJetRaaAnalysis/headers/functions/jeuShift.h"
void anNums(){
  const TString repo="/home/clayton/Analysis/code/bJetRaaAnalysis", D=repo+"/rootFiles/systematics/";
  const TString n="bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch.root";
  TFile *f=TFile::Open(D+n), *o=TFile::Open(D+"measuredShape_2026-12-07/"+n), *mc=TFile::Open(repo+"/rootFiles/JEU/jeuShiftMC_bJets_PF_7bins.root");
  const char *sys[5]={"pp","C4","C3","C2","C1"};
  auto vals=[&](TH1D *h){ std::vector<std::pair<double,double>> v; for(int j=1;j<=h->GetNbinsX();j++){ double a=h->GetBinLowEdge(j); if(a<80||a>=300) continue; v.push_back({a,100*fabs(h->GetBinContent(j))}); } return v; };
  for(TString pre : {"b_","b_PbPbOverPP_","bOverIncl_PbPbOverPP_","bOverIncl_"}) for(int s=0;s<5;s++){
    if(pre.Contains("PbPbOverPP")&&s==0) continue;
    TH1D *a=(TH1D*)f->Get("h_sysRel_JEU_"+pre+sys[s]), *b=(TH1D*)o->Get("h_sysRel_JEU_"+pre+sys[s]); if(!a||!b){ printf("missing %s%s\n",pre.Data(),sys[s]); continue; }
    auto va=vals(a), vb=vals(b); double lo=1e9,hi=0; printf("%-22s%-3s fit:",pre.Data(),sys[s]); for(auto &x:va){ printf(" %4.1f",x.second); lo=std::min(lo,x.second); hi=std::max(hi,x.second);} printf("   [%.1f, %.1f]\n%25s meas:",lo,hi,"");
    for(auto &x:vb) printf(" %4.1f",x.second); printf("\n");
    if(pre=="b_"){ TH1D *u=(TH1D*)mc->Get(Form("h_jeuRatio_up_%s",sys[s])), *d=(TH1D*)mc->Get(Form("h_jeuRatio_down_%s",sys[s]));
      printf("%25s MC  :",""); for(auto &x:va){ int j=u->FindBin(x.first+1); printf(" %4.1f",100*std::max(fabs(u->GetBinContent(j)-1),fabs(d->GetBinContent(j)-1))); } printf("\n"); }
  }
  auto dPP=jeuDelta((repo+"/JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_Uncertainty_AK4PF.txt").Data());
  auto dAA=jeuDelta((repo+"/JetEnergyCorrections/Autumn18_HI_V8_MC_Uncertainty_AK4PF.txt").Data());
  printf("\nreco-level up / down (%%) of the MEASURED spectrum, bins 80-300\n");
  for(int s=1;s<5;s++){ TH1D *m=(TH1D*)f->Get(Form("h_bJEU_measNom_%s",sys[s]));
    for(int sg:{1,-1}){ TH1D *x=jeuShiftSpectrum(m,dAA,sg,Form("x%d%d",s,sg+1)); printf("%-3s %+d:",sys[s],sg); for(int j=1;j<=m->GetNbinsX();j++){ double a=m->GetBinLowEdge(j); if(a<80||a>=300) continue; printf(" %6.1f",100*(x->GetBinContent(j)/m->GetBinContent(j)-1)); } printf("\n"); } }
}
