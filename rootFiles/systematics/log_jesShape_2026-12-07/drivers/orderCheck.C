#include "/home/clayton/Analysis/code/bJetRaaAnalysis/headers/functions/jeuShift.h"
void orderCheck(){
  const TString repo="/home/clayton/Analysis/code/bJetRaaAnalysis", D=repo+"/rootFiles/systematics/";
  TFile *fB=TFile::Open(D+"bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch.root");
  TFile *fI=TFile::Open(D+"inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_pt7bins.root");
  TFile *fS=TFile::Open(repo+"/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp_csvV2_2D7bins_nIterOpt.root");
  const char *sys[5]={"pp","C4","C3","C2","C1"};
  auto dPP=jeuDelta((repo+"/JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_Uncertainty_AK4PF.txt").Data());
  auto dAA=jeuDelta((repo+"/JetEnergyCorrections/Autumn18_HI_V8_MC_Uncertainty_AK4PF.txt").Data());
  printf("b jets, reco level: max over up/down of the |shift| (%%), bins 80-300\n");
  for(int s=0;s<5;s++){
    TH1D *m;
    if(s==0){ m=(TH1D*)fS->Get("h_bJetPt")->Clone("pp"); for(int j=1;j<=m->GetNbinsX();j++){ m->SetBinContent(j,m->GetBinContent(j)*m->GetBinWidth(j)); m->SetBinError(j,m->GetBinError(j)*m->GetBinWidth(j)); } }
    else m=(TH1D*)fB->Get(Form("h_bJEU_measNom_%s",sys[s]));
    const auto &d = s==0?dPP:dAA;
    std::vector<double> v[3];
    for(int ord=2;ord<=4;ord++){
      TH1D *u=jeuShiftSpectrumFit(m,d,+1,Form("u%d%d",s,ord),ord), *l=jeuShiftSpectrumFit(m,d,-1,Form("l%d%d",s,ord),ord);
      for(int j=1;j<=m->GetNbinsX();j++){ double a=m->GetBinLowEdge(j); if(a<80||a>=300) continue; double c=m->GetBinContent(j); v[ord-2].push_back(100*std::max(fabs(u->GetBinContent(j)/c-1),fabs(l->GetBinContent(j)/c-1))); }
    }
    const char *nm[3]={"order2","order3","order4"};
    for(int o=0;o<3;o++){ printf("%-3s %s:",sys[s],nm[o]); for(double x:v[o]) printf(" %5.1f",x); printf("\n"); }
    for(int o:{0,2}){ double mx=0,mxLow=0; for(size_t i=0;i<v[1].size();i++){ double df=fabs(v[o][i]-v[1][i]); mx=std::max(mx,df); if(i<v[1].size()-2) mxLow=std::max(mxLow,df); } printf("     max |%s - order3| = %.1f points (below 150 GeV %.1f)\n",nm[o],mx,mxLow); }
  }
  printf("\ninclusive, local quadratic: max |half-width h - 0.3| of the reco shift over 80-300 GeV (points); median in ()\n");
  for(int s=0;s<5;s++){
    TH1D *m=(TH1D*)fI->Get(Form("h_jeuDataMeas_%s",sys[s])); const auto &d=s==0?dPP:dAA;
    printf("%-3s",sys[s]);
    for(double hw:{0.2,0.4}){ std::vector<double> df;
      for(int sg:{+1,-1}){ TH1D *a=jeuShiftSpectrumLocal(m,d,sg,Form("a%d%d%d",s,sg+1,(int)(10*hw)),hw), *b=jeuShiftSpectrumLocal(m,d,sg,Form("b%d%d%d",s,sg+1,(int)(10*hw)),0.3);
        for(int j=1;j<=m->GetNbinsX();j++){ double x=m->GetBinLowEdge(j),c=m->GetBinContent(j); if(x<80||x>=300||c<=0) continue; df.push_back(100*fabs(a->GetBinContent(j)-b->GetBinContent(j))/c); } }
      std::sort(df.begin(),df.end()); printf("  h=%.1f max %.1f (%.1f)",hw,df.back(),df[df.size()/2]); }
    printf("\n");
  }
}
