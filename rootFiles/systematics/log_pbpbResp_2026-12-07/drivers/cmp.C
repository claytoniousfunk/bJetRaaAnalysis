void cmp(){
  TString d = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins";
  TString tail = "_nIterOpt_noRecoFloor_normSep_noStitch";
  const char *s[4] = {"C4","C3","C2","C1"}, *l[4] = {"50-80%","30-50%","10-30%","0-10%"};
  const char *v[3] = {"", "RespDJ", "RespComb"};
  TFile *f[3], *g[3];
  for(int i = 0; i < 3; i++){ f[i] = TFile::Open(d+v[i]+tail+".root"); g[i] = TFile::Open(d+v[i]+tail+"_smoothSys.root"); }
  const char *q[3] = {"b_PbPbOverPP", "bOverIncl_PbPbOverPP", "b_RCP"};
  for(int iq = 0; iq < 3; iq++){
    printf("\n######## %s : ratio variant / nominal; then stat %% (nom, DJ, comb); responseStat %%; total syst %% (smoothed)\n", q[iq]);
    for(int c = 0; c < 4; c++){
      TH1D *h0 = (TH1D*) f[0]->Get(Form("h_nom_%s_%s", q[iq], s[c])); if(!h0) continue;
      printf("== %s\n  bin      nominal | DJ/nom  comb/nom | stat          | respStat       | total syst\n", l[c]);
      for(int b = h0->FindBin(80.1); b <= h0->FindBin(299.9); b++){
        printf("  %3.0f-%3.0f  %.3f  |", h0->GetBinLowEdge(b), h0->GetBinLowEdge(b)+h0->GetBinWidth(b), h0->GetBinContent(b));
        for(int i = 1; i < 3; i++) printf("  %.3f", ((TH1D*) f[i]->Get(h0->GetName()))->GetBinContent(b)/h0->GetBinContent(b));
        printf(" |");
        for(int i = 0; i < 3; i++){ TH1D *h = (TH1D*) f[i]->Get(Form("h_statRel_%s_%s", q[iq], s[c])); printf(" %4.1f", h ? 100*h->GetBinContent(b) : -1.); }
        printf(" |");
        for(int i = 0; i < 3; i++){ TH1D *h = (TH1D*) f[i]->Get(Form("h_sysRel_responseStat_%s_%s", q[iq], s[c])); printf(" %4.1f", h ? 100*h->GetBinContent(b) : -1.); }
        printf(" |");
        for(int i = 0; i < 3; i++){ TH1D *h = (TH1D*) g[i]->Get(Form("h_sysRel_total_%s_%s", q[iq], s[c])); printf(" %4.1f", h ? 100*h->GetBinContent(b) : -1.); }
        printf("\n");
      }
    }
  }
}
