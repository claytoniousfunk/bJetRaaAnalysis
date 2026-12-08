// every b-jet value quoted in Results / OpenItems prose: value(stat, syst) per bin
void dumpRes(){
  const TString S = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/";
  TFile *f = TFile::Open(S + "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch_smoothSys.root");
  const double e[9] = {80,90,100,110,120,135,150,200,300};
  std::vector<TString> q;
  for(TString p : {"b_PbPbOverPP_C", "bOverIncl_PbPbOverPP_C"}) for(int c = 4; c > 0; c--) q.push_back(p + Form("%d", c));
  for(TString p : {"RCP_C%d_b", "RCP_C%d_bOverIncl"}) for(int c = 3; c > 0; c--) q.push_back(Form(p.Data(), c));
  TIter it(f->GetListOfKeys()); TKey *k; 
  while((k = (TKey*) it())){ TString n = k->GetName(); if(n.BeginsWith("h_nom_") && (n.Contains("Frac") || n.Contains("frac") || n.Contains("bOverIncl_pp") || n.Contains("bOverIncl_C"))) printf("%% has %s\n", n.Data()); }
  for(auto n : q){ TH1 *h = (TH1*) f->Get("h_nom_" + n); if(!h){ printf("missing %s\n", n.Data()); continue; }
    TH1 *st = (TH1*) f->Get("h_statRel_" + n), *sy = (TH1*) f->Get("h_sysRel_total_" + n);
    printf("%-28s", n.Data());
    for(int i = 0; i < 8; i++){ int b = h->FindBin(e[i] + 1.); double v = h->GetBinContent(b);
      printf(" | %.0f: %.2f(%.2f,%.2f) %.1f%%", e[i], v, v*st->GetBinContent(b), v*sy->GetBinContent(b), 100.*sy->GetBinContent(b)); }
    printf("\n"); }
}
