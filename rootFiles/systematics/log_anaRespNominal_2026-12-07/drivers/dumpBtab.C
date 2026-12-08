void dumpBtab(){
  TString S0 = gSystem->Getenv("DUMPDIR") ? gSystem->Getenv("DUMPDIR") : "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/"; TFile *f = TFile::Open(S0 + "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch_smoothSys.root");
  auto v = [&](TString n, double x){ TH1 *h = (TH1*) f->Get(n); return h ? 100.*h->GetBinContent(h->FindBin(x)) : -1.; };
  const char *C[4] = {"C4","C3","C2","C1"}, *L[4] = {"50--80\\%","30--50\\%","10--30\\%","0--10\\%"};
  auto row = [&](TString lab, TString q){ printf("    %s", lab.Data());
    for(double x : {85., 250.}){ double g = v("h_sysRel_bPurity_bGS_" + q, x), c = v("h_sysRel_bPurity_cMult_" + q, x);
      printf(" & %.1f & %.1f & %.1f & %.1f & %.1f & %.1f & %.1f & %.1f", v("h_sysRel_bPurity_" + q, x), sqrt(g*g + c*c), v("h_sysRel_JEU_" + q, x), v("h_sysRel_JER_" + q, x), v("h_sysRel_iterations_" + q, x), v("h_sysRel_unfoldingBias_" + q, x), v("h_sysRel_responseStat_" + q, x), v("h_sysRel_total_" + q, x)); }
    printf(" \\\\\n"); };
  row("pp", "b_pp"); for(int c = 0; c < 4; c++) row(TString("PbPb ") + L[c], TString("b_") + C[c]);
  printf("    \\hline\n"); for(int c = 0; c < 4; c++) row(TString(L[c]) + " / pp", TString("b_PbPbOverPP_") + C[c]);
  printf("    \\hline\n"); for(int c = 0; c < 4; c++) row(TString("($b$/incl) ") + L[c] + " / pp", TString("bOverIncl_PbPbOverPP_") + C[c]);
}
