#include "/home/clayton/Analysis/code/bJetRaaAnalysis/headers/functions/jeuShift.h"
void dumpMore(){
  const TString R = "/home/clayton/Analysis/code/bJetRaaAnalysis", S = R + "/rootFiles/systematics/", B = "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch";
  TFile *r = TFile::Open(S + B + ".root"), *s = TFile::Open(S + B + "_smoothSys.root");
  auto row = [&](TFile *f, TString n, const char *tag){ TH1 *h = (TH1*) f->Get(n); if(!h){ printf("missing %s\n", n.Data()); return; } printf("%-6s %-44s", tag, n.Data()); for(int i = 1; i <= h->GetNbinsX(); i++){ double l = h->GetBinLowEdge(i); if(l < 79 || l > 299) continue; printf(" %5.1f", 100*h->GetBinContent(i)); } printf("\n"); };
  for(TString q : {"b_PbPbOverPP_C4","b_PbPbOverPP_C3","b_PbPbOverPP_C2","b_PbPbOverPP_C1","bOverIncl_PbPbOverPP_C4","bOverIncl_PbPbOverPP_C3","bOverIncl_PbPbOverPP_C2","bOverIncl_PbPbOverPP_C1","b_RCP_C1","b_RCP_C2","b_RCP_C3","bOverIncl_RCP_C1","bOverIncl_RCP_C2","bOverIncl_RCP_C3"})
    for(TString src : {"iterations","unfoldingBias","responseStat","JEU","total"}){
      if(src == "JEU" && !q.Contains("RCP")) continue;
      if(src == "total" && !q.Contains("PbPbOverPP_C1")) continue;
      if(src != "JEU") row(r, "h_sysRel_" + src + "_" + q, "raw");
      row(s, "h_sysRel_" + src + "_" + q, "smooth");
    }
  // third-order fit of the 0-10% measured b spectrum (OpenItems / JES paragraph)
}
