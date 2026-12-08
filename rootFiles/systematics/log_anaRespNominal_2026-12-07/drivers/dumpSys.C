// numbers for the AN systematics section: values at single bins and ranges (smoothSys = after smoothing, raw = before)
TFile *fIs, *fIr, *fBs, *fBr;
double v(TFile *f, TString n, double x){ TH1 *h = (TH1*) f->Get(n); if(!h) return -1; return 100.*h->GetBinContent(h->FindBin(x)); }
TString rng(TFile *f, TString n, double lo, double hi){ TH1 *h = (TH1*) f->Get(n); if(!h) return "-"; double a = 1e9, b = -1;
  for(int i = 1; i <= h->GetNbinsX(); i++){ double l = h->GetBinLowEdge(i); if(l < lo - 1e-6 || l >= hi - 1e-6) continue; double y = 100*h->GetBinContent(i); a = TMath::Min(a, y); b = TMath::Max(b, y); }
  return fabs(a - b) < 0.05 ? Form("%.1f", a) : Form("%.1f--%.1f", a, b); }
void dumpSys(){
  TString S0 = gSystem->Getenv("DUMPDIR") ? gSystem->Getenv("DUMPDIR") : "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/"; const char *S = S0.Data();
  TString I = "inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch", B = "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch";
  fIs = TFile::Open(TString(S) + I + "_smoothSys.root"); fIr = TFile::Open(TString(S) + I + ".root"); fBs = TFile::Open(TString(S) + B + "_smoothSys.root"); fBr = TFile::Open(TString(S) + B + ".root");
  const char *C[4] = {"C4","C3","C2","C1"}, *L[4] = {"50--80\\%","30--50\\%","10--30\\%","0--10\\%"};
  printf("== tab:sysInclSummary (smoothed) JEU JER total at 80-90 | 200-240\n");
  auto rowI = [&](TString lab, TString q){ printf("    %-22s", lab.Data()); for(double x : {85., 220.}) for(TString s : {"JEU","JER","total"}) printf(" & %.1f", v(fIs, "h_sysRel_" + s + "_" + q, x)); printf(" \\\\\n"); };
  rowI("pp", "pp_incl"); for(int c = 0; c < 4; c++) rowI(TString("PbPb ") + L[c], TString(C[c]) + "_incl");
  for(int c = 0; c < 4; c++) rowI(TString(L[c]) + " / pp", TString("PbPbOverPP_") + C[c] + "_incl");
  for(int c = 1; c < 4; c++) rowI(TString(L[c]) + " / 50--80\\%", TString("RCP_") + C[c] + "_incl");
  printf("== incl JEU on RZ raw 80-400 | smoothed 80-400 | total smoothed 80-400\n");
  for(int c = 0; c < 4; c++){ TString q = TString("PbPbOverPP_") + C[c] + "_incl"; printf("  %s raw %s  smooth %s  total %s  JER %s\n", L[c], rng(fIr, "h_sysRel_JEU_" + q, 80, 400).Data(), rng(fIs, "h_sysRel_JEU_" + q, 80, 400).Data(), rng(fIs, "h_sysRel_total_" + q, 80, 400).Data(), rng(fIs, "h_sysRel_JER_" + q, 80, 400).Data()); }
  printf("== incl spectra JEU smoothed 80-400: pp %s", rng(fIs, "h_sysRel_JEU_pp_incl", 80, 400).Data()); for(int c = 0; c < 4; c++) printf(" %s %s", C[c], rng(fIs, TString("h_sysRel_JEU_") + C[c] + "_incl", 80, 400).Data()); printf("\n");
  printf("== tab:sysBSummary-like (smoothed) at 80-90 | 150-200 | 200-300: JEU JER pur_bGS pur_cMult pur_unc iter unfBias total\n");
  const char *src[8] = {"JEU","JER","bPurity_bGS","bPurity_cMult","bPurity","iterations","unfoldingBias","total"};
  auto rowB = [&](TString lab, TString q){ printf("  %-22s", lab.Data()); for(double x : {85., 175., 250.}){ printf(" |"); for(int k = 0; k < 8; k++) printf(" %.1f", v(fBs, TString("h_sysRel_") + src[k] + "_" + q, x)); } printf("\n"); };
  rowB("pp b", "b_pp"); for(int c = 0; c < 4; c++) rowB(TString("b ") + L[c], TString("b_") + C[c]);
  for(int c = 0; c < 4; c++) rowB(TString("RZb ") + L[c], TString("b_PbPbOverPP_") + C[c]);
  for(int c = 0; c < 4; c++) rowB(TString("DR ") + L[c], TString("bOverIncl_PbPbOverPP_") + C[c]);
  for(int c = 1; c < 4; c++) rowB(TString("RCPb ") + L[c], TString("b_RCP_") + C[c]);
  for(int c = 1; c < 4; c++) rowB(TString("RCPdr ") + L[c], TString("bOverIncl_RCP_") + C[c]);
  printf("== ranges 80-300 smoothed (raw 80-300) per source\n");
  for(TString qq : {"b_PbPbOverPP_", "bOverIncl_PbPbOverPP_"}) for(int c = 0; c < 4; c++){ TString q = qq + C[c]; printf("  %-26s", q.Data());
    for(int k = 0; k < 8; k++) printf(" %s %s (%s) |", src[k], rng(fBs, TString("h_sysRel_") + src[k] + "_" + q, 80, 300).Data(), rng(fBr, TString("h_sysRel_") + src[k] + "_" + q, 80, 300).Data()); printf("\n"); }
  for(TString q : {"b_pp","b_C4","b_C3","b_C2","b_C1"}){ printf("  %-26s", q.Data()); for(int k = 0; k < 8; k++) printf(" %s %s (%s) |", src[k], rng(fBs, TString("h_sysRel_") + src[k] + "_" + q, 80, 300).Data(), rng(fBr, TString("h_sysRel_") + src[k] + "_" + q, 80, 300).Data()); printf("\n"); }
}
