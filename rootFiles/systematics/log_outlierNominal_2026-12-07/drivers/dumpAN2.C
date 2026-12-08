// LaTeX rows for the AN Results tables from the smoothSys results files (value +- stat +- total syst)
TFile *fI, *fB;
TString cell(TFile *f, TString q, double lo, double hi, double sc = 1., int dig = 3){
  TH1 *h = (TH1*) f->Get("h_nom_" + q), *s = (TH1*) f->Get("h_sysRel_total_" + q), *st = (TH1*) f->Get("h_statRel_" + q);
  if(!h || !s){ return "MISSING"; }
  // value over [lo, hi): single bin expected
  int b = h->FindBin(lo + 1e-3); if(fabs(h->GetBinLowEdge(b) - lo) > 1e-3 || fabs(h->GetXaxis()->GetBinUpEdge(b) - hi) > 1e-3) return Form("BINNING %g-%g", lo, hi);
  double v = h->GetBinContent(b), e = st ? st->GetBinContent(b)*v : h->GetBinError(b), sy = s->GetBinContent(b)*v;
  return Form("$%.*f \\pm %.*f \\pm %.*f$", dig, sc*v, dig, sc*e, dig, sc*sy); }
double norm(TFile *f, TString q){ TH1 *h = (TH1*) f->Get("h_normRel_total_" + q); return h ? 100.*h->GetBinContent(h->FindBin(100.)) : -1; }
void dumpAN2(){
  TString S0 = gSystem->Getenv("DUMPDIR") ? gSystem->Getenv("DUMPDIR") : "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/"; const char *S = S0.Data();
  fI = TFile::Open(TString(S) + "inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys.root");
  fB = TFile::Open(TString(S) + "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch_smoothSys.root");
  const char *C[4] = {"C4","C3","C2","C1"};
  // check: stat from h_statRel vs h_nom error
  { TH1 *h = (TH1*) fI->Get("h_nom_PbPbOverPP_C4_incl"), *st = (TH1*) fI->Get("h_statRel_PbPbOverPP_C4_incl"); int b = h->FindBin(85); printf("%% check incl stat: err %.4f statRel*v %.4f\n", h->GetBinError(b), st ? st->GetBinContent(b)*h->GetBinContent(b) : -1); }
  printf("%% ===== inclusive RZ / RCP\n");
  double il[6] = {80,110,150,200,280,350}, ih[6] = {90,130,180,240,350,500};
  for(int i = 0; i < 6; i++){ printf("    %.0f--%.0f", il[i], ih[i]);
    for(int c = 0; c < 4; c++) printf(" & %s", cell(fI, Form("PbPbOverPP_%s_incl", C[c]), il[i], ih[i]).Data());
    for(int c = 1; c < 4; c++) printf(" & %s", cell(fI, Form("RCP_%s_incl", C[c]), il[i], ih[i]).Data());
    printf(" \\\\\n"); }
  printf("%% norm RZ incl: "); for(int c = 0; c < 4; c++) printf("%.1f ", norm(fI, Form("PbPbOverPP_%s_incl", C[c]))); printf(" RCP: "); for(int c = 1; c < 4; c++) printf("%.1f ", norm(fI, Form("RCP_%s_incl", C[c]))); printf("\n");
  double bl[8] = {80,90,100,110,120,135,150,200}, bh[8] = {90,100,110,120,135,150,200,300};
  printf("%% ===== RZ b\n");
  for(int i = 0; i < 8; i++){ printf("    %.0f--%.0f", bl[i], bh[i]); for(int c = 0; c < 4; c++) printf(" & %s", cell(fB, Form("b_PbPbOverPP_%s", C[c]), bl[i], bh[i]).Data()); printf(" \\\\\n"); }
  printf("%% ===== RCP b\n");
  for(int i = 0; i < 8; i++){ printf("    %.0f--%.0f &", bl[i], bh[i]); for(int c = 1; c < 4; c++) printf(" & %s", cell(fB, Form("b_RCP_%s", C[c]), bl[i], bh[i]).Data()); printf(" \\\\\n"); }
  printf("%% norm RZ b: "); for(int c = 0; c < 4; c++) printf("%.1f ", norm(fB, Form("b_PbPbOverPP_%s", C[c]))); printf(" RCP b: "); for(int c = 1; c < 4; c++) printf("%.1f ", norm(fB, Form("b_RCP_%s", C[c]))); printf("\n");
  printf("%% ===== double ratio\n");
  for(int i = 0; i < 8; i++){ printf("    %.0f--%.0f &", bl[i], bh[i]); for(int c = 0; c < 4; c++) printf(" & %s", cell(fB, Form("bOverIncl_PbPbOverPP_%s", C[c]), bl[i], bh[i]).Data()); printf(" \\\\\n"); }
  printf("%% ===== RCP double\n");
  for(int i = 0; i < 8; i++){ printf("    %.0f--%.0f & &", bl[i], bh[i]); for(int c = 1; c < 4; c++) printf(" & %s", cell(fB, Form("bOverIncl_RCP_%s", C[c]), bl[i], bh[i]).Data()); printf(" \\\\\n"); }
  printf("%% ===== b fraction\n");
  for(int i = 0; i < 8; i++){ printf("    %.0f--%.0f & %s", bl[i], bh[i], cell(fB, "bOverIncl_pp", bl[i], bh[i], 100., 2).Data()); for(int c = 0; c < 4; c++) printf(" & %s", cell(fB, Form("bOverIncl_%s", C[c]), bl[i], bh[i], 100., 2).Data()); printf(" \\\\\n"); }
  printf("%% norm double: "); for(int c = 0; c < 4; c++) printf("%.1f ", norm(fB, Form("bOverIncl_PbPbOverPP_%s", C[c]))); printf("\n");
}
