TString rng(TH1 *h){ if(!h) return "-"; double a = 1e9, b = -1; for(int i = 1; i <= h->GetNbinsX(); i++){ double l = h->GetBinLowEdge(i); if(l < 79 || l > 299) continue; double y = 100*h->GetBinContent(i); a = TMath::Min(a, y); b = TMath::Max(b, y); } return Form("%.1f-%.1f", a, b); }
void dumpPurRCP(){
  TFile *f = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch.root");
  for(TString s : {"bPurity_bGS","bPurity_cMult","bPurity"}){ printf("%-14s RCP", s.Data()); for(int c = 3; c > 0; c--) printf(" C%d %s", c, rng((TH1*) f->Get(Form("h_sysRel_%s_b_RCP_C%d", s.Data(), c))).Data()); printf("\n"); }
  // JES on R_Z(b), 0-10%, bin by bin (raw) and smoothed, for OpenItems / review list
  TFile *g = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch_smoothSys.root");
  for(int i = 1; i <= 20; i++){ TH1 *h = (TH1*) f->Get("h_sysRel_JEU_b_PbPbOverPP_C1"), *s = (TH1*) g->Get("h_sysRel_JEU_b_PbPbOverPP_C1"); if(i > h->GetNbinsX()) break; double l = h->GetBinLowEdge(i); if(l < 79 || l > 299) continue; printf("JES RZb C1 %.0f raw %.1f smooth %.1f\n", l, 100*h->GetBinContent(i), 100*s->GetBinContent(i)); }
}
