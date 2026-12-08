// ranges over 80-300 GeV of the purity sources (on the purity) and of their propagation, new vs previous nominal
TString rng(TH1 *h){ if(!h) return "-"; double a = 1e9, b = -1; for(int i = 1; i <= h->GetNbinsX(); i++){ double l = h->GetBinLowEdge(i); if(l < 79 || l > 299) continue; double y = 100*h->GetBinContent(i); a = TMath::Min(a, y); b = TMath::Max(b, y); } return Form("%.1f-%.1f", a, b); }
void dumpPur(){
  const TString S = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/", O = S + "backup_2026-12-07_preLightDJ/";
  const TString B = "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch.root";
  for(int old = 0; old < 2; old++){
    const TString D = old ? O : S; printf("\n######## %s\n", old ? "PREVIOUS" : "NEW");
    TFile *fp = TFile::Open(D + "bPuritySys_total_PFJets_pp_csvV2_2D7bins.root"), *fa = TFile::Open(D + "bPuritySys_PFJets_PbPb_csvV2_2D7bins.root");
    for(TString s : {"bGS","cMult","JEU","JER","fakeMuJet","total","uncorr"}){ printf("purity %-9s pp %s |", s.Data(), rng((TH1*) fp->Get("h_sysRel_" + s)).Data()); for(int c = 4; c > 0; c--) printf(" C%d %s", c, rng((TH1*) fa->Get(Form("h_sysRel_%s_C%d", s.Data(), c))).Data()); printf("\n"); }
    TFile *f = TFile::Open(D + B);
    for(TString s : {"bPurity_bGS","bPurity_cMult","bPurity"}){
      for(TString q : {"b_%s","b_PbPbOverPP_C%d","RCP_b_C%d","RCP_C%d_b"}){
        if(q == "b_%s"){ printf("%-14s b/Z    pp %s |", s.Data(), rng((TH1*) f->Get("h_sysRel_" + s + "_b_pp")).Data()); for(int c = 4; c > 0; c--) printf(" C%d %s", c, rng((TH1*) f->Get(Form("h_sysRel_%s_b_C%d", s.Data(), c))).Data()); printf("\n"); }
        else { TString line; for(int c = 4; c > 0; c--){ TH1 *h = (TH1*) f->Get("h_sysRel_" + s + "_" + Form(q.Data(), c)); if(h) line += Form(" C%d %s", c, rng(h).Data()); } if(line.Length()) printf("%-14s %-18s %s\n", s.Data(), q.Data(), line.Data()); }
      }
    }
  }
  TFile *f = TFile::Open(S + B); TIter it(f->GetListOfKeys()); TKey *k; int n = 0; while((k = (TKey*) it())){ TString x = k->GetName(); if(x.Contains("RCP") && x.Contains("sysRel_bPurity_bGS") && n++ < 6) printf("key %s\n", x.Data()); }
}
