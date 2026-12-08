// pp must equal the backup; PbPb central values must equal the LightDJ variant
void checkPurity(){
  const TString s = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/", b = s + "backup_2026-12-07_preLightDJ/";
  for(int pb = 0; pb < 2; pb++){
    const TString n = pb ? "bPuritySys_PFJets_PbPb" : "bPuritySys_total_PFJets_pp";
    TFile *f = TFile::Open(s + n + "_csvV2_2D7bins.root"), *o = TFile::Open(b + n + "_csvV2_2D7bins.root"), *v = TFile::Open(s + n + "_csvV2_2D7binsLightDJ.root");
    if(!f || !v){ printf("missing %d %d\n", !f, !v); return; }
    if(!o){ printf("no backup %s\n", n.Data()); return; }
    int nh = 0, nd = 0; double mx = 0.;
    for(auto k : *f->GetListOfKeys()){
      TH1 *h = dynamic_cast<TH1*>(f->Get(k->GetName())), *g = dynamic_cast<TH1*>(o->Get(k->GetName()));
      if(!h || !g) continue; nh++; bool d = false;
      for(int i = 1; i <= h->GetNbinsX(); i++){ double x = fabs(h->GetBinContent(i) - g->GetBinContent(i)); if(x > 1e-9){ d = true; mx = TMath::Max(mx, x); } }
      if(d) nd++;
    }
    printf("%s vs backup: %d histograms, %d differ, max abs %.4g\n", n.Data(), nh, nd, mx);
    for(int c = pb ? 1 : 0; c < (pb ? 5 : 1); c++){
      const TString sf = pb ? Form("_C%d", c) : "";
      TH1 *h = (TH1*) f->Get("h_bPurity_nominal" + sf), *g = (TH1*) v->Get("h_bPurity_nominal" + sf), *r = (TH1*) f->Get("h_sysRel_total" + sf), *ro = (TH1*) o->Get("h_sysRel_total" + sf), *po = (TH1*) o->Get("h_bPurity_nominal" + sf);
      printf(" %s\n", pb ? Form("C%d", c) : "pp");
      for(int i = 1; i <= h->GetNbinsX(); i++)
        printf("   %3.0f-%3.0f  %.3f +- %.3f (old %.3f, variant %.3f)  syst %.1f%% (old %.1f%%)\n", h->GetBinLowEdge(i), h->GetXaxis()->GetBinUpEdge(i), h->GetBinContent(i), h->GetBinError(i), po->GetBinContent(i), g->GetBinContent(i), 100*r->GetBinContent(i), 100*ro->GetBinContent(i));
    }
  }
}
