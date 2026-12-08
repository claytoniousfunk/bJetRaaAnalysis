// rows of tab:bPurity_PbPb
void purRows(){
  TFile *f = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2_2D7bins.root");
  const double e[9] = {80,90,100,110,120,135,150,200,300};
  for(int i = 0; i < 8; i++){ printf("    %.0f--%.0f", e[i], e[i+1]);
    for(int c = 4; c > 0; c--){ TH1 *h = (TH1*) f->Get(Form("h_bPurity_nominal_C%d", c)), *s = (TH1*) f->Get(Form("h_sysRel_total_C%d", c)); int b = h->FindBin(e[i] + 1.);
      printf(" & $%.3f \\pm %.3f$ (%.1f\\%%)", h->GetBinContent(b), h->GetBinError(b), 100.*s->GetBinContent(b)); }
    printf(" \\\\\n"); }
}
