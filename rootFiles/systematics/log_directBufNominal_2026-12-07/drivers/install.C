void install(){
  const TString sd = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/";
  for(const char *b : {"bPuritySys_total_PFJets_pp", "bPuritySys_PFJets_PbPb"}){
    gSystem->CopyFile(sd + b + "_csvV2_2D7binsDirectBuf.root", sd + b + "_csvV2_2D7bins.root", kTRUE);
    TFile f(sd + b + "_csvV2_2D7bins.root", "UPDATE");
    TNamed info("info", "PF b purity, 7 bins, NOMINAL: simple surface fit (Poisson + Barlow-Beeston lite) 80-300 GeV and, since 2026-12-07, also in the buffer bins 60-70 and 70-80 GeV (studySurfaceFitLowPt_PF.C); 50-60 GeV (below the reco floor) and 300-500 GeV as before.");
    info.Write("info", TObject::kOverwrite); f.Close();
    printf("installed %s\n", b);
  }
}
