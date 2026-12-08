#include "/home/clayton/Analysis/code/bJetRaaAnalysis/headers/functions/clipResponseOutliers.h"
void low(){
  TString base = "/home/clayton/Analysis/code/bJetRaaAnalysis/";
  TString d = base + "rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins", t = "_nIterOpt_noRecoFloor_normSep_noStitch.root";
  TFile *a = TFile::Open(d+t), *b = TFile::Open(d+"RespCombNomN"+t), *c = TFile::Open(d+"RespComb"+t);
  const char *s[2] = {"C2","C1"};
  for(int k = 0; k < 2; k++){ TH1D *h = (TH1D*) a->Get(Form("h_nom_bOverIncl_PbPbOverPP_%s", s[k]));
    printf("double ratio %s: combined/nominal at nominal N | at its optimum N=3\n", s[k]);
    for(int i = h->FindBin(80.1); i <= h->FindBin(299.9); i++) printf("  %3.0f  %.3f | %.3f\n", h->GetBinLowEdge(i), ((TH1D*) b->Get(h->GetName()))->GetBinContent(i)/h->GetBinContent(i), ((TH1D*) c->Get(h->GetName()))->GetBinContent(i)/h->GetBinContent(i)); }
  TString sc = base + "rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_%s_manualJEC_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12_ultraFineCentBins.root";
  const char *n[3] = {"DiJet","MuJet","BJet"}; TH2D *R[3];
  for(int i = 0; i < 3; i++){ TFile *f = TFile::Open(Form(sc.Data(), n[i])); R[i] = nullptr;
    for(int sl = 1; sl <= 2; sl++){ TH2D *h = (TH2D*) f->Get(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", sl)); if(!R[i]){ R[i] = (TH2D*) h->Clone(Form("r%d", i)); R[i]->SetDirectory(nullptr);} else R[i]->Add(h); }
    clipResponseOutliers(R[i], 100., false); }
  printf("0-10%%: fraction of each gen column reconstructed >= 60 GeV, and >= 80 GeV (DiJet, MuJet, BJet), with eff. entries\n");
  const double e[8] = {20,30,40,50,60,80,100,120};
  for(int w = 0; w < 7; w++){ printf("  gen %3.0f-%3.0f", e[w], e[w+1]);
    for(double thr : {60., 80.}){ printf("  |");
      for(int i = 0; i < 3; i++){ double all = 0, v = 0, up = 0, vu = 0;
        for(int iy = 1; iy <= R[i]->GetNbinsY(); iy++){ double g = R[i]->GetYaxis()->GetBinCenter(iy); if(g < e[w] || g > e[w+1]) continue;
          for(int ix = 0; ix <= R[i]->GetNbinsX()+1; ix++){ double c = R[i]->GetBinContent(ix,iy), er = R[i]->GetBinError(ix,iy); all += c; v += er*er; if(R[i]->GetXaxis()->GetBinLowEdge(ix) >= thr - 1e-6) { up += c; vu += er*er; } } }
        double ne = v > 0 ? all*all/v : 0, p = all > 0 ? up/all : 0; printf(" %.4f+-%.4f", p, ne > 0 ? sqrt(p*(1-p)/ne) : 0); } }
    printf("\n"); }
}
