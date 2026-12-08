// Purity files for the LOW-FLOOR b-jet unfolding (BJET_UNFOLD_LOWFLOOR=1, purityVariant.h; 2026-10-26, user:
// "show the bJet RZ all the way down to this low pt"). With that switch the pp and PbPb chains read their
// purity files with "_lowFloor" appended to the purity suffix, and 50-80 GeV enter the unfolding (60-80 GeV
// reported, 50-60 GeV the buffer next to the 50 GeV reco floor).
//   nominal   bPuritySys_total_PFJets_pp.root, bPuritySys_PFJets_PbPb.root copied unchanged to *_lowFloor.root
//             (their 50-80 GeV bins are fitted already)
//   CSVv2     bPuritySys_*_csvV2<wp>.root (makeCSVv2Purity*File*.C) with 50-60, 60-70, 70-80 GeV replaced by the
//             low-pT CSVv2 fits (fitPtRelCSVv2Cut_lowPt_PF.C, h_purCorr_<sys>) instead of the nominal x the
//             80-100 GeV ratio; written as *_csvV2<wp>_lowFloor.root
// Usage, from src/plots/bPurity/:  root -l -b -q 'makeCSVv2PurityFiles_lowFloor_PF.C(5.0)'
//   (after fitPtRelCSVv2Cut_lowPt_PF.C(<wp>, 5.0) for the four wp and the two makeCSVv2Purity*File*.C)
#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"
#include "TSystem.h"

void makeCSVv2PurityFiles_lowFloor_PF(double fitMax = 5.0){
  const TString sysDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/";
  const TString resDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/";
  gSystem->CopyFile(sysDir + "bPuritySys_total_PFJets_pp.root", sysDir + "bPuritySys_total_PFJets_pp_lowFloor.root", true);
  gSystem->CopyFile(sysDir + "bPuritySys_PFJets_PbPb.root", sysDir + "bPuritySys_PFJets_PbPb_lowFloor.root", true);
  const double wp[4] = {0.54, 0.84, 0.90, 0.96}; const char *wpName[4] = {"loose", "medium", "shapes", "tight"};
  const double lowEdge[4] = {50., 60., 70., 80.};
  for(int p = 0; p < 4; p++){
    TFile *fL = TFile::Open(resDir + Form("ptRelCSVv2Cut_lowPt_PF_wp%s_fit%g.root", TString::Format("%.2f", wp[p]).ReplaceAll(".", "p").Data(), fitMax));
    if(!fL){ printf("ERROR: low-pT fit output for %.2f\n", wp[p]); return; }
    for(int sys = 0; sys < 2; sys++){
      const TString in = sysDir + (sys == 0 ? Form("bPuritySys_total_PFJets_pp_csvV2%s.root", wpName[p]) : Form("bPuritySys_PFJets_PbPb_csvV2%s.root", wpName[p]));
      TString out = in; out.ReplaceAll(".root", "_lowFloor.root");
      TFile *fI = TFile::Open(in); if(!fI){ printf("ERROR: %s\n", in.Data()); return; }
      TFile *fO = TFile::Open(out, "RECREATE");
      TIter it(fI->GetListOfKeys()); TKey *k;
      while((k = (TKey*) it())){
        TObject *o = k->ReadObj(); const TString n = k->GetName();
        const bool isPur = sys == 0 ? n == "h_bPurity_nominal" : n.BeginsWith("h_bPurity_nominal_C");
        if(isPur){
          const TString lowName = sys == 0 ? TString("h_purCorr_pp") : "h_purCorr_" + TString(n(n.Length() - 2, 2));
          TH1D *h = (TH1D*) ((TH1D*) o)->Clone(n); h->SetDirectory(nullptr);
          TH1D *l = (TH1D*) fL->Get(lowName);
          if(!l){ printf("ERROR: %s in the low-pT output\n", lowName.Data()); return; }
          printf("CSVv2 %-6s %-20s 50-80 GeV:", wpName[p], n.Data());
          for(int w = 0; w < 3; w++){
            const double c = 0.5*(lowEdge[w] + lowEdge[w+1]); const int i = h->FindBin(c), j = l->FindBin(c);
            printf("  %.3f -> %.3f", h->GetBinContent(i), l->GetBinContent(j));
            h->SetBinContent(i, l->GetBinContent(j)); h->SetBinError(i, l->GetBinError(j));
          }
          printf("\n");
          fO->cd(); h->Write();
        } else { fO->cd(); o->Write(n); }
      }
      fO->Close(); fI->Close();
    }
  }
}
