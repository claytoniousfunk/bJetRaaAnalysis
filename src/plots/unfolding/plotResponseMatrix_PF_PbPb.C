// Inclusive-jet response matrix of a PbPb coarse class (default 0-10%), CMS
// style, for talks (2026-10-12; copy of plotResponseMatrix_PF_pp.C). The
// PYTHIA+HYDJET calo-matched response the inclusive chain unfolds with in
// MBcaloMatched mode (fRespAA of inclusiveJetsPerZSys_PF.C), ultraFine slices
// summed over the class (coarseCent.h), native 5 GeV bins, each gen slice
// normalized to unity so the color is P(reco | gen); kViridis, log z; the
// no reco-floor line (user, 2026-10-12).
// Output: figures/unfolding/responseMatrix_PFJets_{incl,bMuTag}_PbPb_C<n>.pdf
// Usage: root -l -b -q 'plotResponseMatrix_PF_PbPb.C(1)'            (from src/plots/unfolding/)
//        root -l -b -q 'plotResponseMatrix_PF_PbPb.C(1,"bMuTag")'   muon-tagged b jets, the b chain's response
#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TPaveText.h"
#include "TLine.h"
#include "TColor.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/coarseCent.h"

void plotResponseMatrix_PF_PbPb(int cls = 1, const char *sample = "incl", double ptMax = 300., double recoFloor = 70.){
  // sample "incl": the inclusive calo-matched response (MBcaloMatched chain); "bMuTag" (2026-10-12):
  // the muon-tagged b-jet response the plain-PF b chain unfolds with (bJetsPerZSys_PF_PbPb.C mode
  // PFJets, sibling-repo 2026-02-18 muTaggedJetsNoTrigger scan, nominal classes C1..C4)
  const bool bTag = TString(sample) == "bMuTag";
  const char *path = bTag
    ? "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/latest/response/"
      "PYTHIAHYDJET_response_DiJet_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_leadingXjetDumpFilter_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_weightCut_2026-2-18_muTaggedJetsNoTrigger.root"
    : "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/"
      "PYTHIAHYDJET_response_DiJet_manualJEC_caloJetMatched_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6_ultraFineCentBins.root";
  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }
  if(cls < 1 || cls > NCoarse){ printf("ERROR: class 1-4\n"); return; }
  TH2D *h = nullptr;
  if(bTag){ f->GetObject(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d", cls), h); if(h){ h = (TH2D*) h->Clone("respTalkB"); h->SetDirectory(nullptr); } }
  else h = coarseSum2(f, "h_matchedRecoJetPt_genJetPt_allJets", cls - 1, "respTalk");
  if(!h){ printf("ERROR: response histogram missing\n"); return; }

  initPlotStyle();
  gStyle->SetPalette(kViridis); gStyle->SetNumberContours(80);
  TH2D *m = (TH2D*) h->Clone("respPFaa"); m->SetDirectory(nullptr);
  for(int iy = 1; iy <= m->GetNbinsY(); iy++){   // P(reco | gen): each gen (Y) slice to unity
    double s = 0.; for(int ix = 1; ix <= m->GetNbinsX(); ix++) s += m->GetBinContent(ix, iy);
    if(s <= 0.) continue;
    for(int ix = 1; ix <= m->GetNbinsX(); ix++){ m->SetBinContent(ix, iy, m->GetBinContent(ix, iy)/s); m->SetBinError(ix, iy, 0.); }
  }

  TCanvas *cv = new TCanvas("cvRespPFaa", "", 760, 700);
  cv->SetLeftMargin(0.14); cv->SetRightMargin(0.17); cv->SetBottomMargin(0.13); cv->SetTopMargin(0.20);   // tall top margin: the details sit above the frame (user, 2026-10-12)
  cv->SetTicks(1, 1); cv->SetLogz();
  m->SetTitle("");
  m->GetXaxis()->SetTitle("reco #it{p}_{T}^{jet} (GeV)"); m->GetYaxis()->SetTitle("gen #it{p}_{T}^{jet} (GeV)");
  m->GetZaxis()->SetTitle("P(reco | gen)");
  for(TAxis *ax : {m->GetXaxis(), m->GetYaxis(), m->GetZaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); ax->SetNdivisions(505); }
  m->GetXaxis()->SetRangeUser(20., ptMax - 1e-6); m->GetYaxis()->SetRangeUser(20., ptMax - 1e-6);
  m->GetXaxis()->SetTitleSize(0.050); m->GetYaxis()->SetTitleSize(0.050); m->GetZaxis()->SetTitleSize(0.046);
  m->GetXaxis()->SetLabelSize(0.042); m->GetYaxis()->SetLabelSize(0.042); m->GetZaxis()->SetLabelSize(0.038);
  m->GetXaxis()->SetTitleOffset(1.15); m->GetYaxis()->SetTitleOffset(1.35); m->GetZaxis()->SetTitleOffset(1.4);
  m->SetMinimum(1e-3); m->SetMaximum(1.);
  m->Draw("colz");

  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.044); la.DrawLatex(0.14, 0.945, "CMS Internal");
  // the diagonal, thick dashed red (user, 2026-10-12)
  { TLine *dg = new TLine(20., 20., ptMax, ptMax); dg->SetLineColor(kRed); dg->SetLineStyle(9); dg->SetLineWidth(5); dg->Draw(); }
  // details in the top margin, below the label, left-aligned with it
  la.SetTextFont(42); la.SetTextAlign(11); la.SetTextSize(0.034);
  la.DrawLatex(0.14, 0.895, Form("PYTHIA+HYDJET, PbPb %s", coarseLabel[cls - 1]));
  la.DrawLatex(0.14, 0.85,  bTag ? "muon-tagged #it{b} jets, anti-#it{k}_{T} #it{R} = 0.4 PF, |#it{#eta}^{jet}| < 1.6" : "inclusive anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
  savePdfTight(cv, Form("../../../figures/unfolding/responseMatrix_PFJets_%s_PbPb_C%d.pdf", bTag ? "bMuTag" : "incl", cls));
}
