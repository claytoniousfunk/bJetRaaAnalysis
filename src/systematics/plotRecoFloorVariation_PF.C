// The reco-floor systematics drawn from their variations (2026-10-20, user):
//   top     inclusive jets per Z, reco floor 80 / nominal 70 GeV (the whole chain
//           rerun; inclusiveJetsPerZSys_PF.C source "recoFloor")
//   bottom  muon-tagged b jets, reverse unfolding with the reco weight frozen at
//           its 70 GeV value / extrapolated below the floor (nominal)
//           (reverseUnfoldSys_PF.C source "belowFloorWeight")
// Columns pp, 0-10, 10-30, 30-50, 50-80%. Points at the bin centre, 80-200 GeV;
// band at unity = the systematic assigned in the systematics file. Nothing recomputed.
//
// inputs  rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr<inclTag>.root
//           (inclusiveJetsPerZSys_PF.C(..., saveVariations = true): h_nominal_<sys>, h_var_recoFloor_0_<sys>)
//         rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr<inclTag>.root (h_sysRel_recoFloor_<sys>_incl)
//         rootFiles/BJetPerZ_PFJets/reverseUnfold_PFJets_PbPb.root, rootFiles/CorrectedBJetSpectra/Data/reverseUnfold_PFJets_pp.root
//           (bJetPt_reverse_<sys>, bJetPt_reverseFreeze_<sys>)
//         rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold<bTag>.root (h_sysRel_belowFloorWeight_b_<sys>)
// Usage: root -l -b -q 'plotRecoFloorVariation_PF.C("_noFlatJEU","_noFlatJEU_noUnfBias")'   (from src/systematics/)
// Output: figures/systematics/recoFloorVariation_PF.pdf
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TBox.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TGraph.h"
#include "TColor.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotRecoFloorVariation_PF(TString inclTag = "_noFlatJEU", TString bTag = "_noFlatJEU_noUnfBias"){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const double ptMin = 80., ptMax = 200., rLo = 0.9, rHi = 1.1;
  TFile *fV  = TFile::Open(Form("%s/rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr%s.root", repo, inclTag.Data()));
  TFile *fI  = TFile::Open(Form("%s/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr%s.root", repo, inclTag.Data()));
  TFile *fRA = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/reverseUnfold_PFJets_PbPb.root", repo));
  TFile *fRP = TFile::Open(Form("%s/rootFiles/CorrectedBJetSpectra/Data/reverseUnfold_PFJets_pp.root", repo));
  TFile *fB  = TFile::Open(Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold%s.root", repo, bTag.Data()));
  if(!fV || !fI || !fRA || !fRP || !fB){ printf("ERROR: an input did not open (the variations file needs inclusiveJetsPerZSys_PF.C with saveVariations)\n"); return; }
  initPlotStyle();
  const int colI = TColor::GetColor(okabeHex[5]), colB = TColor::GetColor(okabeHex[6]), colS = TColor::GetColor(okabeHex[7]);
  const char *tag[5] = {"pp", "C1", "C2", "C3", "C4"};
  const char *lab[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  auto inWin = [&](TH1 *h, int i){ return h->GetBinLowEdge(i) >= ptMin - 1e-6 && h->GetBinLowEdge(i+1) <= ptMax + 1e-6; };
  auto ratio = [&](TH1 *v, TH1 *n){
    TGraph *g = new TGraph();
    for(int i = 1; i <= n->GetNbinsX(); i++){
      if(!inWin(n, i) || n->GetBinContent(i) <= 0. || v->GetBinContent(i) <= 0.) continue;
      g->SetPoint(g->GetN(), n->GetBinCenter(i), v->GetBinContent(i)/n->GetBinContent(i));
    }
    return g;
  };
  auto band = [&](TH1 *s){
    for(int i = 1; i <= s->GetNbinsX(); i++){
      if(!inWin(s, i) || s->GetBinContent(i) <= 0.) continue;
      TBox *b = new TBox(s->GetBinLowEdge(i), 1. - s->GetBinContent(i), s->GetBinLowEdge(i+1), 1. + s->GetBinContent(i));
      b->SetFillColorAlpha(colS, 0.30); b->SetLineWidth(0); b->Draw();
    }
  };

  TCanvas *cv = new TCanvas("cvFloor", "", 1700, 850);
  GridPads g = makeGridPads(cv, 5, 2, 0.075, 0.015, 0.11, 0.08);
  TGraph *legI = nullptr, *legB = nullptr; TH1D *legS = new TH1D("legS", "", 1, 0, 1); legS->SetFillColorAlpha(colS, 0.30); legS->SetLineWidth(0);
  for(int c = 0; c < 5; c++){
    for(int row = 0; row < 2; row++){
      TH1D *n = nullptr, *v = nullptr, *s = nullptr;
      if(row == 0){
        fV->GetObject(Form("h_nominal_%s", tag[c]), n); fV->GetObject(Form("h_var_recoFloor_0_%s", tag[c]), v);
        fI->GetObject(Form("h_sysRel_recoFloor_%s_incl", tag[c]), s);
      } else {
        TFile *f = c == 0 ? fRP : fRA;
        f->GetObject(Form("bJetPt_reverse_%s", tag[c]), n); f->GetObject(Form("bJetPt_reverseFreeze_%s", tag[c]), v);
        fB->GetObject(Form("h_sysRel_belowFloorWeight_b_%s", tag[c]), s);
      }
      if(!n || !v || !s){ printf("ERROR: inputs missing for %s, row %d\n", tag[c], row); return; }
      g.at(c, row)->cd();
      TH1F *fr = gPad->DrawFrame(ptMin, rLo, ptMax, rHi); g.styleFrame(fr, c, row, 0.060);
      band(s);
      TLine *one = new TLine(ptMin, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
      TGraph *gr = ratio(v, n);
      gr->SetMarkerStyle(row == 0 ? markFilledCircle : markFilledSquare); gr->SetMarkerSize(1.5);
      gr->SetMarkerColor(row == 0 ? colI : colB); gr->Draw("P same");
      (row == 0 ? legI : legB) = gr;
      gPad->RedrawAxis();
      if(row == 0) g.text(c, row, 0.12, lab[c], 0.065);
    }
  }
  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.030); t.SetTextAngle(90); t.SetTextAlign(21);
  const double ih = (1. - g.bm - g.tm)/2.;
  t.DrawLatex(0.022, g.bm + 1.5*ih, "inclusive: floor 80 / 70 GeV");
  t.DrawLatex(0.022, g.bm + 0.5*ih, "#it{b}: weight frozen / extrapolated");
  t.SetTextAngle(0); t.SetTextSize(0.034); t.DrawLatex(g.lm + 0.5*(1. - g.lm - g.rm), 0.02, "#it{p}_{T}^{jet} (GeV)");
  TLegend *lg = new TLegend(g.lm + 0.40*(1. - g.lm - g.rm), 1. - g.tm + 0.005, 1. - g.rm, 1. - 0.005);
  lg->SetNColumns(3); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.028);
  lg->AddEntry(legI, "inclusive jets per #it{Z}", "p"); lg->AddEntry(legB, "#mu-tagged #it{b} jets", "p"); lg->AddEntry(legS, "assigned systematic", "f");
  lg->Draw();
  TLatex cl; cl.SetNDC(); cl.SetTextFont(62); cl.SetTextSize(0.040); cl.DrawLatex(g.lm, 1. - g.tm + 0.015, "CMS Internal");
  savePdfTight(cv, Form("%s/figures/systematics/recoFloorVariation_PF.pdf", repo));
}
