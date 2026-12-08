// Calo-jet response matrices used by calculateJetsPerZ.cc: reco vs gen jet pT
// for matched inclusive jets, pp (PYTHIA) and PbPb 0-10% and 50-80%
// (PYTHIA+HYDJET), each column normalized to unit gen-pT slice so the color
// reads as the migration probability. Same files as fetchHistogramsMC() there.
// Output: figures/unfolding/responseMatrix_caloJets.pdf
// Usage: root -l -b -q plotResponseMatrix_caloJets.C   (from src/plots/unfolding/)
#include "../../../headers/plotting/plotStyle.h"

void plotResponseMatrix_caloJets(){
  const char *fPP = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_response_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_2026-9-22.root";
  const char *fPH = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-25.root";
  TFile *a = TFile::Open(fPP), *b = TFile::Open(fPH);
  if(!a || !b){ printf("ERROR: response file missing\n"); return; }
  TH2D *h[3]; const char *lab[3] = {"pp, PYTHIA", "PbPb 0-10%, PYTHIA+HYDJET", "PbPb 50-80%, PYTHIA+HYDJET"};
  a->GetObject("h_matchedRecoJetPt_genJetPt_allJets", h[0]);
  b->GetObject("h_matchedRecoJetPt_genJetPt_allJets_C1", h[1]);
  b->GetObject("h_matchedRecoJetPt_genJetPt_allJets_C4", h[2]);
  for(int i = 0; i < 3; i++) if(!h[i]){ printf("ERROR: matrix %d missing\n", i); return; }

  gStyle->SetOptStat(0); gStyle->SetPalette(kViridis); gStyle->SetNumberContours(60);
  TCanvas *c = new TCanvas("cResp", "", 1800, 600);
  c->Divide(3, 1, 0.002, 0.002);
  for(int i = 0; i < 3; i++){
    c->cd(i+1);
    gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.16); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.07);
    TH2D *m = (TH2D*) h[i]->Clone(Form("resp_%d", i)); m->SetDirectory(nullptr);
    // normalize each gen (Y) slice to unity: P(reco | gen)
    for(int iy = 1; iy <= m->GetNbinsY(); iy++){
      double s = 0.; for(int ix = 1; ix <= m->GetNbinsX(); ix++) s += m->GetBinContent(ix, iy);
      if(s <= 0.) continue;
      for(int ix = 1; ix <= m->GetNbinsX(); ix++){ m->SetBinContent(ix, iy, m->GetBinContent(ix, iy)/s); m->SetBinError(ix, iy, 0.); }
    }
    m->SetTitle("");
    m->GetXaxis()->SetTitle("reco jet #it{p}_{T} [GeV]"); m->GetYaxis()->SetTitle("gen jet #it{p}_{T} [GeV]");
    m->GetZaxis()->SetTitle("P(reco | gen)");
    m->GetXaxis()->SetRangeUser(0., 400.); m->GetYaxis()->SetRangeUser(0., 400.);
    m->GetXaxis()->SetTitleSize(0.05); m->GetYaxis()->SetTitleSize(0.05); m->GetZaxis()->SetTitleSize(0.045);
    m->GetXaxis()->SetLabelSize(0.042); m->GetYaxis()->SetLabelSize(0.042); m->GetZaxis()->SetLabelSize(0.038);
    m->GetYaxis()->SetTitleOffset(1.25); m->GetZaxis()->SetTitleOffset(1.1);
    m->SetMinimum(1e-4); gPad->SetLogz();
    m->Draw("colz");
    TLine *l = new TLine(60., 0., 60., 400.); l->SetLineStyle(7); l->SetLineColor(kGray+3); l->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.05);
    t.DrawLatex(0.15, 0.95, lab[i]);
    t.SetTextSize(0.036); t.DrawLatex(0.40, 0.22, "anti-#it{k}_{T} #it{R} = 0.4 calo jets, |#eta| < 1.6, matched");
    t.DrawLatex(0.40, 0.17, "dashed: reco floor, 60 GeV");
  }
  savePdfTight(c, "../../../figures/unfolding/responseMatrix_caloJets.pdf");

  // the 0-10% matrix alone, same normalization and labels
  TCanvas *c1 = new TCanvas("cResp1", "", 700, 650);
  c1->SetLeftMargin(0.13); c1->SetRightMargin(0.16); c1->SetBottomMargin(0.13); c1->SetTopMargin(0.07);
  TH2D *m = (TH2D*) h[1]->Clone("resp_C1_single"); m->SetDirectory(nullptr);
  for(int iy = 1; iy <= m->GetNbinsY(); iy++){
    double sum = 0.; for(int ix = 1; ix <= m->GetNbinsX(); ix++) sum += m->GetBinContent(ix, iy);
    if(sum <= 0.) continue;
    for(int ix = 1; ix <= m->GetNbinsX(); ix++){ m->SetBinContent(ix, iy, m->GetBinContent(ix, iy)/sum); m->SetBinError(ix, iy, 0.); }
  }
  m->SetTitle(""); m->GetXaxis()->SetTitle("reco jet #it{p}_{T} [GeV]"); m->GetYaxis()->SetTitle("gen jet #it{p}_{T} [GeV]"); m->GetZaxis()->SetTitle("P(reco | gen)");
  m->GetXaxis()->SetRangeUser(0., 400.); m->GetYaxis()->SetRangeUser(0., 400.);
  m->GetXaxis()->SetTitleSize(0.05); m->GetYaxis()->SetTitleSize(0.05); m->GetZaxis()->SetTitleSize(0.045);
  m->GetXaxis()->SetLabelSize(0.042); m->GetYaxis()->SetLabelSize(0.042); m->GetZaxis()->SetLabelSize(0.038);
  m->GetYaxis()->SetTitleOffset(1.25); m->GetZaxis()->SetTitleOffset(1.1);
  m->SetMinimum(1e-4); c1->SetLogz(); m->Draw("colz");
  TLine *l1 = new TLine(60., 0., 60., 400.); l1->SetLineStyle(7); l1->SetLineColor(kGray+3); l1->Draw();
  TLatex t1; t1.SetNDC(); t1.SetTextFont(42); t1.SetTextSize(0.05); t1.DrawLatex(0.15, 0.95, lab[1]);
  t1.SetTextSize(0.036); t1.DrawLatex(0.40, 0.22, "anti-#it{k}_{T} #it{R} = 0.4 calo jets, |#eta| < 1.6, matched"); t1.DrawLatex(0.40, 0.17, "dashed: reco floor, 60 GeV");
  savePdfTight(c1, "../../../figures/unfolding/responseMatrix_caloJets_0to10pct.pdf");
  return;
}
