// Muon-tagged b-jet response matrix of the plain-PF pp chain, CMS style, for
// talks (2026-10-09; replaces the unfoldBJetSpectrum diagnostic matrix on the
// DNP backup slide). Native 5 GeV bins of ppRespFilesPFJets / ppRespName
// (headers/functions/jetCollectionInputs.h), each gen slice normalized to unity
// so the color is P(reco | gen); kViridis, log z; the chain's reco floor
// (70 GeV, unfoldBJetSpectrum_caloJets_pp.C) as a dashed line.
// Output: figures/unfolding/responseMatrix_PFJets_bMuTag_pp.pdf
// Usage: root -l -b -q plotResponseMatrix_PF_pp.C   (from src/plots/unfolding/)
#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TLine.h"
#include "TColor.h"
#include "../../../headers/plotting/plotStyle.h"

void plotResponseMatrix_PF_pp(double ptMax = 300., double recoFloor = 60.){   // chain floor 60 since 2026-11-05
  const char *path = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIA/latest/response/"
                     "PYTHIA_DiJet_response_pThat-15_mu12_pTmu-15_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_2026-2-18_muTaggedJetsNoTrigger.root";
  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }
  TH2D *h = nullptr; f->GetObject("h_matchedRecoJetPt_genJetPt_bJets", h);
  if(!h){ printf("ERROR: response histogram missing\n"); return; }

  initPlotStyle();
  gStyle->SetPalette(kViridis); gStyle->SetNumberContours(80);
  TH2D *m = (TH2D*) h->Clone("respPFpp"); m->SetDirectory(nullptr);
  for(int iy = 1; iy <= m->GetNbinsY(); iy++){   // P(reco | gen): each gen (Y) slice to unity
    double s = 0.; for(int ix = 1; ix <= m->GetNbinsX(); ix++) s += m->GetBinContent(ix, iy);
    if(s <= 0.) continue;
    for(int ix = 1; ix <= m->GetNbinsX(); ix++){ m->SetBinContent(ix, iy, m->GetBinContent(ix, iy)/s); m->SetBinError(ix, iy, 0.); }
  }

  TCanvas *cv = new TCanvas("cvRespPF", "", 760, 700);
  cv->SetLeftMargin(0.14); cv->SetRightMargin(0.17); cv->SetBottomMargin(0.13); cv->SetTopMargin(0.08);
  cv->SetTicks(1, 1); cv->SetLogz();
  m->SetTitle("");
  m->GetXaxis()->SetTitle("reco #it{p}_{T}^{jet} (GeV)"); m->GetYaxis()->SetTitle("gen #it{p}_{T}^{jet} (GeV)");
  m->GetZaxis()->SetTitle("P(reco | gen)");
  for(TAxis *ax : {m->GetXaxis(), m->GetYaxis(), m->GetZaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); ax->SetNdivisions(505); }
  m->GetXaxis()->SetRangeUser(20., ptMax - 1e-6); m->GetYaxis()->SetRangeUser(20., ptMax - 1e-6);
  m->GetXaxis()->SetTitleSize(0.050); m->GetYaxis()->SetTitleSize(0.050); m->GetZaxis()->SetTitleSize(0.046);
  m->GetXaxis()->SetLabelSize(0.042); m->GetYaxis()->SetLabelSize(0.042); m->GetZaxis()->SetLabelSize(0.038);
  m->GetXaxis()->SetTitleOffset(1.15); m->GetYaxis()->SetTitleOffset(1.35); m->GetZaxis()->SetTitleOffset(1.15);
  m->SetMinimum(1e-3); m->SetMaximum(1.);
  m->Draw("colz");
  TLine *fl = new TLine(recoFloor, 20., recoFloor, ptMax); fl->SetLineStyle(7); fl->SetLineWidth(2); fl->SetLineColor(kGray+3); fl->Draw();
  { TLine *dg = new TLine(20., 20., ptMax, ptMax); dg->SetLineColor(kRed); dg->SetLineStyle(9); dg->SetLineWidth(5); dg->Draw(); }   // the diagonal (2026-10-12)

  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.044); la.DrawLatex(0.14, 0.935, "CMS Internal");
  // details in the empty lower-right triangle (reco above gen), right-aligned
  la.SetTextFont(42); la.SetTextAlign(31); la.SetTextSize(0.035);
  la.DrawLatex(0.80, 0.245, "PYTHIA pp 5.02 TeV, muon-tagged #it{b} jets");
  la.DrawLatex(0.80, 0.20, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
  la.DrawLatex(0.80, 0.155, Form("dashed: reco floor, %.0f GeV", recoFloor));
  savePdfTight(cv, "../../../figures/unfolding/responseMatrix_PFJets_bMuTag_pp.pdf");
}
