// Simulated CSVv2 b-tag efficiency of muon-tagged b jets at one working point, pp and the four PbPb classes
// overlaid, 60-300 GeV (2026-11-02, user: the eps_b^MC of the purity, beside the example fit on the method slide).
// Reads h_effB_MC_<sys> of plotCSVv2TagUntag_oneWP_PF.C(<wp>, <fitMax>), the eps_b of the fits' own templates
// (PYTHIA in pp, PYTHIA+HYDJET in PbPb); recomputes nothing.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/effBMC_wp<cut>_fit<max>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotCSVv2EffMC_oneWP_PF.C(0.54, 5.0)'
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "../../../headers/plotting/plotStyle.h"

void plotCSVv2EffMC_oneWP_PF(double wp = 0.54, double fitMax = 5.0){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString wpTag = TString::Format("%.2f", wp).ReplaceAll(".", "p");
  TFile *f = TFile::Open(repo + Form("/rootFiles/bPurityResults/csvV2TagUntag_PF_wp%s_fit%g.root", wpTag.Data(), fitMax));
  if(!f || f->IsZombie()){ printf("ERROR: run plotCSVv2TagUntag_oneWP_PF.C(%.2f, %g)\n", wp, fitMax); return; }
  const int NS = 5;
  const char *sys[NS] = {"pp", "C4", "C3", "C2", "C1"}, *lab[NS] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const char *hx[NS] = {hexData, okabeHex[2], okabeHex[3], okabeHex[5], okabeHex[6]};
  const int mk[NS] = {markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle, markOpenSquare};
  const double ms[NS] = {1.9, 1.7, 2.6, 1.9, 1.8};
  TCanvas *cv = new TCanvas("cvEff", "", 1100, 800);
  gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.15); gPad->SetTicks(1, 1);
  TH1F *fr = gPad->DrawFrame(60., 0.6, 300., 1.05);
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(34); ax->SetTitleFont(43); ax->SetTitleSize(38); }
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); fr->GetXaxis()->SetTitleOffset(1.2); fr->GetXaxis()->SetNdivisions(505);
  fr->GetYaxis()->SetTitle("#varepsilon_{b}^{MC}"); fr->GetYaxis()->SetTitleOffset(1.2); fr->GetYaxis()->CenterTitle(); fr->GetYaxis()->SetNdivisions(505);
  TLegend *lg = new TLegend(0.40, 0.17, 0.95, 0.47); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(30); lg->SetNColumns(2);
  for(int s = 0; s < NS; s++){
    TH1D *h = (TH1D*) f->Get(Form("h_effB_MC_%s", sys[s]));
    if(!h){ printf("ERROR: h_effB_MC_%s missing\n", sys[s]); return; }
    // the stored errors are only sqrt(content): no statistical error is kept, none is drawn
    printf("%-12s", lab[s]); for(int b = 1; b <= h->GetNbinsX(); b++){ printf(" %g:%.3f", h->GetXaxis()->GetBinLowEdge(b), h->GetBinContent(b)); h->SetBinError(b, 0.); } printf("\n");
    styleH(h, hx[s], mk[s], ms[s]); h->Draw("P X0 SAME");
    lg->AddEntry(h, lab[s], "p");
  }
  lg->Draw();
  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextAlign(13); t.SetTextSize(32);
  t.DrawLatex(0.18, 0.89, "Muon-tagged b jets");
  t.DrawLatex(0.18, 0.82, Form("CSVv2 > %.2f", wp));
  t.SetTextAlign(11); t.SetTextFont(63); t.SetTextSize(36); t.DrawLatex(0.14, 0.94, "CMS Internal");
  t.SetTextFont(43); t.SetTextAlign(31); t.SetTextSize(30); t.DrawLatex(0.96, 0.94, "PYTHIA, PYTHIA+HYDJET");
  savePdfTight(cv, repo + Form("/figures/bPurity/PFJets_PbPb/csvV2/effBMC_wp%s_fit%g.pdf", wpTag.Data(), fitMax));
}
