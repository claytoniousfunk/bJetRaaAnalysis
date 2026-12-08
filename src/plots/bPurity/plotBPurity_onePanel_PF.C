// b purity of the muon-tagged jets vs jet pT for ONE centrality class, with the
// total systematic as a band, CMS publication style, for talks (2026-10-09).
// Reads the PbPb purity systematics output of systematics_caloJets_PbPb.C
// (bPuritySys_<coll>_PbPb.root: h_bPurity_nominal_C<n> with stat errors,
// h_sysRel_total_C<n>) and recomputes nothing; same points and band as the
// 2x2 panel figure sys/bPurity.pdf.
//
// Usage: root -l -b -q 'plotBPurity_onePanel_PF.C("C1")'            // 0-10% (default)
//        root -l -b -q 'plotBPurity_onePanel_PF.C("C3","PFJets")'
// Output: figures/bPurity/<coll>_PbPb/bPurity_onePanel_<cls>.pdf
// Run from: src/plots/bPurity/
#include "../../../headers/plotting/plotStyle.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TBox.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TColor.h"
#include "TSystem.h"

void plotBPurity_onePanel_PF(const char *cls = "C1", const char *coll = "PFJets"){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const double ptMin = 80., ptMax = 200.;
  const char *clsLabel = TString(cls) == "C1" ? "PbPb 0-10%" : TString(cls) == "C2" ? "PbPb 10-30%" :
                         TString(cls) == "C3" ? "PbPb 30-50%" : "PbPb 50-80%";
  TFile *f = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_%s_PbPb.root", repo, coll));
  if(!f){ printf("ERROR: purity systematics file missing\n"); return; }
  TH1D *v = nullptr, *to = nullptr;
  f->GetObject(Form("h_bPurity_nominal_%s", cls), v); f->GetObject(Form("h_sysRel_total_%s", cls), to);
  if(!v || !to){ printf("ERROR: histograms missing for %s\n", cls); return; }
  v = (TH1D*) v->Clone("pur"); v->SetDirectory(nullptr);

  initPlotStyle();
  const int col = TColor::GetColor(hexCorrected);
  TCanvas *cv = new TCanvas("cvPur1", "", 600, 600);
  gPad->SetTicks(1, 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
  TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, 1.);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); fr->GetYaxis()->SetTitle("#it{b} purity of tagged jets");
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); ax->SetTitleSize(0.050); ax->SetLabelSize(0.045); ax->SetNdivisions(505); }
  fr->GetXaxis()->SetTitleOffset(1.1); fr->GetYaxis()->SetTitleOffset(1.4);
  for(int i = 1; i <= v->GetNbinsX(); i++){
    double lo = v->GetBinLowEdge(i), hi = lo + v->GetBinWidth(i), y = v->GetBinContent(i), r = to->GetBinContent(i);
    if(y <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); continue; }
    TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
  }
  styleH(v, hexData, markFilledCircle, 1.3); v->Draw("E1 X0 same");

  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.036); la.DrawLatex(0.15, 0.935, "CMS Internal");
  la.SetTextFont(42); la.SetTextSize(0.040); la.SetTextAlign(31); la.DrawLatex(0.96, 0.935, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  la.SetTextAlign(11); la.SetTextSize(0.046); la.DrawLatex(0.19, 0.86, clsLabel);
  la.SetTextSize(0.040); la.DrawLatex(0.19, 0.80, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
  // no "stat. (+) syst." legend (user, 2026-10-13): bars and band are implied

  gSystem->mkdir(Form("%s/figures/bPurity/%s_PbPb", repo, coll), true);
  savePdfTight(cv, Form("%s/figures/bPurity/%s_PbPb/bPurity_onePanel_%s.pdf", repo, coll, cls));
  delete cv; f->Close();
}
