// One drawing routine for the ptRel template-fit figures, so the pp and PbPb
// fits look the same: data over the fit total and its components on top,
// data / fit below.
//
// Every histogram is a DENSITY (dN/dptRel, already divided by bin width) on
// whatever ptRel binning the fit used. The components are drawn in the order
// given, under the total.
//
// Used by src/plots/bPurity/plotBPurity_caloJets_pp.C and
// src/calculateBJetsPerZ/bJetChain_caloJets_PbPb.C.
#ifndef PTREL_FIT_PANEL_H
#define PTREL_FIT_PANEL_H

#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMath.h"
#include <vector>
#include "plotStyle.h"
#include "ratioPanel.h"

// fixed colors per component, so every fit figure reads the same way
const char *hexPtRelB    = "#D55E00";   // b (total, or flavor creation in 3tpl)
const char *hexPtRelBGS  = "#E69F00";   // gluon-splitting b (3tpl only)
const char *hexPtRelL    = "#0072B2";   // light + c
const char *hexPtRelFit  = "#009E73";   // total fit

// TString labels: Form() buffers are reused, so const char* would be garbled
// when several labels are built in one expression
struct PtRelComponent { TH1D *h; TString label; const char *hex; int lineStyle; };

// system: "pp 5.02 TeV, calo jets" or "PbPb 0-10%, calo jets"
// lo, hi: jet-pT window; hiFit: upper edge of the fit range (dashed line)
inline void drawPtRelFitPanel(TH1D *data, TH1D *total,
                              const std::vector<PtRelComponent> &comps,
                              const TString &system, double lo, double hi,
                              double chi2, int ndf, double hiFit,
                              const TString &pdf)
{
  static int uid = 0;
  TH1D *hD = (TH1D*) data->Clone(Form("pfD%d", uid)); hD->SetDirectory(nullptr);
  TH1D *hT = (TH1D*) total->Clone(Form("pfT%d", uid)); hT->SetDirectory(nullptr);
  // the fit total is a fixed reference here: only the data error goes on the ratio
  TH1D *hR = makeRatio(hD, hT, Form("pfR%d", uid), RatioErr::kNumerator);
  uid++;

  styleH(hD, hexData, markFilledCircle, 1.0);
  styleLine(hT, hexPtRelFit, 3); hT->SetLineStyle(1);
  styleH(hR, hexData, markFilledCircle, 1.0);

  TCanvas *c = new TCanvas(Form("cPtRelFit%d", uid), "", 700, 800);
  TPad *pTop, *pBot; splitPads(pTop, pBot);
  pTop->cd();
  double ymax = TMath::Max(hD->GetMaximum(), hT->GetMaximum());
  hD->SetMinimum(0.); hD->SetMaximum(1.45*ymax);
  hD->SetTitle("");
  hD->GetXaxis()->SetLabelSize(0);
  hD->GetYaxis()->SetTitle("d#it{N}/d#it{p}_{T}^{rel} [GeV^{-1}]");
  hD->GetYaxis()->SetTitleSize(0.055); hD->GetYaxis()->SetTitleOffset(1.45);
  hD->GetYaxis()->SetLabelSize(0.045);
  hD->Draw("E");
  std::vector<TH1D*> drawn;
  for(auto &cp : comps){
    TH1D *h = (TH1D*) cp.h->Clone(Form("pfC%d_%zu", uid, drawn.size())); h->SetDirectory(nullptr);
    styleLine(h, cp.hex, 3); h->SetLineStyle(cp.lineStyle);
    h->Draw("HIST same"); drawn.push_back(h);
  }
  hT->Draw("HIST same"); hD->Draw("E same");

  TLegend *leg = makeLegend(0.55, 0.89 - 0.062*(2 + comps.size()), 0.93, 0.89, 0.042);
  leg->AddEntry(hD, "data", "lp");
  leg->AddEntry(hT, "fit", "l");
  for(size_t i = 0; i < comps.size(); i++) leg->AddEntry(drawn[i], comps[i].label.Data(), "l");
  leg->Draw();

  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.044);
  la.DrawLatex(0.21, 0.85, system.Data());
  la.DrawLatex(0.21, 0.79, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", lo, hi));
  la.SetTextSize(0.038);
  la.DrawLatex(0.21, 0.73, Form("#chi^{2}/ndf = %.1f/%d", chi2, ndf));
  { TLine *lf = new TLine(hiFit, 0., hiFit, 1.45*ymax); lf->SetLineStyle(2); lf->SetLineColor(kGray+2); lf->Draw(); }

  pBot->cd();
  styleRatioAxes(hR, "#it{p}_{T}^{rel} [GeV]", "data / fit");
  hR->SetMinimum(0.5); hR->SetMaximum(1.5);
  hR->Draw("E");
  unityLine(hR->GetXaxis()->GetXmin(), hR->GetXaxis()->GetXmax())->Draw();
  hR->Draw("E same");

  savePdfTight(c, pdf);
  delete c;
}

#endif
