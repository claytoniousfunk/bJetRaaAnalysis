// The unfolding non-closure systematic of the nominal b-jet reverse unfolding,
// drawn from its inputs (2026-10-20, user: a cleaner view than
// closureReverseUnfold_evenOdd_PF.C's 5 x 4 overview, reverse method only).
//   top row     PbPb even/odd closure, unfolded / true, per class: truth "none"
//               (the even half as is: the halves' statistical floor) and
//               "dataLike" (truth reweighted to the measured b spectrum); stat. errors
//   bottom row  dataLike / none, and the systematic assigned from it,
//               |dataLike / none - 1| (band at unity, from the results file);
//               pp: same-sample data-like closure, |unfolded / true - 1| only (no
//               halves; the signed value is not stored)
// Reported window 80-200 GeV, points at the bin centre. Nothing recomputed.
//
// inputs  rootFiles/unfoldTest/closureReverseUnfold_evenOdd_PF.root (closure_reverse_{none,dataLike}_C<n>)
//         rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold.root (h_sysRel_unfoldingBias_b_{pp,C<n>})
// Usage: root -l -b -q plotClosureReverseUnfold_evenOdd_PF.C   (from src/unfoldTest/)
// Output: figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/closure_evenOdd_reverse_dataLikeVsNone.pdf
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TBox.h"
#include "TLegend.h"
#include "TGraphErrors.h"
#include "TColor.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotClosureReverseUnfold_evenOdd_PF(){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const double ptMin = 80., ptMax = 200., yLo = 0.7, yHi = 1.3, rLo = 0.8, rHi = 1.2;
  TFile *fCl = TFile::Open(Form("%s/rootFiles/unfoldTest/closureReverseUnfold_evenOdd_PF.root", repo));
  TFile *fS  = TFile::Open(Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold.root", repo));
  if(!fCl || !fS){ printf("ERROR: an input did not open\n"); return; }
  initPlotStyle();
  const int colN = TColor::GetColor(okabeHex[5]), colD = TColor::GetColor(okabeHex[6]), colS = TColor::GetColor(okabeHex[7]);
  const char *tag[5] = {"pp", "C1", "C2", "C3", "C4"};
  const char *lab[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  auto inWin = [&](TH1 *h, int i){ return h->GetBinLowEdge(i) >= ptMin - 1e-6 && h->GetBinLowEdge(i+1) <= ptMax + 1e-6; };
  // points at the bin centre, stat. error as given; empty bins skipped
  auto graph = [&](TH1 *h, bool err){
    TGraphErrors *g = new TGraphErrors();
    for(int i = 1; i <= h->GetNbinsX(); i++){
      if(!inWin(h, i) || h->GetBinContent(i) <= 0.) continue;
      const int n = g->GetN(); g->SetPoint(n, h->GetBinCenter(i), h->GetBinContent(i)); g->SetPointError(n, 0., err ? h->GetBinError(i) : 0.);
    }
    return g;
  };
  // systematic as a band at unity, one box per bin
  auto band = [&](TH1 *s){
    for(int i = 1; i <= s->GetNbinsX(); i++){
      if(!inWin(s, i) || s->GetBinContent(i) <= 0.) continue;
      TBox *b = new TBox(s->GetBinLowEdge(i), 1. - s->GetBinContent(i), s->GetBinLowEdge(i+1), 1. + s->GetBinContent(i));
      b->SetFillColorAlpha(colS, 0.30); b->SetLineWidth(0); b->Draw();
    }
  };

  TCanvas *cv = new TCanvas("cvClo", "", 1700, 850);
  GridPads g = makeGridPads(cv, 5, 2, 0.065, 0.015, 0.11, 0.08);
  TGraphErrors *legN = nullptr, *legD = nullptr, *legR = nullptr; TH1D *legS = nullptr;
  for(int c = 0; c < 5; c++){
    const int ix = c == 0 ? 4 : c - 1;   // columns 0-10% ... 50-80%, pp last
    TH1D *sy = nullptr; fS->GetObject(Form("h_sysRel_unfoldingBias_b_%s", tag[c]), sy);
    if(!sy){ printf("ERROR: unfoldingBias %s missing\n", tag[c]); return; }
    // ---- top: closure
    if(c > 0){
      TH1D *no = nullptr, *dl = nullptr;
      fCl->GetObject(Form("closure_reverse_none_%s", tag[c]), no); fCl->GetObject(Form("closure_reverse_dataLike_%s", tag[c]), dl);
      if(!no || !dl){ printf("ERROR: closure %s missing\n", tag[c]); return; }
      g.at(ix, 0)->cd();
      TH1F *fr = gPad->DrawFrame(ptMin, yLo, ptMax, yHi); g.styleFrame(fr, ix, 0, 0.060);
      TLine *one = new TLine(ptMin, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
      TGraphErrors *gn = graph(no, true), *gd = graph(dl, true);
      gn->SetMarkerStyle(markOpenSquare); gn->SetMarkerColor(colN); gn->SetLineColor(colN); gn->SetMarkerSize(1.6); gn->SetLineWidth(2);
      gd->SetMarkerStyle(markFilledCircle); gd->SetMarkerColor(colD); gd->SetLineColor(colD); gd->SetMarkerSize(1.4); gd->SetLineWidth(2);
      gn->Draw("P same"); gd->Draw("P same");
      g.text(ix, 0, 0.12, lab[c], 0.065);
      legN = gn; legD = gd;
      // ---- bottom: dataLike / none and the systematic
      g.at(ix, 1)->cd();
      TH1F *fr2 = gPad->DrawFrame(ptMin, rLo, ptMax, rHi); g.styleFrame(fr2, ix, 1, 0.060);
      band(sy);
      TLine *one2 = new TLine(ptMin, 1., ptMax, 1.); one2->SetLineStyle(7); one2->SetLineColor(kGray+2); one2->Draw();
      TH1D *r = (TH1D*) dl->Clone(Form("r_%s", tag[c])); r->SetDirectory(nullptr); r->Divide(no);
      TGraphErrors *gr = graph(r, false);
      gr->SetMarkerStyle(markFilledCircle); gr->SetMarkerColor(kBlack); gr->SetMarkerSize(1.4);
      gr->Draw("P same"); legR = gr;
      gPad->RedrawAxis();
    } else {
      // pp: no halves; only the systematic (same-sample, unsigned)
      g.at(ix, 1)->cd();
      TH1F *fr2 = gPad->DrawFrame(ptMin, rLo, ptMax, rHi); g.styleFrame(fr2, ix, 1, 0.060);
      band(sy);
      TLine *one2 = new TLine(ptMin, 1., ptMax, 1.); one2->SetLineStyle(7); one2->SetLineColor(kGray+2); one2->Draw();
      gPad->RedrawAxis();
      g.text(ix, 1, 0.12, "pp, same sample", 0.065);
    }
    if(!legS){ legS = new TH1D("legS", "", 1, 0, 1); legS->SetFillColorAlpha(colS, 0.30); legS->SetLineWidth(0); }
  }
  // legend in the empty top-right cell (above the pp panel)
  cv->cd();
  const double iw = (1. - g.lm - g.rm)/5., ih = (1. - g.bm - g.tm)/2.;
  TLegend *lg = new TLegend(g.lm + 4.*iw + 0.01, g.bm + ih + 0.02, 1. - g.rm, 1. - g.tm - 0.01);
  lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.030);
  lg->AddEntry(legN, "truth as MC (\"none\")", "pe");
  lg->AddEntry(legD, "data-like truth", "pe");
  lg->AddEntry(legR, "data-like / none", "p");
  lg->AddEntry(legS, "assigned systematic", "f");
  lg->Draw();
  // row titles
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034); t.SetTextAngle(90); t.SetTextAlign(21);
  t.DrawLatex(0.022, g.bm + 1.5*ih, "unfolded / true");
  t.DrawLatex(0.022, g.bm + 0.5*ih, "data-like / none");
  t.SetTextAngle(0); t.DrawLatex(g.lm + 2.5*iw, 0.02, "#it{p}_{T}^{jet} (GeV)");
  g.cmsLabel(cv, "Internal", "reverse unfolding, PYTHIA+HYDJET even / odd halves");
  savePdfTight(cv, Form("%s/figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/closure_evenOdd_reverse_dataLikeVsNone.pdf", repo));
}
