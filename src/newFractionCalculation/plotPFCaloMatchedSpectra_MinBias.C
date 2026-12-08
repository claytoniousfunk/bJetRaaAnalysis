// PbPb PF jet spectra from MinBias alone, all PF jets vs PF jets with an
// akPu4Calo jet within dR < 0.2 ("calo-matched", PbPb_scan.C caloMatchDr), per
// centrality class, each normalized to unit integral over [150,200] GeV.
//
//   top    : normalized spectra, all (left) and calo-matched (right)
//   bottom : each class / 50-80%
// The calo-matched fraction, matched / all, is printed, no longer drawn (2026-11-02, user).
//
// The calo match is a jet-ID-like test: a PF jet built from combinatorial
// background need not have a calo jet on its axis. If the PF 10-30% anomaly
// (10-30% low-pT excess as large as 0-10%) is combinatorial, it should shrink
// in the calo-matched spectra. There is no pp version: the pp scans do not
// carry the calo-match histograms.
//
// Input: PbPb_MinBias_Part1 PF, manual JEC, jetTrkMaxFilter, 2026-10-05,
// ultra-fine centrality summed into the nominal classes (coarseCent.h). The
// calo match takes the closest calo jet of any pT; matched / all is formed
// from the same jets with the same weights, so it is a plain efficiency.
//
// Usage, from src/newFractionCalculation/:
//   root -l -b -q plotPFCaloMatchedSpectra_MinBias.C

#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/ratioPanel.h"
#include "../../headers/plotting/coarseCent.h"
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include <cstdio>

namespace {

const char *inFile = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/"
  "PbPb_MinBias_Part1_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-5_ultraFineCentBins.root";
const char *outPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/"
                      "JetsPerZ/PFCaloMatchedSpectra_MinBias.pdf";

const double normLo = 150., normHi = 200.;   // MinBias runs out of jets above ~200
const double xLo = 50., xHi = 300.;
const int    NEdge = 23;
const double edges[NEdge] = {50,55,60,65,70,75,80,85,90,95,100,110,120,130,140,
                             150,160,180,200,240,280,350,500};

const int   NCls = 4;
const char *clsLabel[NCls] = {"0-10%","10-30%","30-50%","50-80%"};
const char *clsHex[NCls]   = {okabeHex[0], okabeHex[6], okabeHex[5], okabeHex[3]};
const int   clsMark[NCls]  = {markFilledCircle, markOpenSquare, markFilledDiamond, markOpenCircle};

TH1D *classSpectrum(TFile *f, const char *base, int c)
{
  TH1D *s = coarseSum1(f, base, c, base);
  if(!s){ printf("ERROR: %s missing for %s\n", base, clsLabel[c]); return nullptr; }
  TH1D *r = (TH1D*) s->Rebin(NEdge - 1, Form("%s_r_%d", base, c), edges);
  r->SetDirectory(nullptr);
  delete s;
  return r;   // counts
}

TH1D *normalized(TH1D *counts, const char *name)
{
  TH1D *h = (TH1D*) counts->Clone(name);
  h->SetDirectory(nullptr);
  h->Scale(1., "width");
  const double I = h->Integral(h->FindBin(normLo + 1e-6), h->FindBin(normHi - 1e-6), "width");
  if(I > 0.) h->Scale(1./I);
  return h;
}

} // namespace

void plotPFCaloMatchedSpectra_MinBias()
{
  initPlotStyle();
  TH1::AddDirectory(false);

  TFile *f = TFile::Open(inFile);
  if(!f || f->IsZombie()){ printf("ERROR: cannot open %s\n", inFile); return; }

  TH1D *all[NCls], *mat[NCls], *nAll[NCls], *nMat[NCls], *frac[NCls];
  for(int c = 0; c < NCls; c++){
    all[c] = classSpectrum(f, "h_inclRecoJetPt", c);
    mat[c] = classSpectrum(f, "h_inclRecoJetPt_caloMatched", c);
    if(!all[c] || !mat[c]) return;
    nAll[c] = normalized(all[c], Form("nAll_%d", c));
    nMat[c] = normalized(mat[c], Form("nMat_%d", c));
    // same jets, same weights: binomial errors
    frac[c] = (TH1D*) mat[c]->Clone(Form("frac_%d", c));
    frac[c]->SetDirectory(nullptr);
    frac[c]->Divide(mat[c], all[c], 1., 1., "B");
    for(TH1D *h : {nAll[c], nMat[c], frac[c]}) styleH(h, clsHex[c], clsMark[c], 1.3);
  }

  printf("\n  %-8s  %-34s %-34s %s\n", "", "all PF: class / 50-80%", "calo-matched: class / 50-80%", "matched fraction");
  printf("  %-8s", "class");
  const double show[] = {50., 60., 70., 90., 120.};
  for(int k = 0; k < 3; k++) for(double x : show) printf(" %5.0f", x);
  printf("\n");
  for(int c = 0; c < NCls; c++){
    printf("  %-8s", clsLabel[c]);
    for(double x : show){ int b = nAll[c]->FindBin(x + 1e-3); printf(" %5.2f", nAll[c]->GetBinContent(b)/nAll[NCls-1]->GetBinContent(b)); }
    for(double x : show){ int b = nMat[c]->FindBin(x + 1e-3); printf(" %5.2f", nMat[c]->GetBinContent(b)/nMat[NCls-1]->GetBinContent(b)); }
    for(double x : show){ int b = frac[c]->FindBin(x + 1e-3); printf(" %5.2f", frac[c]->GetBinContent(b)); }
    printf("\n");
  }

  // two columns sharing a border, spectrum over ratio; text in pixels (font 43) so every pad matches
  TCanvas *cv = new TCanvas("cPFCalo", "", 1300, 1000);
  const double lm = 0.125, rm = 0.04, tm = 0.075, bm = 0.125, padW = (1. - lm - rm)/2.;
  const double yBreak = bm + (1. - bm - tm)*0.32;
  const int lbl = 40, ttl = 44;
  const char *colTitle[2] = {"All PF jets", "Calo-matched PF jets"};
  for(int ic = 0; ic < 2; ic++){
    TH1D **h = ic == 0 ? nAll : nMat;
    const double x1 = ic == 0 ? 0. : lm + padW, x2 = ic == 0 ? lm + padW : 1.;
    for(int row = 0; row < 2; row++){
      const double y1 = row == 0 ? yBreak : 0., y2 = row == 0 ? 1. : yBreak;
      cv->cd(); TPad *p = new TPad(Form("p_%d_%d", ic, row), "", x1, y1, x2, y2); p->Draw(); p->cd();
      p->SetLeftMargin(ic == 0 ? lm/(x2 - x1) : 0.); p->SetRightMargin(ic == 1 ? rm/(x2 - x1) : 0.);
      p->SetTopMargin(row == 0 ? tm/(y2 - y1) : 0.); p->SetBottomMargin(row == 1 ? bm/(y2 - y1) : 0.);
      p->SetTicks(1, 1); p->SetLogy(row == 0);   // log: the spectra fall by ~4 orders of magnitude
      TH1F *fr = row == 0 ? p->DrawFrame(xLo, 2e-3, xHi, 3e3) : p->DrawFrame(xLo, 0., xHi, 10.);
      for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(lbl); ax->SetTitle(""); }
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetLabelOffset(0.03);
      if(row == 0) fr->GetXaxis()->SetLabelSize(0);
      if(ic == 1){ fr->GetYaxis()->SetLabelSize(0); fr->GetXaxis()->ChangeLabel(1, -1, 0.); }   // the first label would be cut by the pad edge
      if(ic == 0 && row == 1){ fr->GetXaxis()->ChangeLabel(-1, -1, 0.); fr->GetYaxis()->SetNdivisions(505); fr->GetYaxis()->ChangeLabel(-1, -1, 0.); }
      if(row == 0){
        for(int c = NCls - 1; c >= 0; c--){ styleH(h[c], clsHex[c], clsMark[c], clsMark[c] == markFilledDiamond ? 2.7 : 1.8); h[c]->SetLineWidth(3); h[c]->Draw("E1 X0 SAME"); }
        TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(ttl); t.SetTextAlign(33);
        t.DrawLatex(1. - p->GetRightMargin() - 0.04, 1. - p->GetTopMargin() - 0.03, colTitle[ic]);
        if(ic == 0){
          TLegend *lg = new TLegend(p->GetLeftMargin() + 0.42, 0.34, 1. - 0.04, 0.76); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(lbl);
          for(int c = NCls - 1; c >= 0; c--) lg->AddEntry(h[c], clsLabel[c], "pe");   // peripheral to central
          lg->Draw();
        }
      } else {
        TLine *u = new TLine(xLo, 1., xHi, 1.); u->SetLineStyle(2); u->SetLineWidth(3); u->SetLineColor(kGray + 2); u->Draw();
        for(int c = NCls - 2; c >= 0; c--){
          TH1D *r = makeRatio(h[c], h[NCls-1], Form("r_%d_%d", ic, c), RatioErr::kBoth);
          styleH(r, clsHex[c], clsMark[c], clsMark[c] == markFilledDiamond ? 2.7 : 1.8); r->SetLineWidth(3); r->Draw("E1 X0 SAME");
        }
      }
      p->RedrawAxis();
    }
  }
  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(ttl);
  t.SetTextAlign(21); t.DrawLatex(lm + padW, 0.022, "#it{p}_{T}^{jet} (GeV)");
  t.SetTextAngle(90); t.SetTextAlign(21); t.SetTextSize(38);
  t.DrawLatex(0.035, yBreak + (1. - tm - yBreak)/2., "d#it{N}/d#it{p}_{T}^{jet} (norm., 150-200 GeV)");
  t.SetTextSize(32); t.DrawLatex(0.035, bm + (yBreak - bm)/2., "class / 50-80%");
  t.SetTextSize(ttl);
  t.SetTextAngle(0); t.SetTextAlign(11); t.SetTextFont(63); t.DrawLatex(lm, 1. - tm + 0.018, "CMS Internal");
  t.SetTextFont(43); t.SetTextSize(lbl); t.SetTextAlign(31); t.DrawLatex(1. - rm, 1. - tm + 0.018, "PbPb MinBias (5.02 TeV)");

  savePdfTight(cv, outPath);
  printf("\n  figure: %s\n", outPath);
}
