// Effect of the W-decay muon filter (p_T^mu / p_T^jet < 0.75) on the muon pT of
// muon-tagged jets: data without and with the filter against the simulation,
// one page, rows = jet-pT windows 80-90 ... 150-200 GeV, columns = pp and PbPb
// 50-80, 30-50, 10-30, 0-10%, each cell a spectrum panel (log y) over a data /
// simulation panel (linear) (AN appendix app:WDecayFilter, 2026-12-04).
//
// House-style copy of plotMuonPt_WDecayFilterEffect.C (the 2026-02-26 group
// meeting plots), SAME INPUT FILES and normalization:
//   with filter   unit area over 15-100 GeV
//   no filter     scaled by the same factor (1 / with-filter count), so the
//                 W excess shows as the surplus over the filtered curve
//   simulation    unit area (PYTHIA DiJet in pp, PYTHIA+HYDJET DiJet in PbPb,
//                 both with the filter)
// then divided by the bin width. Log y on the spectra: the W peak sits 2-3
// decades below the low-pT muons. The input scans are of the February 2026
// generation (pp with / without filter 2026-02-10 / 02-19, PbPb 2026-01-13 /
// 02-19); they are only compared with each other.
//
// Usage, from src/plots/muonPt/:
//   root -l -b -q plotMuonPt_WDecayFilterEffect_grid.C
// Writes figures/muPt/WDecayFilterEffect/muonPt_WDecayFilterEffect_grid.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLine.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TSystem.h"
#include "../../../headers/plotting/plotStyle.h"

namespace wf {

const TString dir = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/";
const TString fPPwith = dir + "pp/latest/pp_SingleMuon_mu12_pTmu-15_tight_jetTrkMaxFilter_WDecayFilter_2026-2-10.root";
const TString fPPno   = dir + "pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_jetTrkMaxFilter_2026-2-19.root";
const TString fPY     = dir + "PYTHIA/latest/PYTHIA_DiJet_pThat-30_mu12_pTmu-15to999_tight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_2026-2-19.root";
const TString fAAwith = dir + "PbPb/latest/PbPb_SingleMuon_mu12_pTmu-15_tight_WDecayFilter_2026-1-13.root";
const TString fAAno   = dir + "PbPb/latest/PbPb_SingleMuon_mu12_pTmu-15to999_tight_2026-2-19.root";
const TString fPH     = dir + "PYTHIAHYDJET/latest/PYTHIAHYDJET_DiJet_pThat-30_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_leadingXjetDumpFilter_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_2026-1-14.root";

const int nWin = 5;
const double wLo[nWin] = { 80.,  90., 100., 120., 150.};
const double wHi[nWin] = { 90., 100., 120., 150., 200.};

// muon pT edges, every one on a 1 GeV boundary of the scans
const double muEdges[] = {15,17,19,21,23,25,28,31,34,37,40,45,50,55,60,65,70,75,80,85,90,100};
const int nMu = (int)(sizeof(muEdges)/sizeof(double)) - 1;

TH2D* get2D(TFile *f, const TString &name)
{
  TH2D *h = (TH2D*) f->Get(name);
  if(!h) printf("ERROR: %s not in %s\n", name.Data(), f->GetName());
  return h;
}

// muon pT in one jet-pT window, from the map's OWN jet-pT axis
TH1D* window(TH2D *H, double lo, double hi, const char *name)
{
  const int b1 = H->GetYaxis()->FindBin(lo + 1e-6), b2 = H->GetYaxis()->FindBin(hi - 1e-6);
  TH1D *p = H->ProjectionX(Form("%s_raw", name), b1, b2, "e");
  TH1D *r = rebinTo(p, nMu, muEdges, name);
  delete p;
  return r;
}

} // namespace wf

void plotMuonPt_WDecayFilterEffect_grid()
{
  using namespace wf;
  initPlotStyle();
  const TString outDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/muPt/WDecayFilterEffect/";
  gSystem->mkdir(outDir, kTRUE);

  TFile *ppW = TFile::Open(fPPwith), *ppN = TFile::Open(fPPno), *py = TFile::Open(fPY);
  TFile *aaW = TFile::Open(fAAwith), *aaN = TFile::Open(fAAno), *ph = TFile::Open(fPH);
  for(TFile *f : {ppW, ppN, py, aaW, aaN, ph}) if(!f || f->IsZombie()){ printf("ERROR: cannot open an input\n"); return; }

  // columns peripheral to central
  struct Col { const char *label; TH2D *with, *no, *mc; };
  const char *base = "h_mupt_recoJetPt_inclRecoMuonTag_triggerOn";
  std::vector<Col> cols = {{"pp", get2D(ppW, base), get2D(ppN, base), get2D(py, Form("%s_allJets_T0", base))}};
  const char *cl[5] = {"", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  for(int c : {4, 3, 2, 1})
    cols.push_back({cl[c], get2D(aaW, Form("%s_C%d", base, c)), get2D(aaN, Form("%s_C%d", base, c)), get2D(ph, Form("%s_allJets_C%dT0", base, c))});
  for(auto &C : cols) if(!C.with || !C.no || !C.mc) return;

  // ---- layout: 5 columns x 5 row blocks, each block = spectrum + ratio ----
  const int nCol = cols.size();
  const double W = 2000., H = 2600.;
  const double lm = 0.075, rm = 0.008, tm = 0.035, bm = 0.040;
  const double fUp = 0.66;                                   // spectrum share of a block
  const double iw = (1. - lm - rm)/nCol, bh = (1. - tm - bm)/nWin;
  const double xLo = 15., xHi = 100.;
  const int px = 32;                                         // label size, pixels (font 43)

  TCanvas *cv = new TCanvas("cv_wf", "", W, H);
  const int cWith = TColor::GetColor(hexData), cNo = TColor::GetColor(okabeHex[6]), cMC = TColor::GetColor(hexMC);
  TH1D *legWith = nullptr, *legNo = nullptr, *legMC = nullptr;

  for(int iw0 = 0; iw0 < nWin; iw0++) for(int ix = 0; ix < nCol; ix++){
    const Col &C = cols[ix];
    TH1D *hW = window(C.with, wLo[iw0], wHi[iw0], Form("hW_%d_%d", iw0, ix));
    TH1D *hN = window(C.no,   wLo[iw0], wHi[iw0], Form("hN_%d_%d", iw0, ix));
    TH1D *hM = window(C.mc,   wLo[iw0], wHi[iw0], Form("hM_%d_%d", iw0, ix));
    const double nW = hW->Integral(), nM = hM->Integral();      // counts, before the width scaling
    if(nW <= 0. || nM <= 0.){ printf("ERROR: empty window %s %.0f-%.0f\n", C.label, wLo[iw0], wHi[iw0]); return; }
    hW->Scale(1./nW, "width"); hN->Scale(1./nW, "width"); hM->Scale(1./nM, "width");
    TH1D *rW = (TH1D*) hW->Clone(Form("rW_%d_%d", iw0, ix)); rW->Divide(hM);
    TH1D *rN = (TH1D*) hN->Clone(Form("rN_%d_%d", iw0, ix)); rN->Divide(hM);
    if(ix == 0) printf("  %-12s %3.0f-%3.0f GeV  no filter / with filter = %.3f\n", C.label, wLo[iw0], wHi[iw0], hN->Integral("width"));

    // pad geometry in canvas NDC; outer pads carry the outer margins
    const bool L = ix == 0, R = ix == nCol-1, T = iw0 == 0, B = iw0 == nWin-1;
    const double x1 = L ? 0. : lm + ix*iw, x2 = R ? 1. : lm + (ix+1)*iw;
    const double yTop = 1. - tm - iw0*bh, ySplit = yTop - fUp*bh, yBot = yTop - bh;
    const double pw = x2 - x1;
    for(int part = 0; part < 2; part++){
      const double y1 = part == 0 ? ySplit : (B ? 0. : yBot), y2 = part == 0 ? (T ? 1. : yTop) : ySplit;
      TPad *p = new TPad(Form("p_%d_%d_%d", iw0, ix, part), "", x1, y1, x2, y2);
      const double ph_ = y2 - y1;
      p->SetLeftMargin(L ? lm/pw : 0.); p->SetRightMargin(R ? rm/pw : 0.);
      p->SetTopMargin(part == 0 && T ? tm/ph_ : 0.); p->SetBottomMargin(part == 1 && B ? bm/ph_ : 0.);
      p->SetFillStyle(0); p->SetFrameFillStyle(0);
      if(part == 0) p->SetLogy();
      cv->cd(); p->Draw(); p->cd();

      TH1F *fr = part == 0 ? p->DrawFrame(xLo, 3e-6, xHi, 8.) : p->DrawFrame(xLo, 0., xHi, 2.);
      for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(43); ax->SetLabelSize(px); ax->SetTickLength(0.03); }
      fr->GetXaxis()->SetNdivisions(505); fr->GetYaxis()->SetNdivisions(part == 0 ? 505 : 504);
      if(!L) fr->GetYaxis()->SetLabelSize(0.);
      if(!(part == 1 && B)) fr->GetXaxis()->SetLabelSize(0.);
      if(part == 1 && B && !R) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);   // "100" against the next column's "20"
      if(part == 1 && L) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);          // "2" against the spectrum's lowest label
      fr->GetYaxis()->SetTickLength(0.03*0.2/iw);

      if(part == 0){
        hM->SetLineColor(cMC); hM->SetLineWidth(3); hM->SetMarkerSize(0); hM->SetFillStyle(0);
        hM->Draw("hist same");
        hN->SetMarkerStyle(markOpenSquare); hN->SetMarkerSize(1.6); hN->SetMarkerColor(cNo); hN->SetLineColor(cNo); hN->SetLineWidth(2);
        hN->Draw("PE same");
        hW->SetMarkerStyle(markFilledCircle); hW->SetMarkerSize(1.6); hW->SetMarkerColor(cWith); hW->SetLineColor(cWith); hW->SetLineWidth(2);
        hW->Draw("PE same");
        TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(px + 2);
        const double xl = p->GetLeftMargin() + 0.05, yt = 1. - p->GetTopMargin() - 0.13;
        if(T) la.DrawLatex(xl, yt, C.label);
        if(L){ la.SetTextAlign(31); la.DrawLatex(1. - 0.04, yt, Form("%.0f-%.0f GeV", wLo[iw0], wHi[iw0])); }
        if(ix == 0 && iw0 == 0){ legWith = hW; legNo = hN; legMC = hM; }
      } else {
        TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray + 1); one->Draw();
        rN->SetMarkerStyle(markOpenSquare); rN->SetMarkerSize(1.6); rN->SetMarkerColor(cNo); rN->SetLineColor(cNo); rN->SetLineWidth(2);
        rW->SetMarkerStyle(markFilledCircle); rW->SetMarkerSize(1.6); rW->SetMarkerColor(cWith); rW->SetLineColor(cWith); rW->SetLineWidth(2);
        rN->Draw("PE same"); rW->Draw("PE same");
      }
      p->RedrawAxis();
    }
  }

  // legend in the empty lower left of the pp 80-90 GeV spectrum, below the falling data
  cv->cd();
  TLegend *leg = new TLegend(lm + 0.03*iw, 1. - tm - 0.995*fUp*bh, lm + 0.70*iw, 1. - tm - 0.70*fUp*bh);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(px);
  leg->AddEntry(legWith, "Data, filter", "pe");
  leg->AddEntry(legNo,   "Data, no filter", "pe");
  leg->AddEntry(legMC,   "Simulation", "l");
  leg->Draw();

  // titles and CMS label
  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(34);
  t.SetTextAlign(21); t.DrawLatex(lm + (1. - lm - rm)/2., 0.006, "Muon #it{p}_{T} (GeV)");
  t.SetTextAngle(90); t.SetTextAlign(21);
  t.DrawLatex(0.022, bm + (1. - tm - bm)/2., "1/#it{N} d#it{N}/d#it{p}_{T}^{#mu} (GeV^{-1}),   lower panels: data / simulation");
  t.SetTextAngle(0); t.SetTextAlign(11);
  t.SetTextFont(63); t.SetTextSize(44); t.DrawLatex(lm, 1. - tm + 0.008, "CMS");
  t.SetTextFont(53); t.SetTextSize(36); t.DrawLatex(lm + 0.060, 1. - tm + 0.008, "Internal");
  t.SetTextFont(43); t.SetTextSize(32); t.SetTextAlign(31);
  t.DrawLatex(1. - rm, 1. - tm + 0.008, "#it{p}_{T}^{#mu} > 15 GeV, |#it{#eta}^{#mu}| < 2.0, |#it{#eta}^{jet}| < 1.6     #sqrt{#it{s}_{NN}} = 5.02 TeV");

  savePdfTight(cv, outDir + "muonPt_WDecayFilterEffect_grid.pdf");
}
