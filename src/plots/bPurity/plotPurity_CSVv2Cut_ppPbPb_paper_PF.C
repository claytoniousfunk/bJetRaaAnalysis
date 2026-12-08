// Paper version (2026-11-09, HIN-23-008 draft) of plotPurity_CSVv2Cut_ppPbPb_PF.C: the same CSVv2-cut
// purity with its systematic boxes and the MC b fraction, over the reported 80-200 GeV only, without
// the superseded ptRel-only fit of all jets. Original header:
// b purity of all muon-tagged jets from a ptRel fit after a CSVv2 cut, pp and the
// four PbPb classes in one row (2026-11-01, user: slide 12 with pp as well). Figure 1
// of fitPtRelCSVv2Cut_PF_PbPb.C plus a pp panel, same drawing, 60-300 GeV.
// Reads the output of fitPtRelCSVv2Cut_lowPt_PF.C(<wp>, <fitMax>) (same fit as the 80-300 GeV macros,
// values identical there; below 80 GeV the PbPb templates are pThat > 30 only) and the
// ptRel-only purity files; recomputes nothing. CSVv2 systematic, open boxes: the relative total of
// systematics_CSVv2Cut_PF.C. It is derived for 80-300 GeV only; its 60-80 GeV bins carry the 80-100 GeV
// relative value, borrowed, not derived.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/purity_ppPbPb_paper_wp<cut>_fit<max>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPurity_CSVv2Cut_ppPbPb_paper_PF.C(0.54, 5.0)'
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TBox.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void plotPurity_CSVv2Cut_ppPbPb_paper_PF(double wp = 0.54, double fitMax = 5.0){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString wpTag = TString::Format("wp%.2f", wp).ReplaceAll(".", "p");
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *colTag[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
  TFile *fFit = TFile::Open(repo + Form("/rootFiles/bPurityResults/ptRelCSVv2Cut_lowPt_PF_%s_fit%g.root", wpTag.Data(), fitMax));
  TFile *fPPnom = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_total_PFJets_pp.root");
  TFile *fPbNom = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_PFJets_PbPb.root");
  const char *wpSuffix = wp < 0.6 ? "loose" : wp < 0.87 ? "medium" : wp < 0.93 ? "shapes" : "tight";
  TFile *fPPcsv = TFile::Open(repo + Form("/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2%s.root", wpSuffix));
  TFile *fPbCsv = TFile::Open(repo + Form("/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2%s.root", wpSuffix));
  if(!fFit || !fPPnom || !fPbNom || !fPPcsv || !fPbCsv){ printf("ERROR: inputs missing\n"); return; }

  const int NW = 7; const double edges[NW + 1] = {60., 70., 80., 100., 120., 150., 200., 300.};
  TH1D *hC[NCOL], *hN[NCOL], *hNs[NCOL], *hMC[NCOL]; double csvSys[NCOL][NW];
  for(int c = 0; c < NCOL; c++){
    auto bk = [&](const char *n){ TH1D *h = new TH1D(Form("%s_%d", n, c), "", NW, edges); h->SetDirectory(nullptr); return h; };
    hC[c] = bk("corr"); hN[c] = bk("nom"); hNs[c] = bk("nomSys"); hMC[c] = bk("mc");
    TH1 *cr = (TH1*) fFit->Get(Form("h_purCorr_%s", colTag[c])), *mc = (TH1*) fFit->Get(Form("h_purAllMC_%s", colTag[c]));
    TH1 *n  = c == 0 ? (TH1*) fPPnom->Get("h_bPurity_nominal") : (TH1*) fPbNom->Get(Form("h_bPurity_nominal_%s", colTag[c]));
    TH1 *ns = c == 0 ? (TH1*) fPPnom->Get("h_sysAbs_total") : (TH1*) fPbNom->Get(Form("h_sysAbs_total_%s", colTag[c]));
    TH1 *cn = c == 0 ? (TH1*) fPPcsv->Get("h_bPurity_nominal") : (TH1*) fPbCsv->Get(Form("h_bPurity_nominal_%s", colTag[c]));
    TH1 *cs = c == 0 ? (TH1*) fPPcsv->Get("h_sysAbs_total") : (TH1*) fPbCsv->Get(Form("h_sysAbs_total_%s", colTag[c]));
    if(!cn || !cs || !cr || !n || !ns || !mc){ printf("ERROR: histogram missing, %s\n", colName[c]); return; }
    printf("%-7s", colName[c]);
    for(int w = 0; w < NW; w++){
      const double x = 0.5*(edges[w] + edges[w+1]);
      const double v = n->GetBinContent(n->FindBin(x)), s = ns->GetBinContent(ns->FindBin(x));   // h_sysAbs_total: the systematic as content
      hN[c]->SetBinContent(w + 1, v); hNs[c]->SetBinContent(w + 1, v); hNs[c]->SetBinError(w + 1, s);
      hMC[c]->SetBinContent(w + 1, mc->GetBinContent(mc->FindBin(x)));
      hC[c]->SetBinContent(w + 1, cr->GetBinContent(cr->FindBin(x))); hC[c]->SetBinError(w + 1, cr->GetBinError(cr->FindBin(x)));
      const double cv0 = cn->GetBinContent(cn->FindBin(x));
      csvSys[c][w] = cv0 > 0. ? cs->GetBinContent(cs->FindBin(x))/cv0*hC[c]->GetBinContent(w + 1) : 0.;
      printf("  %.3f+-%.3f+-%.3f", hC[c]->GetBinContent(w + 1), hC[c]->GetBinError(w + 1), csvSys[c][w]);
    }
    printf("\n");
  }

  TCanvas *cv = new TCanvas("cvPur", "", 2300, 700);
  GridPads g = makeGridPads(cv, NCOL, 1, 0.055, 0.01, 0.17, 0.10);
  TLegend *lg = nullptr;
  for(int c = 0; c < NCOL; c++){
    g.at(c, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., 1.0); g.styleFrame(fr, c, 0, 0.055);
    fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(34);   // pixels, so the wider pp pad matches the others
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(c == 0 ? 34 : 0);
    styleLine(hMC[c], "#8C8C8C", 4); hMC[c]->SetLineStyle(7); hMC[c]->Draw("HIST SAME");
    hMC[c]->GetXaxis()->SetRange(3, 6); hC[c]->GetXaxis()->SetRange(3, 6);   // 80-200 GeV
    for(int w = 2; w < 6; w++){   // open systematic boxes, 80-200 GeV
      const double x0 = hC[c]->GetBinCenter(w + 1), hw = 0.32*hC[c]->GetBinWidth(w + 1), y = hC[c]->GetBinContent(w + 1);
      TBox *b = new TBox(x0 - hw, TMath::Max(0., y - csvSys[c][w]), x0 + hw, TMath::Min(1.0, y + csvSys[c][w]));
      b->SetFillStyle(0); b->SetLineColor(TColor::GetColor(okabeHex[1])); b->SetLineWidth(2); b->Draw();
    }
    styleH(hC[c], okabeHex[1], markFilledDiamond, 2.8); hC[c]->SetLineWidth(3); hC[c]->Draw("E1 X0 SAME");
    g.text(c, 0, 0.09, colName[c], 0.065, 62);
    if(c == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin();
      lg = new TLegend(fL + 0.30*fW, 0.65, fL + fW, 0.885); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(36);
      lg->AddEntry(hC[c], "data", "pe");
      lg->AddEntry(hMC[c], "simulation", "l");
      lg->Draw();
    }
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "b purity of muon-tagged jets", 0.050, 0.018, 0.02);
  g.cmsLabel(cv, "Internal", "pp, PbPb (5.02 TeV)", 1.2);
  const TString out = repo + Form("/figures/bPurity/PFJets_PbPb/csvV2/purity_ppPbPb_paper_%s_fit%g.pdf", wpTag.Data(), fitMax);
  savePdfTight(cv, out);
}
