// b purity of all muon-tagged jets from the 4-category 2D fit (muon ptRel x CSVv2, MC tagger shapes, c / light at
// MC) done with three FIT ENGINES on the same windows, templates and data, pp and the four PbPb classes in one 1x5
// row, purity on top and engine / HistFactory below (2026-11-23, user: "make a plot comparing the three fit engines"):
//   HistFactory       RooStats::HistFactory, Gaussian StatError gamma per bin (the 4-category nominal 11-12 to 11-22)
//   Minuit2           hand-written Poisson likelihood + analytic Barlow-Beeston lite (the surface-fit engine)
//   TVirtualFitter    global chi2 of ROOT's fit2dHist.C, sigma^2 = data (empty cells skipped)
//   TVirtualFitter + MC var.   the same chi2 with the templates' MC variance added
// Reads rootFiles/bPurityResults/fitEngines_2D_PF<_7bins>.root of compareTVirtualFitterVsHF_PF.C; recomputes nothing.
// Ratio without error bars: same data in every engine.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/fitEngines/purity_fitEngines<_7bins>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPurity_fitEngines_PF.C("_7bins")'
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void plotPurity_fitEngines_PF(TString binTag = "_7bins", double ptLo = 80., double ptHi = 300.){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *colTag[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
  const int NV = 4;
  const char *vTag[NV]  = {"HF", "minuit", "tvf", "tvfMC"};
  const char *vName[NV] = {"HistFactory", "Minuit2, Poisson + Barlow-Beeston", "TVirtualFitter chi2 (data errors)", "TVirtualFitter chi2 + MC variance"};
  const char *vLeg[NV]  = {"HistFactory", "Poisson + BB", "TVirtualFitter #chi^{2}", "#chi^{2} + MC var."};
  const char *vHex[NV]  = {hexData, okabeHex[6], okabeHex[5], okabeHex[1]};
  const int   vMark[NV] = {markOpenCircle, markFilledSquare, markFilledDiamond, 34};
  const double vSize[NV] = {3.0, 2.0, 2.8, 2.6};

  TFile *fin = TFile::Open(repo + "/rootFiles/bPurityResults/fitEngines_2D_PF" + binTag + ".root");
  if(!fin){ printf("ERROR: run compareTVirtualFitterVsHF_PF.C first\n"); return; }
  TH1D *hP[NV][NCOL], *hR[NV][NCOL];
  for(int v = 0; v < NV; v++) for(int c = 0; c < NCOL; c++){
    TH1D *h = (TH1D*) fin->Get(Form("h_pur_%s_%s", vTag[v], colTag[c]));
    if(!h){ printf("ERROR: h_pur_%s_%s missing\n", vTag[v], colTag[c]); return; }
    hP[v][c] = (TH1D*) h->Clone(Form("pur_%d_%d", v, c)); hP[v][c]->SetDirectory(nullptr);
  }
  fin->Close();
  const int NW = hP[0][0]->GetNbinsX(); const double *edges = hP[0][0]->GetXaxis()->GetXbins()->GetArray();
  for(int v = 0; v < NV; v++) for(int c = 0; c < NCOL; c++){
    hR[v][c] = (TH1D*) hP[v][c]->Clone(Form("rat_%d_%d", v, c)); hR[v][c]->SetDirectory(nullptr);
    for(int w = 1; w <= NW; w++){ const double d = hP[0][c]->GetBinContent(w);
      hR[v][c]->SetBinContent(w, d > 0. ? hP[v][c]->GetBinContent(w)/d : 0.); hR[v][c]->SetBinError(w, 0.); }
  }

  printf("\nb purity of all muon-tagged jets, 2D 4-category fit, by fit engine (stat.)\n%-8s", "");
  for(int w = 0; w < NW; w++) printf("   %3.0f-%3.0f GeV     ", edges[w], edges[w+1]); printf("\n");
  for(int c = 0; c < NCOL; c++) for(int v = 0; v < NV; v++){
    printf("%-8s", v == 0 ? colName[c] : "");
    for(int w = 1; w <= NW; w++) printf("   %.3f +- %.3f  ", hP[v][c]->GetBinContent(w), hP[v][c]->GetBinError(w));
    printf("  %s\n", vName[v]);
  }

  const double yLo = 0.2, yHi = 0.85, rLo = 0.6, rHi = 1.4;
  TCanvas *cv = new TCanvas("cvEng", "", 2300, 1000);
  GridPads g = makeGridPads(cv, NCOL, 2, 0.055, 0.01, 0.12, 0.075);
  // the ratio row half the height of the purity row
  for(int c = 0; c < NCOL; c++){
    const double split = g.bm + 0.33*(1. - g.bm - g.tm);
    TPad *t = g.at(c, 0), *b = g.at(c, 1);
    double x1, y1, x2, y2;
    t->GetPadPar(x1, y1, x2, y2); t->SetPad(x1, split, x2, y2);
    t->SetTopMargin(g.tm/(1. - split));
    b->GetPadPar(x1, y1, x2, y2); b->SetPad(x1, 0., x2, split);
    b->SetBottomMargin(g.bm/split);
  }
  const double fs = 0.055;   // frame label size of the upper row; the lower one is rescaled to its height
  for(int c = 0; c < NCOL; c++){
    g.at(c, 0)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, c, 0, fs);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(c == 0 ? 34 : 0);
    fr->GetYaxis()->ChangeLabel(1, -1, 0.);   // "0" against the ratio row's top label
    for(int v = NV - 1; v >= 0; v--){
      styleH(hP[v][c], vHex[v], vMark[v], vSize[v]); hP[v][c]->SetLineWidth(3); hP[v][c]->Draw("E1 X0 SAME");
    }
    gPad->RedrawAxis();
    g.text(c, 0, 0.10, colName[c], 0.065, 62);
    if(c == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin();
      const double fT = 1. - gPad->GetTopMargin();
      TLegend *lg = new TLegend(fL + 0.04*fW, fT - 0.48, fL + fW, fT - 0.20);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(30);
      for(int v = 0; v < NV; v++) lg->AddEntry(hP[v][c], vLeg[v], "pe");
      lg->Draw();
    }

    g.at(c, 1)->cd();
    TH1F *fb = gPad->DrawFrame(ptLo, rLo, ptHi, rHi); g.styleFrame(fb, c, 1, fs);
    fb->GetXaxis()->SetLabelFont(43); fb->GetXaxis()->SetLabelSize(34);
    fb->GetYaxis()->SetLabelFont(43); fb->GetYaxis()->SetLabelSize(c == 0 ? 34 : 0);
    fb->GetYaxis()->SetNdivisions(504);
    fb->GetXaxis()->SetTickLength(0.03*0.67/0.33);
    TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->SetLineWidth(2); one->Draw();
    for(int v = 1; v < NV; v++){
      styleH(hR[v][c], vHex[v], vMark[v], vSize[v]); hR[v][c]->Draw("P X0 SAME");
      for(int w = 1; w <= NW; w++){   // off-scale ratios: not drawn, printed only
        const double r = hR[v][c]->GetBinContent(w), x = hR[v][c]->GetBinCenter(w);
        if(r <= rHi && (r >= rLo || hP[0][c]->GetBinContent(w) <= 0.)) continue;
        printf("NOTE: %s %s %.0f-%.0f GeV ratio %.2f is off scale (not drawn)\n", vName[v], colName[c], edges[w-1], edges[w], r);
      }
    }
    gPad->RedrawAxis();
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.018, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90);
    const double split = g.bm + 0.33*(1. - g.bm - g.tm);
    t.DrawLatex(0.016, split + 0.5*(1. - g.tm - split), "b purity of muon-tagged jets");
    t.SetTextSize(0.028); t.DrawLatex(0.016, g.bm + 0.5*(split - g.bm), "ratio to HistFactory"); }
  g.cmsLabel(cv, "Internal", "pp, PbPb (5.02 TeV)   #it{p}_{T}^{rel} #times CSVv2 fit", 1.0);
  const TString out = repo + "/figures/bPurity/PFJets_PbPb/csvV2/fitEngines/purity_fitEngines" + binTag + ".pdf";
  savePdfTight(cv, out);
}
