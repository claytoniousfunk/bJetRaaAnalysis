// b purity of all muon-tagged jets for the ptRel fit VARIATIONS of the CSVv2-cut fit, pp and the
// four PbPb classes in one 1x5 row, purity on top and variation / nominal below (2026-11-12, user:
// slide 2 of the 2026-11-12 group meeting, "the purity numbers per system from these variations on a
// single plot").
//   nominal      b free, c / light at the MC ratio
//   light fixed  light fraction at MC, b and c free           (BJET_PTREL_LIGHT=mc)
//   c / b fixed  c / b at MC, light free                      (BJET_PTREL_CB=mc)
// All at 0.2 GeV ptRel bins, fit 0-5 GeV, as written by systematics_CSVv2Cut_PF.C into the chain's
// purity files (P = P_tag f_pass / eps_b(MC)); recomputes nothing. Error bars = fit statistics as
// stored. With c / b fixed, f_b sits at its limit 1 / (1 + r_cb) in most windows, so those Hesse
// errors mean nothing. The ratio carries no error bars: same data in every variation.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/purity_fitVariations_<wp>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPurity_fitVariations_PF.C("loose")'
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void plotPurity_fitVariations_PF(TString wp = "loose", double ptLo = 80., double ptHi = 300.){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *colTag[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
  const int NV = 3;
  const char *vTag[NV]  = {"", "_lightFixMC_bin0p2", "_cbFixMC"};
  const char *vName[NV] = {"nominal (c / light at MC)", "light fixed at MC, b and c free", "c / b fixed at MC, light free"};
  const char *vLeg[NV]  = {"c / light fixed", "light fixed", "c / b fixed"};
  const char *vHex[NV]  = {hexData, okabeHex[6], okabeHex[5]};
  const int   vMark[NV] = {markOpenCircle, markFilledSquare, markFilledDiamond};   // open nominal on top, so a coinciding variation shows inside it
  const double vSize[NV] = {3.0, 2.0, 2.8};

  const int NW = 5; const double edges[NW + 1] = {80., 100., 120., 150., 200., 300.};
  TH1D *hP[NV][NCOL], *hR[NV][NCOL];
  for(int v = 0; v < NV; v++){
    TFile *fPP = TFile::Open(repo + Form("/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2%s%s.root", wp.Data(), vTag[v]));
    TFile *fPb = TFile::Open(repo + Form("/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2%s%s.root", wp.Data(), vTag[v]));
    if(!fPP || !fPb){ printf("ERROR: purity files missing for '%s'\n", vTag[v]); return; }
    for(int c = 0; c < NCOL; c++){
      TH1 *h = c == 0 ? (TH1*) fPP->Get("h_bPurity_nominal") : (TH1*) fPb->Get(Form("h_bPurity_nominal_%s", colTag[c]));
      if(!h){ printf("ERROR: h_bPurity_nominal %s missing in '%s'\n", colTag[c], vTag[v]); return; }
      hP[v][c] = new TH1D(Form("pur_%d_%d", v, c), "", NW, edges); hP[v][c]->SetDirectory(nullptr);
      for(int w = 0; w < NW; w++){
        const int b = h->FindBin(0.5*(edges[w] + edges[w+1]));
        if(fabs(h->GetBinLowEdge(b) - edges[w]) > 1e-6 || fabs(h->GetBinLowEdge(b+1) - edges[w+1]) > 1e-6){
          printf("ERROR: %s %s bin %g-%g does not match %g-%g\n", vTag[v], colTag[c], h->GetBinLowEdge(b), h->GetBinLowEdge(b+1), edges[w], edges[w+1]); return; }
        hP[v][c]->SetBinContent(w + 1, h->GetBinContent(b)); hP[v][c]->SetBinError(w + 1, h->GetBinError(b));
      }
    }
    fPP->Close(); fPb->Close();
  }
  for(int v = 0; v < NV; v++) for(int c = 0; c < NCOL; c++){
    hR[v][c] = (TH1D*) hP[v][c]->Clone(Form("rat_%d_%d", v, c)); hR[v][c]->SetDirectory(nullptr);
    for(int w = 1; w <= NW; w++){ const double d = hP[0][c]->GetBinContent(w);
      hR[v][c]->SetBinContent(w, d > 0. ? hP[v][c]->GetBinContent(w)/d : 0.); hR[v][c]->SetBinError(w, 0.); }
  }

  printf("\nb purity of all muon-tagged jets, CSVv2 %s, fit 0-5 GeV, 0.2 GeV bins (stat.)\n%-8s", wp.Data(), "");
  for(int w = 0; w < NW; w++) printf("   %3.0f-%3.0f GeV     ", edges[w], edges[w+1]); printf("\n");
  for(int c = 0; c < NCOL; c++) for(int v = 0; v < NV; v++){
    printf("%-8s", v == 0 ? colName[c] : "");
    for(int w = 1; w <= NW; w++) printf("   %.3f +- %.3f  ", hP[v][c]->GetBinContent(w), hP[v][c]->GetBinError(w));
    printf("  %s\n", vName[v]);
  }

  const double yLo = 0., yHi = 1.0, rLo = 0.5, rHi = 1.5;
  TCanvas *cv = new TCanvas("cvVar", "", 2300, 1000);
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
      TLegend *lg = new TLegend(fL + 0.04*fW, fT - 0.40, fL + fW, fT - 0.15);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(34);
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
    t.SetTextSize(0.028); t.DrawLatex(0.016, g.bm + 0.5*(split - g.bm), "ratio to c / light fixed"); }
  g.cmsLabel(cv, "Internal", Form("pp, PbPb (5.02 TeV)   CSVv2 > %s", wp == "loose" ? "0.54" : "0.84"), 1.0);
  const TString out = repo + Form("/figures/bPurity/PFJets_PbPb/csvV2/purity_fitVariations_%s.pdf", wp.Data());
  savePdfTight(cv, out);
}
