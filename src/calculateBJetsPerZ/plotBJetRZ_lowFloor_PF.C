// b-jet R_Z from 60 GeV with the LOW-FLOOR b-jet unfolding, nominal purity and the CSVv2 working points,
// per class (2026-10-26, user: "show the bJet RZ all the way down to this low pt"; option "unfolded variant").
//
// LOW FLOOR (BJET_UNFOLD_LOWFLOOR=1, purityVariant.h / bJetUnfoldExt.h): reco floor 50 GeV instead of 70 (the pp
// data start at 50, so R_Z cannot go lower by any method), truth axis [20, 50) [50, 60) | 60 70 80 100 120 150
// 200 | [200, 500]: 60-80 GeV become reported bins, 50-60 GeV is the buffer next to the floor. Inputs, in order:
//   src/plots/bPurity/fitPtRelCSVv2Cut_lowPt_PF.C(<wp>, 5.0) for the four wp, makeCSVv2PurityFiles_lowFloor_PF.C(5.0)
//     (the CSVv2 purity at 50-80 GeV from the low-pT fits; the nominal files copied)
//   then with BJET_UNFOLD_LOWFLOOR=1 and BJET_PURITY_VARIANT unset (nominal) or csvV2_<wp>, from src/calculateBJetsPerZ/:
//     the four pp steps (constructBJetSpectrum / unfoldBJetSpectrum / correctMuonRecoEff / correctMuonTagFrequency
//     _caloJets_pp.C("PFJets"), RooUnfold loaded), then
//     bJetChain_caloJets_PbPb.C("dedicated","PFJets","","","","_lowFloor" or "_csvV2<wp>_lowFloor")
//   (switch off, the edited chain reproduces the nominal exactly, 2026-10-26)
// Drawn: R_Z(b) = r_b_PbPbOverPP_C<i> of each low-floor chain file with its statistical error, and the NOMINAL
// result (deck file, 80-200 GeV) with its total systematic, for reference.
// NOT RE-TUNED for this axis: Bayes iterations (bNIterPP / bNIterPbPb), the closure, the systematics. The new axis
// moves the reported 80-200 GeV b yields by up to ~6% (10-30%, 0-10%), and 30-50% oscillates bin to bin at 50-100
// GeV (0.79, 0.67, 0.81, 0.65): read 60-80 GeV as indicative.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/lowPt/bJetRZ_lowFloor.pdf
// Usage, from src/calculateBJetsPerZ/:  root -l -b -q plotBJetRZ_lowFloor_PF.C
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBJetRZ_lowFloor_PF(){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString deck = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
  const TString chainBase = repo + "/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity";
  const int NV = 5; const char *vTag[NV] = {"_lowFloor", "_csvV2loose_lowFloor", "_csvV2medium_lowFloor", "_csvV2shapes_lowFloor", "_csvV2tight_lowFloor"};
  const char *vLab[NV] = {"nominal purity, low floor", "CSVv2 > 0.54", "CSVv2 > 0.84", "CSVv2 > 0.90", "CSVv2 > 0.96"};
  const int NC = 4; const char *cName[NC] = {"50-80%", "30-50%", "10-30%", "0-10%"}, *cTag[NC] = {"C4", "C3", "C2", "C1"};   // peripheral to central
  TFile *fD = TFile::Open(deck), *fV[NV];
  for(int v = 0; v < NV; v++){ fV[v] = TFile::Open(chainBase + vTag[v] + ".root"); if(!fV[v]){ printf("ERROR: %s%s.root\n", chainBase.Data(), vTag[v]); return; } }
  if(!fD){ printf("ERROR: deck file\n"); return; }

  const int NW = 6; const double edges[NW+1] = {60., 70., 80., 100., 120., 150., 200.};
  TH1D *hV[NC][NV], *hN[NC], *hNs[NC];
  printf("\nb-jet R_Z, low-floor unfolding, 60-70 70-80 80-100 100-120 120-150 150-200 GeV (stat. errors)\n");
  for(int c = 0; c < NC; c++){
    printf("  %s\n", cName[c]);
    hN[c] = new TH1D(Form("nom%d", c), "", NW, edges); hNs[c] = new TH1D(Form("nomSys%d", c), "", NW, edges);
    TH1 *r = (TH1*) fD->Get(Form("h_nom_b_PbPbOverPP_%s", cTag[c])), *rs = (TH1*) fD->Get(Form("h_statRel_b_PbPbOverPP_%s", cTag[c])), *ry = (TH1*) fD->Get(Form("h_sysRel_total_b_PbPbOverPP_%s", cTag[c]));
    for(int w = 0; w < NW; w++){
      const double x = 0.5*(edges[w] + edges[w+1]);
      if(edges[w] < 80. - 1e-6){ hN[c]->SetBinContent(w + 1, -1.); hNs[c]->SetBinContent(w + 1, -1.); continue; }   // the nominal reports from 80 GeV
      const int i = r->FindBin(x), v = r->GetBinContent(i);
      hN[c]->SetBinContent(w + 1, r->GetBinContent(i)); hN[c]->SetBinError(w + 1, r->GetBinContent(i)*rs->GetBinContent(i));
      hNs[c]->SetBinContent(w + 1, r->GetBinContent(i)); hNs[c]->SetBinError(w + 1, r->GetBinContent(i)*ry->GetBinContent(i));
      (void) v;
    }
    printf("    %-26s", "nominal (deck, 80-200)"); for(int w = 0; w < NW; w++) printf(edges[w] < 80. ? "     -        " : "  %.3f       ", hN[c]->GetBinContent(w + 1)); printf("\n");
    for(int v = 0; v < NV; v++){
      hV[c][v] = new TH1D(Form("v%d_%d", c, v), "", NW, edges);
      TH1 *h = (TH1*) fV[v]->Get(Form("r_b_PbPbOverPP_%s", cTag[c]));
      printf("    %-26s", vLab[v]);
      for(int w = 0; w < NW; w++){ const int i = h->FindBin(0.5*(edges[w] + edges[w+1]));
        hV[c][v]->SetBinContent(w + 1, h->GetBinContent(i)); hV[c][v]->SetBinError(w + 1, h->GetBinError(i));
        printf("  %.3f(%.3f)", h->GetBinContent(i), h->GetBinError(i)); }
      printf("\n");
    }
  }

  TCanvas *cv = new TCanvas("cv", "", 2000, 800);
  const double lm = 0.07, rm = 0.01, bm = 0.24, tm = 0.09;
  GridPads g = makeGridPads(cv, NC, 1, lm, rm, bm, tm);
  const char *hexV[NV] = {hexData, okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  const int markV[NV] = {markFilledCircle, markFilledSquare, markFilledDiamond, markFilledCircle, 34};
  TLegend *lg = nullptr;
  for(int c = 0; c < NC; c++){
    g.at(c, 0)->cd();
    TH1F *fr = gPad->DrawFrame(60., 0., 200., 1.2); g.styleFrame(fr, c, 0, 0.055);
    TBox *bx = new TBox(60., 0., 80., 1.2); bx->SetFillColorAlpha(kGray, 0.30); bx->SetLineWidth(0); bx->Draw();   // below the nominal reach
    TLine *u = new TLine(60., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    hNs[c]->SetFillColorAlpha(kGray + 1, 0.45); hNs[c]->SetLineWidth(0); hNs[c]->SetMarkerSize(0); hNs[c]->Draw("E2 SAME");
    TH1D *hNo = (TH1D*) hN[c]->Clone(Form("nomOpen%d", c)); styleH(hNo, hexData, 24, 3.6); hNo->SetLineWidth(3); hNo->SetMarkerSize(3.6);   // open circle: the nominal result, drawn last (larger, so it rings the low-floor nominal)
    for(int v = 0; v < NV; v++){ styleH(hV[c][v], hexV[v], markV[v], v == 0 ? 2.4 : 2.0); hV[c][v]->SetLineWidth(3); hV[c][v]->Draw("E1 X0 SAME"); }
    hNo->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
    g.text(c, 0, 0.09, cName[c], 0.065, 62);
    if(c == 0){
      cv->cd(); lg = makeLegend(0.07, 0.005, 0.99, 0.085, 0.036); lg->SetNColumns(6);
      lg->AddEntry(hNo, "nominal result (syst.)", "pe");
      for(int v = 0; v < NV; v++) lg->AddEntry(hV[c][v], vLab[v], "pe");
    }
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.045);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.115, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.022, 1. - tm, "b-jet #it{R}_{Z}");
  g.cmsLabel(cv, "Internal", "PbPb / pp (5.02 TeV),  low-floor unfolding (reco floor 50 GeV),  shaded: below the nominal 80 GeV", 1.1);
  const TString out = repo + "/figures/bPurity/PFJets_PbPb/csvV2/lowPt/bJetRZ_lowFloor.pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
