// b-jet R_Z (PbPb / pp b jets per Z) with the CSVv2-cut b purities at every working point, per class,
// against the nominal (2026-10-26, user: "show me bJet RZ for each working point").
//
// No bJetsPerZSys file exists for the CSVv2 variants (plotBJetRZ_compareVariants_PF.C needs one), so the
// variant R_Z is built from the chain outputs, exactly: the purity multiplies the b spectrum and nothing
// else, so per class
//   R_Z(b)^CSVv2 = R_Z(b)^nominal x [b_PbPb(CSVv2) / b_PbPb(nom)] / [b_pp(CSVv2) / b_pp(nom)]
//   R_Z(b)^nominal  h_nom_b_PbPbOverPP_C<i> of the nominal deck-chain file
//   b(...)          bJetsPerZ_<sys> of bJetChain_PFJets_PbPb_dedicatedPurity[_csvV2<wp>].root
//                   (BJET_PURITY_VARIANT=csvV2_<wp>; see studyCSVv2BJetFraction_PF.C for the run order)
// Drawn: the nominal with its total systematic (box) and normalisation uncertainty (dashed box at 1), the four
// working points with statistical errors (the nominal's, with the b spectra's own statistical parts swapped
// for the CSVv2 ones), and the nominal inclusive R_Z = R_Z(b) / [R_Z(b) / R_Z(incl)] for reference.
// CSVv2 purities assume the data / MC b-tag efficiency is 1; it cancels in R_Z to the extent it is the same
// in pp and PbPb.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/bJetRZ_allWPs.pdf
// Usage, from src/calculateBJetsPerZ/:  root -l -b -q plotBJetRZ_CSVv2WPs_PF.C
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBJetRZ_CSVv2WPs_PF(){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString deck = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
  const TString chainBase = repo + "/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity";
  const int NWP = 4; const char *wp[NWP] = {"loose", "medium", "shapes", "tight"}; const double cut[NWP] = {0.54, 0.84, 0.90, 0.96};
  const int NC = 4; const char *cName[NC] = {"50-80%", "30-50%", "10-30%", "0-10%"}, *cTag[NC] = {"C4", "C3", "C2", "C1"};   // peripheral to central
  TFile *fD = TFile::Open(deck), *fN = TFile::Open(chainBase + ".root"), *fC[NWP];
  for(int p = 0; p < NWP; p++) fC[p] = TFile::Open(chainBase + Form("_csvV2%s.root", wp[p]));
  if(!fD || !fN){ printf("ERROR: inputs\n"); return; }
  for(int p = 0; p < NWP; p++) if(!fC[p]){ printf("ERROR: chain output for csvV2_%s\n", wp[p]); return; }
  TH1 *ppN = (TH1*) fN->Get("bJetsPerZ_pp"), *ppC[NWP];
  for(int p = 0; p < NWP; p++) ppC[p] = (TH1*) fC[p]->Get("bJetsPerZ_pp");

  const int NW = 4; const double edges[NW+1] = {80., 100., 120., 150., 200.};   // the reported range
  auto relE = [](TH1 *h, int i){ return h->GetBinContent(i) > 0. ? h->GetBinError(i)/h->GetBinContent(i) : 0.; };
  TH1D *hN[NC], *hNs[NC], *hI[NC], *hC[NC][NWP]; double normRel[NC];
  printf("\nb-jet R_Z, 80-100 100-120 120-150 150-200 GeV (stat. errors; nominal also total syst.)\n");
  for(int c = 0; c < NC; c++){
    auto bk = [&](const char *n){ TH1D *h = new TH1D(Form("%s_%d", n, c), "", NW, edges); h->SetDirectory(nullptr); return h; };
    hN[c] = bk("nom"); hNs[c] = bk("nomSys"); hI[c] = bk("incl");
    TH1 *r = (TH1*) fD->Get(Form("h_nom_b_PbPbOverPP_%s", cTag[c])), *rs = (TH1*) fD->Get(Form("h_statRel_b_PbPbOverPP_%s", cTag[c])), *ry = (TH1*) fD->Get(Form("h_sysRel_total_b_PbPbOverPP_%s", cTag[c]));
    TH1 *rn = (TH1*) fD->Get(Form("h_normRel_total_b_PbPbOverPP_%s", cTag[c])), *dr = (TH1*) fD->Get(Form("h_nom_bOverIncl_PbPbOverPP_%s", cTag[c]));
    TH1 *bN = (TH1*) fN->Get(Form("bJetsPerZ_%s", cTag[c]));
    if(!r || !rs || !ry || !rn || !dr || !bN){ printf("ERROR: %s histograms\n", cTag[c]); return; }
    normRel[c] = rn->GetBinContent(rn->FindBin(90.));
    printf("  %s\n    nominal  ", cName[c]);
    for(int w = 0; w < NW; w++){
      const double x = 0.5*(edges[w] + edges[w+1]); const int i = r->FindBin(x);
      const double v = r->GetBinContent(i), d = dr->GetBinContent(dr->FindBin(x));
      hN[c]->SetBinContent(w + 1, v); hN[c]->SetBinError(w + 1, v*rs->GetBinContent(i));
      hNs[c]->SetBinContent(w + 1, v); hNs[c]->SetBinError(w + 1, v*ry->GetBinContent(i));
      hI[c]->SetBinContent(w + 1, d > 0. ? v/d : 0.); hI[c]->SetBinError(w + 1, 0.);
      printf("  %.3f +- %.3f +- %.3f", v, v*rs->GetBinContent(i), v*ry->GetBinContent(i));
    }
    printf("\n");
    for(int p = 0; p < NWP; p++){
      hC[c][p] = bk(Form("csv%d", p));
      TH1 *bC = (TH1*) fC[p]->Get(Form("bJetsPerZ_%s", cTag[c]));
      printf("    >%.2f    ", cut[p]);
      for(int w = 0; w < NW; w++){
        const double x = 0.5*(edges[w] + edges[w+1]); const int i = r->FindBin(x), ib = bN->FindBin(x);
        const double k = (bC->GetBinContent(ib)/bN->GetBinContent(ib))/(ppC[p]->GetBinContent(ib)/ppN->GetBinContent(ib));
        const double s0 = rs->GetBinContent(i);
        const double s2 = s0*s0 - pow(relE(bN, ib), 2) - pow(relE(ppN, ib), 2) + pow(relE(bC, ib), 2) + pow(relE(ppC[p], ib), 2);
        const double v = hN[c]->GetBinContent(w + 1)*k;
        hC[c][p]->SetBinContent(w + 1, v); hC[c][p]->SetBinError(w + 1, v*sqrt(TMath::Max(s0*s0, s2)));
        printf("  %.3f +- %.3f (x%.2f)", v, hC[c][p]->GetBinError(w + 1), k);
      }
      printf("\n");
    }
  }

  TCanvas *cv = new TCanvas("cv", "", 2000, 800);
  const double lm = 0.07, rm = 0.01, bm = 0.24, tm = 0.09;
  GridPads g = makeGridPads(cv, NC, 1, lm, rm, bm, tm);
  const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  const int markWP[NWP] = {markFilledSquare, markFilledDiamond, markFilledCircle, 34};
  TLegend *lg = nullptr;
  for(int c = 0; c < NC; c++){
    g.at(c, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., 1.2); g.styleFrame(fr, c, 0, 0.055);
    TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    TBox *nb = new TBox(82., 1. - normRel[c], 87., 1. + normRel[c]); nb->SetFillStyle(0); nb->SetLineStyle(2); nb->SetLineWidth(2); nb->SetLineColor(kGray + 2); nb->Draw("l");
    hNs[c]->SetFillColorAlpha(kGray + 1, 0.45); hNs[c]->SetLineWidth(0); hNs[c]->SetMarkerSize(0); hNs[c]->Draw("E2 SAME");
    styleLine(hI[c], "#8C8C8C", 4); hI[c]->SetLineStyle(7); hI[c]->Draw("HIST SAME");
    styleH(hN[c], hexData, markFilledCircle, 2.4); hN[c]->SetLineWidth(3); hN[c]->Draw("E1 X0 SAME");
    for(int p = 0; p < NWP; p++){ styleH(hC[c][p], hexWP[p], markWP[p], 2.2); hC[c][p]->SetLineWidth(3); hC[c][p]->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
    g.text(c, 0, 0.09, cName[c], 0.065, 62);
    if(c == 0){
      cv->cd(); lg = makeLegend(0.07, 0.005, 0.99, 0.085, 0.040); lg->SetNColumns(6);
      lg->AddEntry(hN[c], "b, nominal (syst.)", "pe");
      for(int p = 0; p < NWP; p++) lg->AddEntry(hC[c][p], Form("b, CSVv2 > %.2f", cut[p]), "pe");
      lg->AddEntry(hI[c], "inclusive, nominal", "l");
    }
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.045);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.115, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.022, 1. - tm, "#it{R}_{Z}");
  g.cmsLabel(cv, "Internal", "PbPb / pp (5.02 TeV),  CSVv2 purities with #varepsilon_{b}^{MC}", 1.2);
  const TString out = repo + "/figures/bPurity/PFJets_PbPb/csvV2/bJetRZ_allWPs.pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
