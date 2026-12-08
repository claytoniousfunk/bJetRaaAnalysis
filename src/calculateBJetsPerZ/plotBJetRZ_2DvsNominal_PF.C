// b-jet R_Z (PbPb / pp b jets per Z) with the purity from the 2D muon ptRel x CSVv2 fit against the nominal
// (CSVv2 > 0.54 cut + tagged-jet ptRel fit), PF MBcaloMatched, Bayes (2026-11-12, user: "with the 2d fit, run the
// whole chain and compare the RZb nominal vs 2d"). Copy of plotBJetRZ_compareVariants_PF.C in the layout of the
// 2026-11-12 deck figures: 1x4 shared-border row peripheral (left) to central (right), R_Z(b) on top, 2D / nominal
// below.
// Inputs: bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly<tag>_noRecoFloor_normSep_noStitch.root for
//   the nominal (_csvV2loose) and the 2D variant (_csvV2loose_2DHF: chain rerun with the 2D purity, results file by
//   makePurityVariantSysFile_PF.C, systematics BORROWED from the nominal, so only the nominal's band is drawn).
// Drawn: nominal stat. bars and total-systematic boxes, 2D stat. bars; the ratio has no error bars (same jets).
// The double ratio R_Z(b) / R_Z(incl) moves by the same factor (the inclusive is unchanged); printed, and drawn
// with the 8th argument "bOverIncl" (2026-11-12, user: "also show me the updated RZb/RZincl with the 2d fit"),
// the nominal's double-ratio systematic band.
// Figure: figures/fullChain_PF_MBcaloMatched/14_fileTag/bJetRZ<varTag>_vs<nomTag>.pdf,
//         doubleRatio<varTag>_vs<nomTag>.pdf for "bOverIncl"
// Usage, from src/calculateBJetsPerZ/:  root -l -b -q 'plotBJetRZ_2DvsNominal_PF.C'
//   double ratio:  root -l -b -q 'plotBJetRZ_2DvsNominal_PF.C("_csvV2loose_2DHF","_csvV2loose","2D fit","CSVv2 > 0.54 (syst.)",80.,200.,"bOverIncl")'
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBJetRZ_2DvsNominal_PF(TString varTag = "_csvV2loose_2DHF", TString nomTag = "_csvV2loose", TString varLeg = "2D fit", TString nomLeg = "CSVv2 > 0.54 (syst.)",
                               double ptLo = 80., double ptHi = 200., TString q = "b"){
  if(q != "b" && q != "bOverIncl"){ printf("ERROR: quantity b or bOverIncl\n"); return; }
  const bool dr = q == "bOverIncl";
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  auto path = [&](const TString &t){ return repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly" + t + "_noRecoFloor_normSep_noStitch.root"; };
  TFile *fN = TFile::Open(path(nomTag)), *fV = TFile::Open(path(varTag));
  if(!fN || !fV){ printf("ERROR: inputs %s / %s\n", path(nomTag).Data(), path(varTag).Data()); return; }
  const int NCOL = 4; const char *colName[NCOL] = {"50-80%", "30-50%", "10-30%", "0-10%"}; const int colC[NCOL] = {4, 3, 2, 1};
  TH1D *hN[NCOL], *hV[NCOL], *hR[NCOL], *ySys[NCOL];
  printf("\n%s at", dr ? "R_Z(b) / R_Z(incl)" : "R_Z(b)");
  for(double x : {90., 110., 135., 175.}) printf("   %s GeV        ", x < 100 ? "80-100" : x < 120 ? "100-120" : x < 150 ? "120-150" : "150-200"); printf("\n");
  for(int i = 0; i < NCOL; i++){
    const int c = colC[i];
    TH1D *n = (TH1D*) fN->Get(Form("h_nom_%s_PbPbOverPP_C%d", q.Data(), c)), *v = (TH1D*) fV->Get(Form("h_nom_%s_PbPbOverPP_C%d", q.Data(), c));
    TH1D *sn = (TH1D*) fN->Get(Form("h_statRel_%s_PbPbOverPP_C%d", q.Data(), c)), *sv = (TH1D*) fV->Get(Form("h_statRel_%s_PbPbOverPP_C%d", q.Data(), c));
    TH1D *yn = (TH1D*) fN->Get(Form("h_sysRel_total_%s_PbPbOverPP_C%d", q.Data(), c));
    TH1D *dn = (TH1D*) fN->Get(Form("h_nom_bOverIncl_PbPbOverPP_C%d", c)), *dv = (TH1D*) fV->Get(Form("h_nom_bOverIncl_PbPbOverPP_C%d", c));
    if(!n || !v || !sn || !sv || !yn || !dn || !dv){ printf("ERROR: C%d histograms missing\n", c); return; }
    hN[i] = (TH1D*) n->Clone(Form("hN%d", c)); hV[i] = (TH1D*) v->Clone(Form("hV%d", c)); ySys[i] = yn;
    hR[i] = (TH1D*) v->Clone(Form("hR%d", c));
    for(TH1D *h : {hN[i], hV[i], hR[i]}) h->SetDirectory(nullptr);
    printf("%-7s", colName[i]);
    for(int b = 1; b <= hN[i]->GetNbinsX(); b++){
      const double lo = hN[i]->GetBinLowEdge(b), hi = hN[i]->GetXaxis()->GetBinUpEdge(b);
      const bool in = lo > ptLo - 1e-6 && hi < ptHi + 1e-6 && n->GetBinContent(b) > 0.;
      if(!in){ for(TH1D *h : {hN[i], hV[i], hR[i]}){ h->SetBinContent(b, -9.); h->SetBinError(b, 0.); } continue; }
      hN[i]->SetBinError(b, n->GetBinContent(b)*sn->GetBinContent(b)); hV[i]->SetBinError(b, v->GetBinContent(b)*sv->GetBinContent(b));
      hR[i]->SetBinContent(b, v->GetBinContent(b)/n->GetBinContent(b)); hR[i]->SetBinError(b, 0.);
      printf("  %.3f -> %.3f (x%.3f)", n->GetBinContent(b), v->GetBinContent(b), v->GetBinContent(b)/n->GetBinContent(b));
    }
    printf("\n       double ratio:");
    for(int b = 1; b <= dn->GetNbinsX(); b++){ const double lo = dn->GetBinLowEdge(b), hi = dn->GetXaxis()->GetBinUpEdge(b);
      if(lo > ptLo - 1e-6 && hi < ptHi + 1e-6 && dn->GetBinContent(b) > 0.) printf("  %.2f -> %.2f", dn->GetBinContent(b), dv->GetBinContent(b)); }
    printf("\n       stat. nominal / 2D (%%):");
    for(int b = 1; b <= n->GetNbinsX(); b++){ const double lo = n->GetBinLowEdge(b), hi = n->GetXaxis()->GetBinUpEdge(b);
      if(lo > ptLo - 1e-6 && hi < ptHi + 1e-6 && n->GetBinContent(b) > 0.) printf("  %.1f / %.1f", 100.*sn->GetBinContent(b), 100.*sv->GetBinContent(b)); }
    printf("\n");
  }

  const double yLo = 0., yHi = dr ? 2.8 : 1.4, rLo = 0.5, rHi = 1.5;
  TCanvas *cv = new TCanvas("cvRZ2D" + q, "", 2000, 1000);
  GridPads g = makeGridPads(cv, NCOL, 2, 0.06, 0.01, 0.12, 0.075);
  const double split = g.bm + 0.33*(1. - g.bm - g.tm);
  for(int i = 0; i < NCOL; i++){
    TPad *t = g.at(i, 0), *b = g.at(i, 1); double x1, y1, x2, y2;
    t->GetPadPar(x1, y1, x2, y2); t->SetPad(x1, split, x2, y2); t->SetTopMargin(g.tm/(1. - split));
    b->GetPadPar(x1, y1, x2, y2); b->SetPad(x1, 0., x2, split); b->SetBottomMargin(g.bm/split);
  }
  const double fs = 0.055;
  for(int i = 0; i < NCOL; i++){
    g.at(i, 0)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, i, 0, fs);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(i == 0 ? 34 : 0); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    fr->GetXaxis()->SetNdivisions(505);
    TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->SetLineWidth(2); one->Draw();
    for(int b = 1; b <= hN[i]->GetNbinsX(); b++){
      const double y = hN[i]->GetBinContent(b); if(y <= 0.) continue;
      const double e = y*ySys[i]->GetBinContent(b);
      TBox *bx = new TBox(hN[i]->GetBinLowEdge(b), y - e, hN[i]->GetXaxis()->GetBinUpEdge(b), y + e);
      bx->SetFillColorAlpha(kGray + 1, 0.45); bx->SetLineWidth(0); bx->Draw();
    }
    styleH(hV[i], okabeHex[5], markFilledSquare, 2.4); hV[i]->SetLineWidth(3); hV[i]->Draw("E1 X0 SAME");
    styleH(hN[i], hexData, markOpenCircle, 3.0); hN[i]->SetLineWidth(3); hN[i]->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
    g.text(i, 0, 0.10, colName[i], 0.065, 62);
    if(i == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin(), fT = 1. - gPad->GetTopMargin();
      TLegend *lg = new TLegend(fL + 0.04*fW, 0.04, fL + fW, 0.22);   // the empty bottom of the 50-80% panel (R_Z < 0.4; double ratio < 0.7)
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(30);
      lg->AddEntry(hN[i], nomLeg, "pe"); lg->AddEntry(hV[i], varLeg, "pe"); lg->Draw();
    }
    g.at(i, 1)->cd();
    TH1F *fb = gPad->DrawFrame(ptLo, rLo, ptHi, rHi); g.styleFrame(fb, i, 1, fs);
    fb->GetXaxis()->SetLabelFont(43); fb->GetXaxis()->SetLabelSize(34); fb->GetXaxis()->SetNdivisions(505);
    fb->GetYaxis()->SetLabelFont(43); fb->GetYaxis()->SetLabelSize(i == 0 ? 34 : 0);
    fb->GetYaxis()->SetNdivisions(504); fb->GetXaxis()->SetTickLength(0.03*0.67/0.33);
    TLine *u = new TLine(ptLo, 1., ptHi, 1.); u->SetLineStyle(2); u->SetLineColor(kGray + 2); u->SetLineWidth(2); u->Draw();
    styleH(hR[i], okabeHex[5], markFilledSquare, 2.4); hR[i]->Draw("P X0 SAME");
    for(int b = 1; b <= hR[i]->GetNbinsX(); b++){ const double r = hR[i]->GetBinContent(b);
      if(r > 0. && (r < rLo || r > rHi)) printf("NOTE: %s %.0f-%.0f GeV ratio %.2f off scale (not drawn)\n", colName[i], hR[i]->GetBinLowEdge(b), hR[i]->GetXaxis()->GetBinUpEdge(b), r); }
    gPad->RedrawAxis();
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.018, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90);
    t.DrawLatex(0.018, split + 0.5*(1. - g.tm - split), dr ? "#it{R}_{Z}(#it{b}) / #it{R}_{Z}(incl.)" : "#it{b}-jet #it{R}_{Z}");
    t.SetTextSize(0.030); t.DrawLatex(0.018, g.bm + 0.5*(split - g.bm), Form("%s / nominal", varLeg.Data())); }
  g.cmsLabel(cv, "Internal", "PbPb / pp (5.02 TeV)", 1.0);
  const TString out = repo + "/figures/fullChain_PF_MBcaloMatched/14_fileTag/" + (dr ? "doubleRatio" : "bJetRZ") + varTag + "_vs" + nomTag + ".pdf";
  savePdfTight(cv, out);
}
