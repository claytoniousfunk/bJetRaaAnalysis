// PbPb b purity with the b template taken from ANOTHER centrality class: how
// much the centrality dependence of the b template's shape
// (plotBTemplateShape_vsCent_PbPb.C) moves the fitted purity.
//
// Data, light+c template and upper fit edge are those of class dataCls, exactly
// as the nominal fit (plotBPurity_caloJets_PbPb.C: 2 templates, bGS share at
// natural + 0.175, fit up to the light+c 0.98 quantile, purity converted to
// 0-5 GeV). Only the b template changes:
//   nominal    dataCls bFC and bGS shapes at dataCls's natural share + 0.175
//   swapShape  tplCls  bFC and bGS shapes at dataCls's share     (shape only)
//   swapAll    tplCls  bFC and bGS shapes at tplCls's own share  (whole b template)
// All three fit the same data, so their difference is not a statistical
// fluctuation of the data; the printed fit errors are not errors on it.
//
// Output: figures/bPurity/bPurity_bTemplateSwap_<data>data_<tpl>tpl_<coll>_PbPb.pdf
// Usage: root -l -b -q plotBPurity_bTemplateSwap_PbPb.C          0-10% data, 10-30% b template
//        root -l -b -q 'plotBPurity_bTemplateSwap_PbPb.C("", 0, 3)'   ... 50-80% b template
// Run from: src/plots/bPurity/

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "RooMsgService.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

const char *figDirSw = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity";
const double gsShiftSw = 0.175;   // as gsShiftNominal in plotBPurity_caloJets_PbPb.C

void plotBPurity_bTemplateSwap_PbPb(const char *coll = "", int dataCls = 0, int tplCls = 1)
{
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  setJetCollection(coll);
  if(dataCls < 0 || dataCls >= nCls || tplCls < 0 || tplCls >= nCls || dataCls == tplCls){
    printf("ERROR: need two different classes in 0..%d\n", nCls - 1); return;
  }
  gSystem->mkdir(figDirSw, kTRUE);
  TFile *fD = TFile::Open(dataPathPbPb);
  PHFiles ph;
  if(!fD || fD->IsZombie() || !openPH(ph)){ printf("ERROR: cannot open inputs\n"); return; }

  TH1D *hNom = new TH1D("hNom", "", NPt, ptEdges), *hShape = new TH1D("hShape", "", NPt, ptEdges), *hAll = new TH1D("hAll", "", NPt, ptEdges);
  for(TH1D *h : {hNom, hShape, hAll}) h->SetDirectory(nullptr);

  printf("\n%s data, b template from %s, %s\n", clsName[dataCls], clsName[tplCls], collLabel());
  printf("%-9s %6s %5s | %-15s %-15s %-15s | %8s %8s | %s\n", "jet pT", "data N", "fitHi",
         "nominal", "swapShape", "swapAll", "dShape", "dAll", "chi2/ndf nom / shape / all");
  for(int i = 0; i < NPt; i++){
    const double lo = ptEdges[i], hi = ptEdges[i+1];
    if(lo < ptReportMin - 1e-6) continue;   // underflow windows: not reported
    TH1D *d05 = dataWin(fD, dataCls, lo, hi);
    if(!d05) return;
    if(!fittable(d05)){ printf("%3.0f-%-5.0f not fitted: %.0f data entries\n", lo, hi, d05->Integral()); continue; }
    Tpl tD = buildTemplatesPbPb(ph, dataCls, lo, hi);
    Tpl tT = buildTemplatesPbPb(ph, tplCls, lo, hi);
    const double hiFit = lightTailEdge(tD);
    const double gsD = TMath::Min(1., tD.fGSnat + gsShiftSw), gsT = TMath::Min(1., tT.fGSnat + gsShiftSw);
    TH1D *bNom = bWithGS(tD, gsD), *bShape = bWithGS(tT, gsD), *bAll = bWithGS(tT, gsT);

    FitRes rN = doFit(d05, {bNom, tD.lc}, fitLo, hiFit), rS = doFit(d05, {bShape, tD.lc}, fitLo, hiFit), rA = doFit(d05, {bAll, tD.lc}, fitLo, hiFit);
    double eN, eS, eA;
    const double pN = purityFull(rN, {bNom, tD.lc}, 1, d05, fitLo, hiFit, &eN);
    const double pS = purityFull(rS, {bShape, tD.lc}, 1, d05, fitLo, hiFit, &eS);
    const double pA = purityFull(rA, {bAll, tD.lc}, 1, d05, fitLo, hiFit, &eA);
    hNom->SetBinContent(i+1, pN); hNom->SetBinError(i+1, eN);
    hShape->SetBinContent(i+1, pS); hShape->SetBinError(i+1, eS);
    hAll->SetBinContent(i+1, pA); hAll->SetBinError(i+1, eA);
    printf("%3.0f-%-5.0f %6.0f %5.1f | %.3f +- %.3f   %.3f +- %.3f   %.3f +- %.3f   | %+8.3f %+8.3f | %.0f/%d  %.0f/%d  %.0f/%d\n",
           lo, hi, d05->Integral(), hiFit, pN, eN, pS, eS, pA, eA, pS - pN, pA - pN,
           rN.chi2, rN.ndf, rS.chi2, rS.ndf, rA.chi2, rA.ndf);
    delete bNom; delete bShape; delete bAll; delete d05;
  }

  // ---- purity vs jet pT, swapped / nominal underneath ----
  TCanvas *cv = new TCanvas("cvSw", "", 700, 800);
  TPad *pT = nullptr, *pB = nullptr;
  splitPads(pT, pB);
  pT->cd();
  TH1D *fr = new TH1D("frSw", "", 1, ptReportMin, ptEdges[NPt]); fr->SetStats(0);
  fr->SetMinimum(0.); fr->SetMaximum(1.2);
  fr->GetXaxis()->SetLabelSize(0);
  fr->GetYaxis()->SetTitle("b purity, 0 < p_{T}^{rel} < 5 GeV"); fr->GetYaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleOffset(1.4);
  fr->Draw("axis");
  styleH(hNom, hexData, markFilledCircle, 1.1);
  styleH(hShape, "#D55E00", markOpenSquare, 1.2);
  styleH(hAll, "#0072B2", markOpenDiamond, 1.5);
  hNom->Draw("E1 X0 same"); hShape->Draw("E1 X0 same"); hAll->Draw("E1 X0 same");
  TLegend *leg = makeLegend(0.20, 0.66, 0.92, 0.84, 0.036);
  leg->AddEntry(hNom, Form("nominal: %s b template", clsName[dataCls]), "pe");
  leg->AddEntry(hShape, Form("%s b shapes, %s g#rightarrowb#bar{b} share", clsName[tplCls], clsName[dataCls]), "pe");
  leg->AddEntry(hAll, Form("%s b template (own g#rightarrowb#bar{b} share)", clsName[tplCls]), "pe");
  leg->Draw();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040);
  t.DrawLatex(0.20, 0.88, Form("PbPb %s data, %s, light+c of %s", clsName[dataCls], collLabel(), clsName[dataCls]));

  pB->cd();
  TH1D *rS = makeRatio(hShape, hNom, "rSw_shape", RatioErr::kNumerator), *rA = makeRatio(hAll, hNom, "rSw_all", RatioErr::kNumerator);
  for(TH1D *r : {rS, rA}) for(int b = 1; b <= r->GetNbinsX(); b++) r->SetBinError(b, 0.);   // same data: fit errors do not apply
  styleH(rS, "#D55E00", markOpenSquare, 1.2); styleH(rA, "#0072B2", markOpenDiamond, 1.5);
  styleRatioAxes(rS, "reco jet p_{T} [GeV]", "swapped / nominal");
  rS->GetXaxis()->SetRangeUser(ptReportMin, ptEdges[NPt] - 1e-6);
  rS->SetMinimum(0.8); rS->SetMaximum(1.3);
  rS->Draw("P");
  unityLine(ptReportMin, ptEdges[NPt])->Draw();
  rS->Draw("P same"); rA->Draw("P same");

  savePdfTight(cv, Form("%s/bPurity_bTemplateSwap_%sdata_%stpl_%s_PbPb.pdf", figDirSw, clsTag[dataCls], clsTag[tplCls], collTag()));
}
