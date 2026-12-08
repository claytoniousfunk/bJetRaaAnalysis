// Systematic on the pp CALO-jet b purity from the ptRel fit range.
//
// The nominal upper fit edge is where the light+c template dies out
// (lightTailEdge(), caloJetBPurityFitCore.h: its 0.98 quantile, from the nominal
// templates), as in PbPb. Since 2026-10-08 (user) the systematic varies that
// UPPER edge by -/+ 0.5 GeV (capped at 5 GeV; nominal edges sit on 0.5 GeV steps,
// so the variants stay on bin edges), lower edge fixed at 0, and is the largest
// |relative deviation| from nominal in each jet-pT window. The lower-edge
// variation (0 .. 0.3 GeV; PF: 0 vs 0.25) is no longer a source.
//
// Every purity is converted to all jets in 0-5 GeV (purityFull), so moving an
// edge changes only the fit, not which jets the purity refers to.
//
// Other settings nominal: bGS share + 0.175, c-multiplier 1.0. Fit, templates
// and inputs: headers/functions/caloJetBPurityFit_pp.h.
//
// Output: rootFiles/systematics/bPuritySys_fitRange_caloJets_pp.root
//   h_bPurity_nominal          purity, nominal edges, fit (stat) error
//   h_bPurity_fitHiDown/Up     purity with the upper edge -/+ 0.5 GeV
//   h_fitHi                    the nominal upper fit edge in each window [GeV]
//   h_sysRel_fitRange          max |relative deviation|   <- the systematic
//   h_sysAbs_fitRange          the same in absolute purity
//   h_devRel_fitHiDown/Up      signed relative deviations
// and figures/systematics/fitRange_caloJets_pp.pdf
//
// Usage: root -l -b -q systematics_fitRange_caloJets_pp.C
// Run from: src/systematics/

#include "TCanvas.h"
#include "TLatex.h"
#include "TSystem.h"
#include "TColor.h"
#include "TGaxis.h"
#include "TStyle.h"
#include "RooMsgService.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/ratioPanel.h"
#include "../../headers/functions/caloJetBPurityFit_pp.h"

const int NVar = 3;
const double fitHiShift[NVar] = {0., -0.5, +0.5};   // [0] = nominal; edges stay on bin boundaries
const char  *varTag[NVar]     = {"nominal", "fitHiDown", "fitHiUp"};
double gsShiftNominal = 0.175;   // set from bGSShiftNominal() after setJetCollection

// Systematics are evaluated in every window, underflow (50-80 GeV) included,
// since the unfolding needs them there too; windows without enough data (see
// fittable() in the header) are skipped and left empty.
const int NPtSys = NPt;

const char *outRoot = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bPuritySys_fitRange_caloJets_pp.root";
const char *outFig  = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/systematics/fitRange_caloJets_pp.pdf";

TH1D* bookPt(const char *name, const char *title)
{
  TH1D *h = new TH1D(name, title, NPtSys, ptEdges); h->SetDirectory(nullptr); return h;
}
TString tag(double v){ TString s = Form("%.1f", v); s.ReplaceAll(".", "p"); return s; }

// coll: jet collection (jetCollectionInputs.h; "" = BJET_JETCOLL env or caloJets);
// outputs carry collTag() in place of caloJets
void systematics_fitRange_caloJets_pp(const char *coll = "")
{
  setJetCollection(coll);
  gsShiftNominal = bGSShiftNominal();
  static const TString outRoot0 = outRoot, outFig0 = outFig;
  static TString outRootC, outFigC;
  outRootC = outRoot0; outRootC.ReplaceAll("caloJets", collTag()); outRootC.ReplaceAll(".root", TString(purVar()) + ".root"); outRoot = outRootC.Data();
  outFigC  = outFig0;  outFigC.ReplaceAll("caloJets", collTag()); outFigC.ReplaceAll(".pdf", TString(purVar()) + ".pdf");  outFig  = outFigC.Data();
  if(!dataPath[0] || !mcPath[0]){ printf("ERROR: the %s collection has no pp data / template scan\n", collTag()); return; }
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  gSystem->mkdir(gSystem->DirName(outRoot), kTRUE);
  gSystem->mkdir(gSystem->DirName(outFig), kTRUE);

  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  if(!fD || fD->IsZombie() || !fM || fM->IsZombie()){ printf("ERROR: cannot open inputs\n"); return; }

  TH1D *hVar[NVar];
  for(int k = 0; k < NVar; k++)
    hVar[k] = bookPt(Form("h_bPurity_%s", varTag[k]), Form("b purity, fit 0 GeV to the light+c edge %+.1f GeV;#it{p}_{T}^{jet} [GeV];b purity", fitHiShift[k]));
  TH1D *hNom = hVar[0];

  TH1D *hRel  = bookPt("h_sysRel_fitRange",  "fit-range systematic (max |relative deviation|, upper edge -/+ 0.5 GeV);#it{p}_{T}^{jet} [GeV];relative uncertainty");
  TH1D *hAbs  = bookPt("h_sysAbs_fitRange",  "fit-range systematic (absolute);#it{p}_{T}^{jet} [GeV];absolute uncertainty");
  TH1D *hDev[NVar] = {nullptr};
  for(int k = 1; k < NVar; k++) hDev[k] = bookPt(Form("h_devRel_%s", varTag[k]), Form("relative deviation, upper edge %+.1f GeV;#it{p}_{T}^{jet} [GeV];(var - nom)/nom", fitHiShift[k]));
  TH1D *hEdge = bookPt("h_fitHi", Form("upper fit edge (light+c %.2f quantile);#it{p}_{T}^{jet} [GeV];#it{p}_{T}^{rel} [GeV]", lcTailQuantileNominal));

  printf("\n%-9s  fitHi", "jet pT");
  for(int k = 0; k < NVar; k++) printf("  hi%+.1f ", fitHiShift[k]);
  printf("   sysRel\n");

  for(int i = 0; i < NPtSys; i++){
    double lo = ptEdges[i], hi = ptEdges[i+1];
    TH1D *d05 = range05(projWin(fD, hName, lo, hi), Form("d05_%d", i));
    if(!fittable(d05)){ printf("%3.0f-%-5.0f  not fitted: %.0f data entries\n", lo, hi, d05->Integral()); continue; }
    Tpl t = buildTemplates(fM, lo, hi);
    const double hiN = lightTailEdge(t);
    hEdge->SetBinContent(i+1, hiN);
    TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + gsShiftNominal));
    for(int k = 0; k < NVar; k++){
      const double hiK = TMath::Min(fitHi, hiN + fitHiShift[k]);
      double e, p = purityNominal(d05, b, t, fitLo, hiK, &e);
      hVar[k]->SetBinContent(i+1, p); hVar[k]->SetBinError(i+1, e);
    }
    double nom = hNom->GetBinContent(i+1), maxDev = 0.;
    for(int k = 1; k < NVar; k++){
      const double d = (hVar[k]->GetBinContent(i+1) - nom)/nom;
      hDev[k]->SetBinContent(i+1, d); maxDev = TMath::Max(maxDev, fabs(d));
    }
    hRel->SetBinContent(i+1, maxDev);
    hAbs->SetBinContent(i+1, maxDev*nom);

    printf("%3.0f-%-5.0f  %4.1f ", lo, hi, hiN);
    for(int k = 0; k < NVar; k++) printf("  %.4f ", hVar[k]->GetBinContent(i+1));
    printf("   %5.2f%%\n", 100*maxDev);
  }

  TFile *fo = TFile::Open(outRoot, "recreate");
  hNom->Write("h_bPurity_nominal");
  for(int k = 1; k < NVar; k++){ hVar[k]->Write(); hDev[k]->Write(); }
  hEdge->Write(); hRel->Write(); hAbs->Write();
  TNamed info("info", Form("pp %s, 2-template ptRel fit from 0 GeV, nominal upper edge at the light+c %.2f quantile, purity over 0-%.0f GeV, "
                            "bGS share + %.3f, c-multiplier 1.0. Systematic: upper edge -/+ 0.5 GeV (capped at %.0f), max |relative deviation|. "
                            "data: %s  MC: %s", collLabel(), lcTailQuantileNominal, fitHi, gsShiftNominal, fitHi,
                            gSystem->BaseName(dataPath), gSystem->BaseName(mcPath)));
  info.Write();
  fo->Close();
  printf("\nwritten %s\n", outRoot);

  // ---- figure ---------------------------------------------------------------
  TCanvas *c = new TCanvas("c", "", 700, 800);
  TPad *pTop, *pBot; splitPads(pTop, pBot);
  pTop->cd();
  TH1D *fr = (TH1D*) hNom->Clone("frame"); fr->Reset(); fr->SetTitle("");
  fr->SetMinimum(0.2); fr->SetMaximum(0.75);
  fr->GetXaxis()->SetLabelSize(0);
  fr->GetYaxis()->SetTitle("b-jet purity"); fr->GetYaxis()->SetTitleSize(0.055);
  fr->GetYaxis()->SetTitleOffset(1.35); fr->GetYaxis()->SetLabelSize(0.045);
  fr->Draw("AXIS");
  drawUnderflowBand(fr->GetMinimum(), fr->GetMaximum(), 0.25);
  TH1D *hN = (TH1D*) hNom->Clone("hN"), *hL1 = (TH1D*) hVar[1]->Clone("hL1"), *hL3 = (TH1D*) hVar[2]->Clone("hL3");
  styleH(hN,  "#000000", markFilledCircle, 1.2);
  styleH(hL1, "#CC79A7", markCross,        1.4);
  styleH(hL3, "#0072B2", markOpenSquare,   1.2);
  for(int i = 1; i <= NPtSys; i++){ hL1->SetBinError(i, 0); hL3->SetBinError(i, 0); }
  hL1->Draw("P same"); hL3->Draw("P same"); hN->Draw("E1 same");
  TLegend *leg = makeLegend(0.53, 0.68, 0.95, 0.88, 0.036);
  leg->AddEntry(hN,  "nominal upper edge", "lp");
  leg->AddEntry(hL1, "upper edge #minus0.5 GeV", "p");
  leg->AddEntry(hL3, "upper edge +0.5 GeV", "p");
  leg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.046);
  la.DrawLatex(0.21, 0.84, Form("pp 5.02 TeV, %s", collLabel()));
  la.SetTextSize(0.038);
  la.DrawLatex(0.21, 0.78, "2-template #it{p}_{T}^{rel} fit");
  la.DrawLatex(0.21, 0.72, Form("upper edge: light+c %.0f%% quantile", 100*lcTailQuantileNominal));

  pBot->cd();
  TH1D *r1 = (TH1D*) hDev[1]->Clone("r1"), *rL = (TH1D*) hDev[2]->Clone("rL"), *rS = (TH1D*) hRel->Clone("rS");
  // deviations carry no error of their own; ROOT would otherwise draw sqrt(N)
  for(TH1D *h : {r1, rL, rS}){ h->Scale(100.); for(int i = 0; i <= h->GetNbinsX()+1; i++) h->SetBinError(i, 0.); }
  for(TH1D *h : {r1, rL}) blankUnfitted(h, hNom);
  styleH(r1, "#CC79A7", markCross, 1.4); styleH(rL, "#0072B2", markOpenSquare, 1.2);
  styleLine(rS, "#000000", 2);
  TH1D *rF = (TH1D*) rS->Clone("rF"); rF->Reset();
  double m = 1.3*TMath::Max(rS->GetMaximum(), 1.0);
  rF->SetMinimum(-m); rF->SetMaximum(1.8*m);   // headroom for the legend row
  styleRatioAxes(rF, "#it{p}_{T}^{jet} [GeV]", "#Delta / nom. [%]");
  rF->Draw("AXIS");
  drawUnderflowBand(rF->GetMinimum(), rF->GetMaximum(), -1e9);   // no label
  TLine *z = new TLine(ptEdges[0], 0, ptEdges[NPtSys], 0); z->SetLineStyle(2); z->SetLineColor(kGray+2); z->Draw();
  TH1D *rSm = (TH1D*) rS->Clone("rSm"); rSm->Scale(-1.);
  rS->Draw("HIST same"); rSm->Draw("HIST same");
  r1->Draw("P same"); rL->Draw("P same");
  TLegend *legB = makeLegend(0.19, 0.78, 0.95, 0.97, 0.075);
  legB->SetNColumns(3);
  legB->AddEntry(r1, "edge #minus0.5", "p");
  legB->AddEntry(rL, "edge +0.5", "p");
  legB->AddEntry(rS, "syst. (max |#Delta|)", "l");
  legB->Draw();

  c->SaveAs(outFig);
  printf("written %s\n", outFig);
}
