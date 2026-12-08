// Systematic on the pp b purity from the templates' MC statistics (2026-10-08,
// user). The ptRel fit (RooHistPdf) treats the templates as exact, so the fit
// error carries the data's statistics only. Here 200 toys each fluctuate every
// template bin -- b, g->bb and light+c -- by a Gaussian of its MC error (the
// smeared PF templates keep the unsmeared templates' relative errors, see
// axisSmearToy), refit with the nominal model, range and g->bb shift, and the
// RMS / nominal purity is the systematic (templateStatRel, caloJetBPurityFitCore.h;
// the same function the PbPb macro systematics_caloJets_PbPb.C uses). Fixed seed
// per window, so a rerun reproduces it.
//
// Built from systematics_fitRange_caloJets_pp.C (same windows, nominal fit and
// output layout); read by systematics_total_caloJets_pp.C.
//
// Output: rootFiles/systematics/bPuritySys_tplStat_<coll>_pp.root
//   h_bPurity_nominal   purity, fit (stat) error
//   h_sysRel_tplStat    RMS / nominal over the toys   <- the systematic
//   h_sysAbs_tplStat    the same in absolute purity
//   h_neffB, h_neffLC   effective entries of the b and light+c templates in the window
// and figures/systematics/tplStat_<coll>_pp.pdf
//
// Usage: root -l -b -q 'systematics_tplStat_caloJets_pp.C("PFJets")'
// Run from: src/systematics/

#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "RooMsgService.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/caloJetBPurityFit_pp.h"

double gsShiftNominalTS = 0.175;   // set from bGSShiftNominal() after setJetCollection
const char *outRootTS = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bPuritySys_tplStat_caloJets_pp.root";
const char *outFigTS  = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/systematics/tplStat_caloJets_pp.pdf";

TH1D* bookPtTS(const char *name, const char *title){ TH1D *h = new TH1D(name, title, NPt, ptEdges); h->SetDirectory(nullptr); return h; }
double neffTS(TH1D *h){ double a = 0., b = 0.; for(int i = 1; i <= h->GetNbinsX(); i++){ a += h->GetBinContent(i); b += pow(h->GetBinError(i), 2); } return b > 0. ? a*a/b : 0.; }

// coll: jet collection (jetCollectionInputs.h; "" = BJET_JETCOLL env or caloJets);
// outputs carry collTag() in place of caloJets
void systematics_tplStat_caloJets_pp(const char *coll = "")
{
  setJetCollection(coll);
  gsShiftNominalTS = bGSShiftNominal();
  static TString outRootC, outFigC;
  outRootC = outRootTS; outRootC.ReplaceAll("caloJets", collTag()); outRootC.ReplaceAll(".root", TString(purVar()) + ".root");
  outFigC  = outFigTS;  outFigC.ReplaceAll("caloJets", collTag()); outFigC.ReplaceAll(".pdf", TString(purVar()) + ".pdf");
  if(!dataPath[0] || !mcPath[0]){ printf("ERROR: the %s collection has no pp data / template scan\n", collTag()); return; }
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  gSystem->mkdir(gSystem->DirName(outRootC), kTRUE); gSystem->mkdir(gSystem->DirName(outFigC), kTRUE);
  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  if(!fD || fD->IsZombie() || !fM || fM->IsZombie()){ printf("ERROR: cannot open inputs\n"); return; }

  TH1D *hNom = bookPtTS("h_bPurity_nominal", "b purity, nominal fit;#it{p}_{T}^{jet} [GeV];b purity");
  TH1D *hRel = bookPtTS("h_sysRel_tplStat",  "template MC statistics (toy RMS / nominal);#it{p}_{T}^{jet} [GeV];relative uncertainty");
  TH1D *hAbs = bookPtTS("h_sysAbs_tplStat",  "template MC statistics (absolute);#it{p}_{T}^{jet} [GeV];absolute uncertainty");
  TH1D *hNB  = bookPtTS("h_neffB",  "b template effective entries;#it{p}_{T}^{jet} [GeV];N_{eff}");
  TH1D *hNL  = bookPtTS("h_neffLC", "light+c template effective entries;#it{p}_{T}^{jet} [GeV];N_{eff}");
  printf("\n%-9s  nominal   stat    tplStat   Neff(b)  Neff(l+c)\n", "jet pT");
  for(int i = 0; i < NPt; i++){
    const double lo = ptEdges[i], hi = ptEdges[i+1];
    TH1D *d05 = range05(projWin(fD, hName, lo, hi), Form("d05_%d", i));
    if(!fittable(d05)){ printf("%3.0f-%-5.0f  not fitted: %.0f data entries\n", lo, hi, d05->Integral()); continue; }
    Tpl t = buildTemplates(fM, lo, hi);
    const double hiN = lightTailEdge(t);
    TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + gsShiftNominalTS));
    double e, p = purityNominal(d05, b, t, fitLo, hiN, &e);
    hNom->SetBinContent(i+1, p); hNom->SetBinError(i+1, e);
    const double r = templateStatRel(d05, t, gsShiftNominalTS, fitLo, hiN, tplStatSeed(-1, lo));
    hRel->SetBinContent(i+1, r); hAbs->SetBinContent(i+1, r*p);
    hNB->SetBinContent(i+1, neffTS(b)); hNL->SetBinContent(i+1, neffTS(t.lc));
    printf("%3.0f-%-5.0f  %.4f   %4.1f%%   %5.2f%%   %7.0f  %7.0f\n", lo, hi, p, 100*e/p, 100*r, neffTS(b), neffTS(t.lc));
    delete b; delete d05;
  }
  TFile *fo = TFile::Open(outRootC, "recreate");
  hNom->Write(); hRel->Write(); hAbs->Write(); hNB->Write(); hNL->Write();
  TNamed info("info", Form("pp %s, nominal 2-template ptRel fit (upper edge at the light+c %.2f quantile, purity over 0-%.0f GeV, bGS share + %.3f). "
                            "Systematic: %d toys fluctuating every template bin within its MC error, RMS / nominal. data: %s  MC: %s",
                            collLabel(), lcTailQuantileNominal, fitHi, gsShiftNominalTS, tplStatNToys, gSystem->BaseName(dataPath), gSystem->BaseName(mcPath)));
  info.Write(); fo->Close();
  printf("\nwritten %s\n", outRootC.Data());

  // figure: the relative systematic vs jet pT, data stat. for comparison
  TCanvas *c = new TCanvas("cTS", "", 700, 600);
  gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.06);
  TH1D *rs = (TH1D*) hRel->Clone("rsTS"), *st = (TH1D*) hNom->Clone("stTS");
  for(int i = 1; i <= NPt; i++){ double p = hNom->GetBinContent(i); st->SetBinContent(i, p > 0. ? 100*hNom->GetBinError(i)/p : 0.); st->SetBinError(i, 0.); rs->SetBinContent(i, 100*rs->GetBinContent(i)); rs->SetBinError(i, 0.); }
  double ymax = 1.4*TMath::Max(rs->GetMaximum(), st->GetMaximum());
  TH1F *fr = gPad->DrawFrame(ptEdges[0], 0., ptEdges[NPt], ymax);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("relative uncertainty on the b purity [%]");
  fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleOffset(1.25);
  drawUnderflowBand(0., ymax, 0.05*ymax);
  blankUnfitted(rs, hNom); blankUnfitted(st, hNom);
  styleLine(rs, "#0072B2", 3); rs->Draw("HIST same");
  styleLine(st, "#000000", 2); st->SetLineStyle(2); st->Draw("HIST same");
  TLegend *lg = makeLegend(0.42, 0.74, 0.94, 0.88, 0.040);
  lg->AddEntry(rs, "template MC statistics (toys)", "l"); lg->AddEntry(st, "data statistics (fit)", "l"); lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.045); la.DrawLatex(0.18, 0.89, Form("pp 5.02 TeV, %s", collLabel()));
  savePdfTight(c, outFigC);
  printf("written %s\n", outFigC.Data());
}
