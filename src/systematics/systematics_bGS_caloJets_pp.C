// Systematic on the pp CALO-jet b purity from the gluon-splitting (bGS) share.
//
// The 2-template fit (b vs light+c) builds its b template with the bGS share
// raised by an ABSOLUTE shift above PYTHIA's own share in each jet-pT window
// (the convention of bGS_multiplier in calculateBJetsPerZ.cc: 1.175 -> +0.175).
// Nominal is +0.175; the shift is scanned over 0.150-0.200 on the same grid
// systematics_bGSMult.C uses (1.15 ... 1.20), and as there the systematic is
// the largest |relative deviation| from nominal in each jet-pT window.
//
// Fit, templates and inputs: headers/functions/caloJetBPurityFit_pp.h, shared
// with src/plots/bPurity/plotBPurity_caloJets_pp.C.
//
// Output: rootFiles/systematics/bPuritySys_bGS_caloJets_pp.root
//   h_bPurity_nominal       purity at +0.175, fit (stat) error
//   h_bPurity_bGS0pXXX      purity at each scanned shift
//   h_sysRel_bGS            max |relative deviation|   <- the systematic
//   h_sysAbs_bGS            the same in absolute purity
//   h_sysRel_bGS_up/_down   signed relative deviation at 0.200 / 0.150
// and figures/systematics/bGS_caloJets_pp.pdf
//
// Usage: root -l -b -q systematics_bGS_caloJets_pp.C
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

double gsNominal = 0.175;   // bGSShiftNominal() (0 for PFJets), set in the macro
// Calo: ABSOLUTE shifts around the nominal. PFJets (2026-10-21, user): RELATIVE, share = natural x
// (1 + v), v = -50 .. +50% (systematics_caloJets_PbPb.C, same convention); the arrays are filled
// in the macro, gsRelative switches the share formula.
const int NGS = 7;
const double gsRelCalo[NGS] = {-0.025, -0.020, -0.010, 0., 0.010, 0.020, 0.025};
const double gsRelPF[NGS]   = {-0.50, -0.375, -0.25, 0., 0.25, 0.375, 0.50};
double gsRel[NGS];
double gsShift[NGS] = {0.150, 0.155, 0.165, 0.175, 0.185, 0.195, 0.200};
bool gsRelative = false;

// Systematics are evaluated in every window, underflow (50-80 GeV) included,
// since the unfolding needs them there too; windows without enough data (see
// fittable() in the header) are skipped and left empty.
const int NPtSys = NPt;

const char *outRoot = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bPuritySys_bGS_caloJets_pp.root";
const char *outFig  = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/systematics/bGS_caloJets_pp.pdf";

// coll: jet collection (jetCollectionInputs.h; "" = BJET_JETCOLL env or caloJets);
// outputs carry collTag() in place of caloJets
void systematics_bGS_caloJets_pp(const char *coll = "")
{
  setJetCollection(coll);
  gsNominal = bGSShiftNominal();
  gsRelative = bGSRelative();   // false in the purity variant (absolute +0.175, calo-style scan)
  for(int k = 0; k < NGS; k++){ gsRel[k] = gsRelative ? gsRelPF[k] : gsRelCalo[k]; gsShift[k] = gsNominal + gsRel[k]; }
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

  TH1D *hP[NGS];
  for(int k = 0; k < NGS; k++){
    hP[k] = new TH1D(Form("h_bPurity_bGS%s", bGSTag(gsShift[k]).Data()),
                     Form("b purity, bGS share + %.3f;#it{p}_{T}^{jet} [GeV];b purity", gsShift[k]),
                     NPtSys, ptEdges);
    hP[k]->SetDirectory(nullptr);
  }
  int kNom = -1; for(int k = 0; k < NGS; k++) if(fabs(gsShift[k] - gsNominal) < 1e-9) kNom = k;

  TH1D *hRel  = new TH1D("h_sysRel_bGS",      "bGS-share systematic (max |relative deviation|);#it{p}_{T}^{jet} [GeV];relative uncertainty", NPtSys, ptEdges);
  TH1D *hAbs  = new TH1D("h_sysAbs_bGS",      "bGS-share systematic (absolute);#it{p}_{T}^{jet} [GeV];absolute uncertainty", NPtSys, ptEdges);
  TH1D *hUp   = new TH1D("h_sysRel_bGS_up",   "relative deviation at bGS share + 0.200;#it{p}_{T}^{jet} [GeV];(var - nom)/nom", NPtSys, ptEdges);
  TH1D *hDown = new TH1D("h_sysRel_bGS_down", "relative deviation at bGS share + 0.150;#it{p}_{T}^{jet} [GeV];(var - nom)/nom", NPtSys, ptEdges);
  for(TH1D *h : {hRel, hAbs, hUp, hDown}) h->SetDirectory(nullptr);

  printf("\n%-9s", "jet pT"); for(int k = 0; k < NGS; k++) printf("  +%.3f ", gsShift[k]); printf("   sysRel\n");
  for(int i = 0; i < NPtSys; i++){
    double lo = ptEdges[i], hi = ptEdges[i+1];
    TH1D *d05 = range05(projWin(fD, hName, lo, hi), Form("d05_%d", i));
    if(!fittable(d05)){ printf("%3.0f-%-5.0f  not fitted: %.0f data entries\n", lo, hi, d05->Integral()); continue; }
    Tpl t = buildTemplates(fM, lo, hi);
    const double hiN = lightTailEdge(t);   // upper fit edge, where light+c dies out
    for(int k = 0; k < NGS; k++){
      TH1D *b = bWithGS(t, TMath::Min(1., gsRelative ? t.fGSnat*(1. + gsShift[k]) : t.fGSnat + gsShift[k]));
      double e, p = purityNominal(d05, b, t, fitLo, hiN, &e);
      hP[k]->SetBinContent(i+1, p); hP[k]->SetBinError(i+1, e);
    }
    double nom = hP[kNom]->GetBinContent(i+1), maxDev = 0.;
    for(int k = 0; k < NGS; k++) maxDev = TMath::Max(maxDev, fabs(hP[k]->GetBinContent(i+1) - nom)/nom);
    hRel->SetBinContent(i+1, maxDev);
    hAbs->SetBinContent(i+1, maxDev*nom);
    hUp  ->SetBinContent(i+1, (hP[NGS-1]->GetBinContent(i+1) - nom)/nom);
    hDown->SetBinContent(i+1, (hP[0]->GetBinContent(i+1) - nom)/nom);

    printf("%3.0f-%-5.0f", lo, hi); for(int k = 0; k < NGS; k++) printf("  %.4f", hP[k]->GetBinContent(i+1));
    printf("   %.2f%%\n", 100*maxDev);
  }

  TFile *fo = TFile::Open(outRoot, "recreate");
  hP[kNom]->Write("h_bPurity_nominal");
  for(int k = 0; k < NGS; k++) hP[k]->Write();
  hRel->Write(); hAbs->Write(); hUp->Write(); hDown->Write();
  TNamed info("info", Form("pp calo jets, 2-template ptRel fit %.0f GeV to the light+c %.2f quantile (purity over 0-%.0f GeV). bGS share = PYTHIA natural + shift; "
                            "nominal +%.3f, scanned %.3f-%.3f; systematic = max |relative deviation|. data: %s  MC: %s",
                            fitLo, lcTailQuantileNominal, fitHi, gsNominal, gsShift[0], gsShift[NGS-1], gSystem->BaseName(dataPath), gSystem->BaseName(mcPath)));
  info.Write();
  fo->Close();
  printf("\nwritten %s\n", outRoot);

  // ---- figure: purity variations (top), relative deviation (bottom) --------
  TCanvas *c = new TCanvas("c", "", 700, 800);
  TPad *pTop, *pBot; splitPads(pTop, pBot);
  pTop->cd();
  TH1D *fr = (TH1D*) hP[kNom]->Clone("frame"); fr->Reset(); fr->SetTitle("");
  fr->SetMinimum(0.2); fr->SetMaximum(0.75);
  fr->GetXaxis()->SetLabelSize(0);
  fr->GetYaxis()->SetTitle("b-jet purity"); fr->GetYaxis()->SetTitleSize(0.055);
  fr->GetYaxis()->SetTitleOffset(1.35); fr->GetYaxis()->SetLabelSize(0.045);
  fr->Draw("AXIS");
  drawUnderflowBand(fr->GetMinimum(), fr->GetMaximum(), 0.25);
  TH1D *hLo = (TH1D*) hP[0]->Clone("hLo"), *hHi = (TH1D*) hP[NGS-1]->Clone("hHi"), *hN = (TH1D*) hP[kNom]->Clone("hN");
  styleH(hN,  "#000000", markFilledCircle, 1.2);
  styleH(hLo, "#0072B2", markOpenSquare,   1.2);
  styleH(hHi, "#D55E00", markOpenDiamond,  1.5);
  for(int i = 1; i <= NPtSys; i++){ hLo->SetBinError(i, 0); hHi->SetBinError(i, 0); }
  hLo->Draw("P same"); hHi->Draw("P same"); hN->Draw("E1 same");
  TLegend *leg = makeLegend(0.53, 0.70, 0.95, 0.88, 0.036);   // purities stay below ~0.52
  leg->AddEntry(hN,  Form("nominal: g#rightarrowb#bar{b} share + %.3f", gsNominal), "lp");
  leg->AddEntry(hLo, "g#rightarrowb#bar{b} share + 0.150", "p");
  leg->AddEntry(hHi, "g#rightarrowb#bar{b} share + 0.200", "p");
  leg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.046);
  la.DrawLatex(0.21, 0.84, Form("pp 5.02 TeV, %s", collLabel()));
  la.SetTextSize(0.038);
  la.DrawLatex(0.21, 0.78, "2-template #it{p}_{T}^{rel} fit");

  pBot->cd();
  TH1D *rU = (TH1D*) hUp->Clone("rU"), *rD = (TH1D*) hDown->Clone("rD"), *rS = (TH1D*) hRel->Clone("rS");
  // deviations carry no error of their own; ROOT would otherwise draw sqrt(N)
  for(TH1D *h : {rU, rD, rS}){ h->Scale(100.); for(int i = 0; i <= h->GetNbinsX()+1; i++) h->SetBinError(i, 0.); }
  for(TH1D *h : {rU, rD}) blankUnfitted(h, hP[kNom]);
  styleH(rD, "#0072B2", markOpenSquare, 1.2); styleH(rU, "#D55E00", markOpenDiamond, 1.5);
  styleLine(rS, "#000000", 2);
  TH1D *rF = (TH1D*) rS->Clone("rF"); rF->Reset();
  double m = 1.3*TMath::Max(rS->GetMaximum(), 1.0);
  rF->SetMinimum(-m); rF->SetMaximum(m);
  styleRatioAxes(rF, "#it{p}_{T}^{jet} [GeV]", "#Delta / nom. [%]");
  rF->Draw("AXIS");
  drawUnderflowBand(rF->GetMinimum(), rF->GetMaximum(), -1e9);   // no label
  TLine *z = new TLine(ptEdges[0], 0, ptEdges[NPtSys], 0); z->SetLineStyle(2); z->SetLineColor(kGray+2); z->Draw();
  TH1D *rSm = (TH1D*) rS->Clone("rSm"); rSm->Scale(-1.);
  rS->Draw("HIST same"); rSm->Draw("HIST same");
  rD->Draw("P same"); rU->Draw("P same");

  c->SaveAs(outFig);
  printf("written %s\n", outFig);
}
