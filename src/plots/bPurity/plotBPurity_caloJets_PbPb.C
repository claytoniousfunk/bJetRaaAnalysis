// PbPb b-jet purity from muon ptRel template fits, CALO jets, per centrality
// class (0-10, 10-30, 30-50, 50-80%).
//
// The PbPb counterpart of plotBPurity_caloJets_pp.C, with the same fit, windows
// and three configurations (caloJetBPurityFitCore.h):
//   2tpl_naturalGS   b (+bGS at PYTHIA+HYDJET's own share) vs light+c
//   2tpl_GSplus0p175 bGS share raised by 0.175 absolute   <- nominal, as pp
//   3tpl_limitGS     b (flavor creation), bGS and light+c, the bGS share of b limited to
//                    [1.0, 1.3] x PYTHIA (gsShareLimitLo/Hi, 2026-10-09; 3tpl_freeGS when Hi = 0)
// Data, templates, how the DiJet / BJet / MuJet samples are combined, and the
// light template (pp, axis-smeared to the sigma fitted on PYTHIA+HYDJET b and c):
// headers/functions/caloJetBPurityFit_PbPb.h. The PYTHIA+HYDJET templates come
// from the pThat-15 scans below 80 GeV and the pThat-30 scans from 80 GeV up
// (phPThat30MinJetPt there). NO fake-ptRel subtraction yet
// (doFakePtRelSub there); these are the unsubtracted purities.
//
// FIT RANGE: 0 to where the light+c template reaches its 98% quantile
// (lightTailEdge), and the purity converted back to all jets in 0-5 GeV
// (purityFull) -- see caloJetBPurityFit_PbPb.h.
//
// Outputs
//   figures/bPurity/caloJets_PbPb/<C1..C4>/ptRelFit_<config>_jetPt<lo>-<hi>.pdf
//   figures/bPurity/caloJets_PbPb/bPurity_vsJetPt.pdf      4 classes, all configs + MC truth
//   <class>/ptRelFit_cms_jetPt<lo>-<hi>.pdf           the nominal fit in CMS style (drawFitCMS, talks)
//   figures/bPurity/caloJets_PbPb/bGSShare_vsJetPt.pdf     fitted vs natural bGS share
//   rootFiles/bPurityResults/bPurity_caloJets_PbPb.root
//     h_bPurity_<config>_<C1..C4>, h_bPurity_truth_<C>, h_bGSShare_fit_<C>, h_bGSShare_nat_<C>,
//     h_tplPThatCut_<C> (15 or 30: which PYTHIA+HYDJET scan each window's templates came from),
//     h_chi2ndf_2tpl_GSplus0p175_<C> (display chi2/ndf of the nominal fit)
// lightSource (caloJetBPurityFit_PbPb.h) picks the light template; the
// comparison of the two choices is plotBPurity_lightSourceCompare_caloJets_PbPb.C.
//
// Usage: root -l -b -q plotBPurity_caloJets_PbPb.C
// Run from: src/plots/bPurity/

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TColor.h"
#include "TStyle.h"
#include "TGaxis.h"
#include "RooMsgService.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

// Defaults follow the jet collection: figures/bPurity/<coll>_PbPb and
// rootFiles/bPurityResults/bPurity_<coll>_PbPb.root, set in the macro when
// still null; a driver that sets them beforehand (after setJetCollection) keeps
// its own.
const char *outDir  = nullptr;
const char *outRoot = nullptr;
TString outDirDefault, outRootDefault;
inline void setDefaultOutputs(){
  outDirDefault  = Form("/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity/%s_PbPb", collTag());
  outRootDefault = Form("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bPurity_%s_PbPb.root", collTag());
  if(!outDir) outDir = outDirDefault.Data();
  if(!outRoot) outRoot = outRootDefault.Data();
}
// bGS shift of the "GS+0.175" series. The chain's nominal comes from the
// systematics macro at bGSShiftNominal() (PFJets: 0, i.e. the natural series).
const double gsShiftNominal = 0.175;

const char *hexB = "#D55E00", *hexBGS = "#E69F00", *hexL = "#0072B2", *hexFit = "#009E73";

TH1D* forDisplay(TH1D *h05, const char *name)
{
  TH1D *r = rebinFit05(h05, name);
  divideByBinwidth(r);
  return r;
}

// CMS publication-style version of the nominal fit, for talks (2026-10-09):
// the two-pad layout with shared border, data / fit / b / light+c, and only the
// class, pT window, chi2/ndf and the b fraction (pur +- epur, the purity the
// chain uses) as text. Written next to the nominal figure as
// ptRelFit_cms_jetPt<lo>-<hi>.pdf. The inputs are the fit's components rebuilt
// on the display binning (componentsAt, 0.2 GeV; user 2026-10-09: "less
// coarse"), drawn as they come: no rebinning here.
void drawFitCMS(TH1D *data05, const FitRes &fr, int c, double lo, double hi, const TString &pdf, double hiFit, double pur, double epur)
{
  auto asIs = [](TH1D *h, const char *name){ TH1D *r = (TH1D*) h->Clone(name); r->SetDirectory(nullptr); divideByBinwidth(r); return r; };
  TH1D *hD = asIs(data05, Form("cD%d", uidP++));
  TH1D *hB = asIs(fr.compB, Form("cB%d", uidP++));
  TH1D *hL = asIs(fr.compL, Form("cL%d", uidP++));
  TH1D *hT = asIs(fr.total, Form("cT%d", uidP++));
  TH1D *hR = makeRatio(hD, hT, Form("cR%d", uidP++), RatioErr::kNumerator);
  styleH(hD, hexData, markFilledCircle, 1.1);
  styleLine(hB, hexB, 3); styleLine(hL, hexL, 3); styleLine(hT, hexFit, 3);
  hB->SetLineStyle(2); hL->SetLineStyle(2);
  styleH(hR, hexData, markFilledCircle, 1.1);

  TCanvas *cv = new TCanvas(Form("cc%d", uidP++), "", 600, 660);
  TPad *pTop = new TPad("cmsTop", "", 0, 0.34, 1, 1), *pBot = new TPad("cmsBot", "", 0, 0, 1, 0.34);
  pTop->SetLeftMargin(0.16); pTop->SetRightMargin(0.04); pTop->SetTopMargin(0.09); pTop->SetBottomMargin(0.);
  pBot->SetLeftMargin(0.16); pBot->SetRightMargin(0.04); pBot->SetTopMargin(0.);  pBot->SetBottomMargin(0.36);
  pTop->SetTicks(1, 1); pBot->SetTicks(1, 1); pTop->Draw(); pBot->Draw();

  pTop->cd();
  TGaxis::SetMaxDigits(4);   // no x10^3 exponent colliding with the CMS label
  double ymax = TMath::Max(hD->GetMaximum(), hT->GetMaximum());
  hD->SetMinimum(0.); hD->SetMaximum(1.55*ymax); hD->SetTitle("");
  hD->GetXaxis()->SetLabelSize(0); hD->GetXaxis()->SetTitle("");
  hD->GetYaxis()->SetTitle("d#it{N}/d#it{p}_{T}^{rel} (GeV^{-1})");
  hD->GetYaxis()->SetTitleFont(42); hD->GetYaxis()->SetLabelFont(42);
  hD->GetYaxis()->SetTitleSize(0.058); hD->GetYaxis()->SetTitleOffset(1.3); hD->GetYaxis()->SetLabelSize(0.048); hD->GetYaxis()->SetNdivisions(505);
  hD->Draw("E X0");
  hL->Draw("HIST same"); hB->Draw("HIST same"); hT->Draw("HIST same"); hD->Draw("E X0 same");
  // no fit-range line (user, 2026-10-09): the talk figure shows the shapes only
  TLegend *leg = makeLegend(0.60, 0.58, 0.94, 0.86, 0.050);
  leg->AddEntry(hD, "data", "pe"); leg->AddEntry(hT, "fit", "l"); leg->AddEntry(hB, "#it{b} jets", "l"); leg->AddEntry(hL, "light + #it{c} jets", "l");
  leg->Draw();
  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.037); la.DrawLatex(0.16, 0.925, "CMS Internal");
  la.SetTextFont(42); la.SetTextSize(0.044); la.SetTextAlign(31); la.DrawLatex(0.96, 0.925, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  la.SetTextAlign(11); la.SetTextSize(0.048);
  la.DrawLatex(0.20, 0.84, Form("PbPb %s", clsName[c]));
  la.DrawLatex(0.20, 0.77, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", lo, hi));
  la.DrawLatex(0.20, 0.70, Form("#chi^{2}/ndf = %.1f / %d", fr.chi2, fr.ndf));
  la.DrawLatex(0.20, 0.63, Form("#it{b} purity = %.2f #pm %.2f", pur, epur));

  pBot->cd();
  hR->SetTitle(""); hR->SetMinimum(0.5); hR->SetMaximum(1.5);
  hR->GetXaxis()->SetTitle("#it{p}_{T}^{rel} (GeV)"); hR->GetYaxis()->SetTitle("data / fit");
  for(TAxis *ax : {hR->GetXaxis(), hR->GetYaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); }
  hR->GetXaxis()->SetTitleSize(0.11); hR->GetXaxis()->SetLabelSize(0.095); hR->GetXaxis()->SetTitleOffset(1.25);
  hR->GetYaxis()->SetTitleSize(0.10); hR->GetYaxis()->SetLabelSize(0.095); hR->GetYaxis()->SetTitleOffset(0.70); hR->GetYaxis()->SetNdivisions(404);
  hR->GetYaxis()->ChangeLabel(-1, -1, 0.);
  hR->Draw("E X0");
  unityLine(fitLo, fitHi)->Draw();
  hR->Draw("E X0 same");
  savePdfTight(cv, pdf);
  delete cv;
}

void drawFit(TH1D *data05, const FitRes &fr, bool threeTpl, int c, double lo, double hi,
             const char *configLabel, const TString &pdf, double hiFit, double pur, double epur)
{
  TH1D *hD = forDisplay(data05, Form("dD%d", uidP++));
  TH1D *hB = forDisplay(fr.compB, Form("dB%d", uidP++));
  // b / c / light nominal model (fitCLSeparate): the middle component is c
  const bool cl = !threeTpl && fr.compBGS;
  TH1D *hG = (threeTpl || cl) ? forDisplay(fr.compBGS, Form("dG%d", uidP++)) : nullptr;
  TH1D *hL = forDisplay(fr.compL, Form("dL%d", uidP++));
  TH1D *hT = forDisplay(fr.total, Form("dT%d", uidP++));
  TH1D *hR = makeRatio(hD, hT, Form("dR%d", uidP++), RatioErr::kNumerator);

  styleH(hD, hexData, markFilledCircle, 1.0);
  styleLine(hB, hexB, 3); styleLine(hL, hexL, 3); styleLine(hT, hexFit, 3);
  hB->SetLineStyle(2); hL->SetLineStyle(2);
  if(hG){ styleLine(hG, hexBGS, 3); hG->SetLineStyle(3); }
  styleH(hR, hexData, markFilledCircle, 1.0);

  TCanvas *cv = new TCanvas(Form("c%d", uidP++), "", 700, 800);
  TPad *pTop, *pBot; splitPads(pTop, pBot);
  pTop->cd();
  double ymax = TMath::Max(hD->GetMaximum(), hT->GetMaximum());
  hD->SetMinimum(0.); hD->SetMaximum(1.45*ymax);
  hD->SetTitle("");
  hD->GetXaxis()->SetLabelSize(0);
  hD->GetYaxis()->SetTitle("d#it{N}/d#it{p}_{T}^{rel} [GeV^{-1}]");
  hD->GetYaxis()->SetTitleSize(0.055); hD->GetYaxis()->SetTitleOffset(1.45); hD->GetYaxis()->SetLabelSize(0.045);
  hD->Draw("E");
  hL->Draw("HIST same"); hB->Draw("HIST same"); if(hG) hG->Draw("HIST same");
  hT->Draw("HIST same"); hD->Draw("E same");

  TLegend *leg = makeLegend(0.55, (threeTpl || cl) ? 0.56 : 0.62, 0.93, 0.89, 0.042);
  leg->AddEntry(hD, "data", "lp");
  leg->AddEntry(hT, "fit", "l");
  if(threeTpl){
    leg->AddEntry(hB, Form("b, flavor creation (%.2f)", fr.fb), "l");
    leg->AddEntry(hG, Form("b, gluon splitting (%.2f)", fr.fGS), "l");
    leg->AddEntry(hL, Form("light + c (%.2f)", 1. - fr.fb - fr.fGS), "l");
  } else if(cl){
    leg->AddEntry(hB, Form("b (%.3f #pm %.3f)", fr.fb, fr.efb), "l");
    leg->AddEntry(hG, Form("c (%.3f #pm %.3f)", fr.fGS, fr.efGS), "l");
    leg->AddEntry(hL, Form("light (%.3f)", 1. - fr.fb - fr.fGS), "l");
  } else {
    leg->AddEntry(hB, Form("b (%.3f #pm %.3f)", fr.fb, fr.efb), "l");
    leg->AddEntry(hL, Form("light + c (%.3f)", 1. - fr.fb), "l");
  }
  leg->Draw();

  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.044);
  la.DrawLatex(0.21, 0.85, Form("PbPb 5.02 TeV, %s, %s", clsName[c], collLabel()));
  la.DrawLatex(0.21, 0.79, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", lo, hi));
  la.SetTextSize(0.038);
  la.DrawLatex(0.21, 0.73, configLabel);
  la.DrawLatex(0.21, 0.68, Form("b purity (0-5 GeV) = %.3f #pm %.3f", pur, epur));
  la.DrawLatex(0.21, 0.63, Form("fit 0-%.1f GeV, #chi^{2}/ndf = %.1f/%d", hiFit, fr.chi2, fr.ndf));
  { TLine *lf = new TLine(hiFit, 0., hiFit, 1.45*ymax); lf->SetLineStyle(2); lf->SetLineColor(kGray+2); lf->Draw(); }

  pBot->cd();
  styleRatioAxes(hR, "#it{p}_{T}^{rel} [GeV]", "data / fit");
  hR->SetMinimum(0.5); hR->SetMaximum(1.5);
  hR->Draw("E");
  unityLine(fitLo, fitHi)->Draw();
  hR->Draw("E same");
  cv->SaveAs(pdf);
  delete cv;
}

TH1D* bookPt(const char *name, const char *title){ TH1D *h = new TH1D(name, title, NPt, ptEdges); h->SetDirectory(nullptr); return h; }

// coll: jet collection (caloJetBPurityFitCore.h setJetCollection; "" = BJET_JETCOLL env or caloJets)
// clSplit (study): the "natural" fit becomes 3 templates b / c / light, the c
// weight a multiplier on PYTHIA+HYDJET's with a Gaussian constraint (mean 1,
// width cMultSigma; <= 0: c share free), doFitCL. The 2-template b / light+c fit
// stays beside it for comparison (PFJets: its bGS shift is 0, so it is the
// nominal). Figures go to <outDir>/bCLight_3tpl_cMultSigma<w>, results to
// bPurity_<coll>_PbPb_bCLight_cMultSigma<w>.root -- the chain's inputs are untouched.
void plotBPurity_caloJets_PbPb(const char *coll = "", bool clSplit = false, double cMultSigma = 0.2)
{
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  setJetCollection(coll); setDefaultOutputs();
  static TString clDir, clRoot;
  if(clSplit){
    TString w = cMultSigma > 0. ? Form("_cMultSigma%.2f", cMultSigma) : "";
    clDir  = outDirDefault + "/bCLight_3tpl" + w;
    clRoot = TString(outRootDefault).ReplaceAll(".root", "_bCLight" + w + ".root");
    outDir = clDir.Data(); outRoot = clRoot.Data();
  }
  printf("light template: %s\n", lightSource == kLightSmearedPP ? "smeared pp PYTHIA" : "PYTHIA+HYDJET");
  gSystem->mkdir(outDir, kTRUE); gSystem->mkdir(gSystem->DirName(outRoot), kTRUE);

  TFile *fD = TFile::Open(dataPathPbPb);
  PHFiles ph;
  if(!fD || fD->IsZombie() || !openPH(ph)){ printf("ERROR: cannot open inputs\n"); return; }

  TH1D *hFake[NCls], *hFakeT2[NCls];   // fake-ptRel fraction of the data removed (T2 + T3, and T2 alone)
  TH1D *hRc[NCls], *hRcMC[NCls], *hCMult[NCls];   // clSplit: c share of non-b (fit, MC), fitted c multiplier
  TH1D *hN[NCls], *hU[NCls], *h3[NCls], *hT[NCls], *hGf[NCls], *hGn[NCls], *hLlo[NCls], *hLhi[NCls], *hSig[NCls], *hFitHi[NCls], *hPThat[NCls], *hC2[NCls];
  printf("PYTHIA+HYDJET templates: pThat-15 scans below %.0f GeV, pThat-30 scans from %.0f GeV (phPThat30MinJetPt)\n", phPThat30MinJetPt, phPThat30MinJetPt);
  const char *pt = ";#it{p}_{T}^{jet} [GeV];b purity";
  for(int c = 0; c < nCls; c++){
    gSystem->mkdir(Form("%s/%s", outDir, clsTag[c]), kTRUE);
    hFake[c]   = bookPt(Form("h_fakePtRelFrac_%s", clsTag[c]),   Form("fake-ptRel fraction subtracted (T2+T3), %s;#it{p}_{T}^{jet} [GeV];fraction", clsName[c]));
    hFakeT2[c] = bookPt(Form("h_fakePtRelFracT2_%s", clsTag[c]), Form("fake-ptRel fraction subtracted (T2), %s;#it{p}_{T}^{jet} [GeV];fraction", clsName[c]));
    hRc[c]    = bookPt(Form("h_cShareNonB_fit_%s", clsTag[c]), Form("fitted c / (c + light), %s;#it{p}_{T}^{jet} [GeV];c share", clsName[c]));
    hRcMC[c]  = bookPt(Form("h_cShareNonB_MC_%s", clsTag[c]),  Form("PYTHIA+HYDJET c / (c + light) inside light+c, %s;#it{p}_{T}^{jet} [GeV];c share", clsName[c]));
    hCMult[c] = bookPt(Form("h_cMult_fit_%s", clsTag[c]),      Form("fitted c-weight multiplier, %s;#it{p}_{T}^{jet} [GeV];c multiplier", clsName[c]));
    hN[c]  = bookPt(Form("h_bPurity_2tpl_naturalGS_%s", clsTag[c]),   Form("2 templates, natural bGS share, %s%s", clsName[c], pt));
    hU[c]  = bookPt(Form("h_bPurity_2tpl_GSplus0p175_%s", clsTag[c]), Form("2 templates, bGS share + 0.175 (nominal), %s%s", clsName[c], pt));
    h3[c]  = bookPt(Form("h_bPurity_%s_%s", gsTplTag(), clsTag[c]),      Form("%s, %s%s", gsTplLabel().Data(), clsName[c], pt));
    hT[c]  = bookPt(Form("h_bPurity_truth_%s", clsTag[c]),            Form("PYTHIA+HYDJET DiJet truth, %s%s", clsName[c], pt));
    hGf[c] = bookPt(Form("h_bGSShare_fit_%s", clsTag[c]),             Form("fitted bGS share of b (3 templates), %s;#it{p}_{T}^{jet} [GeV];bGS share", clsName[c]));
    hGn[c] = bookPt(Form("h_bGSShare_nat_%s", clsTag[c]),             Form("natural bGS share of b (DiJet), %s;#it{p}_{T}^{jet} [GeV];bGS share", clsName[c]));
    hLlo[c] = bookPt(Form("h_lightTplPtLo_%s", clsTag[c]),            Form("light template jet-pT range, low edge, %s;#it{p}_{T}^{jet} [GeV];GeV", clsName[c]));
    hFitHi[c] = bookPt(Form("h_fitHi_%s", clsTag[c]),               Form("upper ptRel fit edge (light+c %.2f quantile), %s;#it{p}_{T}^{jet} [GeV];GeV", lcTailQuantileNominal, clsName[c]));
    hSig[c] = bookPt(Form("h_axisSigma_%s", clsTag[c]),               Form("jet-axis smearing sigma of the smeared-pp light template, %s;#it{p}_{T}^{jet} [GeV];#sigma", clsName[c]));
    hLhi[c] = bookPt(Form("h_lightTplPtHi_%s", clsTag[c]),            Form("light template jet-pT range, high edge, %s;#it{p}_{T}^{jet} [GeV];GeV", clsName[c]));
    hC2[c]  = bookPt(Form("h_chi2ndf_2tpl_GSplus0p175_%s", clsTag[c]), Form("chi2/ndf of the nominal fit (display chi2, inside the fit range), %s;#it{p}_{T}^{jet} [GeV];#chi^{2}/ndf", clsName[c]));
    hPThat[c] = bookPt(Form("h_tplPThatCut_%s", clsTag[c]),            Form("pthatcut of the PYTHIA+HYDJET scan the templates come from, %s;#it{p}_{T}^{jet} [GeV];GeV", clsName[c]));

    printf("\n=== %s ===\n%-9s %8s  %-15s %-15s %-15s %-8s | %-12s %-7s\n", clsName[c], "jet pT", "data N",
           "2tpl natGS", "2tpl GS+0.175", gsTplTag(), "truth", "GS fit", "GS nat | light tpl range");
    for(int i = 0; i < NPt; i++){
      double lo = ptEdges[i], hi = ptEdges[i+1];
      TH1D *d05 = dataWin(fD, c, lo, hi);
      if(!d05) return;
      double lLo, lHi, sig = -1.;
      Tpl t = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 0, lightNeffMinNominal, &lLo, &lHi, 0., &sig);
      hSig[c]->SetBinContent(i+1, sig);
      hPThat[c]->SetBinContent(i+1, phPThat(lo));
      hLlo[c]->SetBinContent(i+1, lLo); hLhi[c]->SetBinContent(i+1, lHi);
      hT[c]->SetBinContent(i+1, t.truthB); hGn[c]->SetBinContent(i+1, t.fGSnat);
      if(!fittable(d05)){ printf("%3.0f-%-5.0f not fitted: %.0f data entries\n", lo, hi, d05->Integral()); continue; }

      TH1D *bNat = bWithGS(t, t.fGSnat), *bUp = bWithGS(t, TMath::Min(1., t.fGSnat + gsShiftNominal));
      // fit up to where light+c dies out; purity converted back to 0-5 GeV
      const double hiFit = lightTailEdge(t);
      hFitHi[c]->SetBinContent(i+1, hiFit);
      // nominal model: b / light+c, or b / c / light for PFJets (fitCLSeparate)
      std::vector<TH1D*> vN, vU;
      FitRes rN;
      if(clSplit){
        CLExtra ex;
        rN = doFitCL(d05, bNat, t.c, t.l, cShareOfLC(t), fitLo, hiFit, &ex, cMultSigma);
        vN = {bNat, t.c, t.l};
        hRc[c]->SetBinContent(i+1, ex.rc); hRc[c]->SetBinError(i+1, ex.erc); hRcMC[c]->SetBinContent(i+1, cShareOfLC(t));
        hCMult[c]->SetBinContent(i+1, ex.m); hCMult[c]->SetBinError(i+1, ex.em);
        printf("%3.0f-%-5.0f c share of non-b: fit %.2f+-%.2f, MC %.2f, c multiplier %.2f+-%.2f, corr(b, c) %+.2f, fit status %d\n",
               lo, hi, ex.rc, ex.erc, cShareOfLC(t), ex.m, ex.em, ex.corr, ex.status);
      } else rN = fitNominal(d05, bNat, t, fitLo, hiFit, &vN);
      // clSplit: compare with the chain's nominal 2-template fit at bGSShiftNominal()
      if(clSplit){ delete bUp; bUp = bWithGS(t, TMath::Min(1., t.fGSnat + bGSShiftNominal())); }
      FitRes rU = fitNominal(d05, bUp,  t, fitLo, hiFit, &vU);
      FitRes r3 = doFitGSLimited(d05, t, fitLo, hiFit);   // g->bb share 1.0-1.3 x PYTHIA (gsShareLimitLo/Hi, 2026-10-09); Hi 0: free
      double eN, eU, e3;
      double pN = purityFull(rN, vN, 1, d05, fitLo, hiFit, &eN);
      double pU = purityFull(rU, vU, 1, d05, fitLo, hiFit, &eU);
      double p3 = purityFull(r3, {t.bFC, t.bGS, t.lc}, 2, d05, fitLo, hiFit, &e3);   // error: upper bound, fractions anticorrelated
      // b / all tagged jets: the fit sees the fake-ptRel-subtracted data (dataWin)
      { const double k = fakeKeepFrac(); pN *= k; eN *= k; pU *= k; eU *= k; p3 *= k; e3 *= k; }
      hFake[c]->SetBinContent(i+1, lastFakeFracT2 + lastFakeFracT3); hFakeT2[c]->SetBinContent(i+1, lastFakeFracT2);
      hN[c]->SetBinContent(i+1, pN); hN[c]->SetBinError(i+1, eN);
      hU[c]->SetBinContent(i+1, pU); hU[c]->SetBinError(i+1, eU);
      hC2[c]->SetBinContent(i+1, rU.ndf > 0 ? rU.chi2/rU.ndf : 0.);
      h3[c]->SetBinContent(i+1, p3); h3[c]->SetBinError(i+1, e3);
      { // bGS share of the converted b count
        const int b1 = d05->FindBin(fitLo + 1e-6), b2 = d05->FindBin(hiFit - 1e-6);
        const double sF = t.bFC->Integral(b1, b2)/t.bFC->Integral(1, t.bFC->GetNbinsX()), sG = t.bGS->Integral(b1, b2)/t.bGS->Integral(1, t.bGS->GetNbinsX());
        const double nF = sF > 0. ? r3.fb/sF : 0., nG = sG > 0. ? r3.fGS/sG : 0.;
        if(nF + nG > 0.){ hGf[c]->SetBinContent(i+1, nG/(nF + nG)); hGf[c]->SetBinError(i+1, sG > 0. ? r3.efGS/sG/(nF + nG) : 0.); } }

      printf("%3.0f-%-5.0f %8.0f  %.3f+-%.3f(%4.1f) %.3f+-%.3f(%4.1f) %.3f+-%.3f(%4.1f) %.3f   | %.2f+-%.2f  %.2f%s\n",
             lo, hi, d05->Integral(), pN, eN, rN.chi2, pU, eU, rU.chi2, p3, e3, r3.chi2, t.truthB,
             hGf[c]->GetBinContent(i+1), hGf[c]->GetBinError(i+1), t.fGSnat, Form(" | fit 0-%.1f, sigma %.3f, c/light mix %3.0f-%-3.0f, pThat-%d%s", hiFit, sig, lLo, lHi, phPThat(lo), lo < ptReportMin - 1e-6 ? "  (underflow)" : ""));

      if(fakePtRelSubMode) printf("          fake-ptRel subtracted: %.3f of the data (T2 %.3f, T3 %.3f)\n", lastFakeFracT2 + lastFakeFracT3, lastFakeFracT2, lastFakeFracT3);
      TString base = Form("%s/%s", outDir, clsTag[c]);
      drawFit(d05, rN, false, c, lo, hi,
              clSplit ? (cMultSigma > 0. ? TString(Form("b / c / light, c weight #pm %.0f%%", 100.*cMultSigma)) : TString("b / c / light, c share free")).Data()
                      : Form("%s, natural g#rightarrowb#bar{b} share", nomModelLabel()),
              Form("%s/ptRelFit_%s_naturalGS_jetPt%.0f-%.0f.pdf", base.Data(), clSplit ? "bCLight" : "2tpl", lo, hi), hiFit, pN, eN);
      drawFit(d05, rU, false, c, lo, hi, Form("%s, g#rightarrowb#bar{b} share + %.3f", nomModelLabel(), clSplit ? bGSShiftNominal() : gsShiftNominal),
              Form("%s/ptRelFit_2tpl_%s_jetPt%.0f-%.0f.pdf", base.Data(), clSplit ? "nominal" : "GSplus0p175", lo, hi), hiFit, pU, eU);
      drawFit(d05, r3, true, c, lo, hi, gsTplLabel().Data(),
              Form("%s/ptRelFit_%s_jetPt%.0f-%.0f.pdf", base.Data(), gsTplTag(), lo, hi), hiFit, p3, e3);
      if(!clSplit){   // the nominal fit redrawn on 0.2 GeV bins (same fractions; data, templates and fake shape rebuilt)
        range05BinOverride = 0.2;
        TH1D *dF = dataWin(fD, c, lo, hi);
        Tpl tF = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 0, lightNeffMinNominal);
        TH1D *bF = bWithGS(tF, tF.fGSnat);
        std::vector<TH1D*> vF = nominalTpls(bF, tF);
        FitRes rF = componentsAt(rN, dF, vF, fitLo, hiFit);
        range05BinOverride = 0.;
        drawFitCMS(dF, rF, c, lo, hi, Form("%s/ptRelFit_cms_jetPt%.0f-%.0f.pdf", base.Data(), lo, hi), hiFit, pN, eN);
        deleteComps(rF); delete dF; delete bF;
        delete tF.bFC; delete tF.bGS; delete tF.lc; delete tF.c; delete tF.l;
      }
    }
  }

  TFile *fo = TFile::Open(outRoot, "recreate");
  if(clSplit) for(int c = 0; c < nCls; c++){ hRc[c]->Write(); hRcMC[c]->Write(); hCMult[c]->Write(); }
  for(int c = 0; c < nCls; c++){ hFake[c]->Write(); hFakeT2[c]->Write(); }
  for(int c = 0; c < nCls; c++){ hN[c]->Write(); hU[c]->Write(); h3[c]->Write(); hT[c]->Write(); hGf[c]->Write(); hGn[c]->Write(); hLlo[c]->Write(); hLhi[c]->Write(); hSig[c]->Write(); hFitHi[c]->Write(); hPThat[c]->Write(); hC2[c]->Write(); }
  TNamed info("info", Form("PbPb %s, ptRel template fits %.0f-%.0f GeV per class, fake-ptRel subtraction mode %d (0 none, 1 T2+T3, 2 T3; purities are b / all tagged jets). data: %s. "
                            "templates: PYTHIA+HYDJET DiJet+BJet+MuJet shapes, DiJet fractions (caloJetBPurityFit_PbPb.h), light template %s; "
                            "pThat-15 scans below %.0f GeV, pThat-30 scans from %.0f GeV (h_tplPThatCut_<C>).",
                            collLabel(), fitLo, fitHi, fakePtRelSubMode, gSystem->BaseName(dataPathPbPb), lightSource == kLightSmearedPP ? "smeared pp PYTHIA" : "PYTHIA+HYDJET",
                            phPThat30MinJetPt, phPThat30MinJetPt));
  info.Write(); fo->Close();
  printf("\nwritten %s\n", outRoot);

  // ---- summaries: 2x2 class panels ----------------------------------------------
  auto panels = [&](const char *name, double ymax, const char *ytitle, std::function<void(int)> drawClass){
    const int nx = nCls > 2 ? 2 : nCls, ny = (nCls + nx - 1)/nx;
    TCanvas *cv = new TCanvas(name, "", 600*nx, 500*ny);
    cv->Divide(nx, ny, 0.001, 0.001);
    for(int c = 0; c < nCls; c++){
      cv->cd(c+1); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
      TH1F *fr = gPad->DrawFrame(ptEdges[0], 0., ptEdges[NPt], ymax);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle(ytitle);
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetTitleOffset(1.3);
      drawUnderflowBand(0., ymax, 0.05*ymax);
      drawClass(c);
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.19, 0.88, Form("PbPb %s, %s", clsName[c], collLabel()));
    }
    return cv;
  };
  std::vector<TObject*> keep;
  TCanvas *c1 = panels("cSum", 1.0, "b-jet purity", [&](int c){
    TH1D *a = (TH1D*) hN[c]->Clone(), *b = (TH1D*) hU[c]->Clone(), *d = (TH1D*) h3[c]->Clone(), *t = (TH1D*) hT[c]->Clone();
    for(TH1D *h : {a, b, d}) blankUnfitted(h, hU[c]);
    for(int i = 1; i <= NPt; i++) t->SetBinError(i, 0.);
    styleH(a, "#D55E00", markFilledCircle, 1.2); styleH(b, "#0072B2", markFilledSquare, 1.2);
    styleH(d, "#009E73", markFilledDiamond, 1.6); styleH(t, "#000000", markOpenCircle, 1.2);
    t->Draw("P same"); a->Draw("E1 same"); d->Draw("E1 same"); b->Draw("E1 same");
    if(c == 0){
      TLegend *leg = makeLegend(0.42, 0.62, 0.97, 0.84, 0.040);
      leg->AddEntry(b, clSplit ? Form("2 tpl, g#rightarrowb#bar{b} + %.3f (nominal)", bGSShiftNominal())
                               : Form("2 tpl, g#rightarrowb#bar{b} + %.3f%s", gsShiftNominal, fabs(gsShiftNominal - bGSShiftNominal()) < 1e-9 ? " (nominal)" : ""), "lp");
      leg->AddEntry(a, clSplit ? (cMultSigma > 0. ? Form("b / c / light, c weight #pm %.0f%%", 100.*cMultSigma) : "b / c / light, c free") : "2 tpl, natural g#rightarrowb#bar{b}", "lp");
      leg->AddEntry(d, "3 tpl, g#rightarrowb#bar{b} free", "lp");
      leg->AddEntry(t, "PYTHIA+HYDJET truth", "p");
      leg->Draw(); keep.push_back(leg);
    }
    for(TObject *o : {(TObject*)a, (TObject*)b, (TObject*)d, (TObject*)t}) keep.push_back(o);
  });
  savePdfTight(c1, Form("%s/bPurity_vsJetPt.pdf", outDir));
  TCanvas *c2 = panels("cGS", 0.8, "g#rightarrowb#bar{b} share of b jets", [&](int c){
    TH1D *f = (TH1D*) hGf[c]->Clone(), *n = (TH1D*) hGn[c]->Clone(), *u = (TH1D*) hGn[c]->Clone();
    for(int i = 1; i <= NPt; i++){ u->SetBinContent(i, TMath::Min(1., n->GetBinContent(i) + gsShiftNominal)); n->SetBinError(i, 0.); u->SetBinError(i, 0.); }
    blankUnfitted(f, hU[c]);
    styleH(f, "#009E73", markFilledDiamond, 1.6); styleH(n, "#000000", markOpenCircle, 1.2); styleH(u, "#0072B2", markOpenSquare, 1.2);
    n->Draw("P same"); u->Draw("P same"); f->Draw("E1 same");
    if(c == 0){
      TLegend *leg = makeLegend(0.42, 0.66, 0.97, 0.84, 0.040);
      leg->AddEntry(f, "fitted (3 templates)", "lp");
      leg->AddEntry(n, "PYTHIA+HYDJET natural", "p");
      leg->AddEntry(u, "natural + 0.175 (nominal)", "p");
      leg->Draw(); keep.push_back(leg);
    }
    for(TObject *o : {(TObject*)f, (TObject*)n, (TObject*)u}) keep.push_back(o);
  });
  savePdfTight(c2, Form("%s/bGSShare_vsJetPt.pdf", outDir));
  if(clSplit){
    TCanvas *c3 = panels("cCS", 1.4, "c share of non-b jets", [&](int c){
      TH1D *f = (TH1D*) hRc[c]->Clone(), *m = (TH1D*) hRcMC[c]->Clone();
      blankUnfitted(f, hU[c]); blankUnfitted(m, hU[c]);
      TLine *l1 = new TLine(ptEdges[0], 1., ptEdges[NPt], 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray+2); l1->Draw();
      styleH(f, "#D55E00", markFilledCircle, 1.2); styleH(m, "#000000", markOpenCircle, 1.2);
      m->Draw("P same"); f->Draw("E1 same");
      if(c == 0){
        TLegend *leg = makeLegend(0.42, 0.66, 0.97, 0.84, 0.040);
        leg->AddEntry(f, cMultSigma > 0. ? Form("fit, c weight #pm %.0f%%", 100.*cMultSigma) : "fit, c free", "lp");
        leg->AddEntry(m, "PYTHIA+HYDJET, inside light+c", "p");
        leg->Draw(); keep.push_back(leg);
      }
      for(TObject *o : {(TObject*)f, (TObject*)m, (TObject*)l1}) keep.push_back(o);
    });
    savePdfTight(c3, Form("%s/cShare_vsJetPt.pdf", outDir));
  }
  printf("figures written to %s\n", outDir);
}
