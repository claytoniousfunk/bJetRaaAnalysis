// pp b-jet purity from muon ptRel template fits, CALO jets.
//
// Data and templates are both calo jets (never mix with PF -- the two
// collections have different responses):
//   data       pp SingleMuon, ak4Calo, manual JEC                 (2026-9-29)
//   templates  PYTHIA DiJet pThat>15, ak4Calo, manual JEC, flavour and
//              bHadronNumber taken from the matched ak4PF jet      (2026-10-4)
// The PF-matched labels matter: the earlier calo scans used refparton_flavor,
// which keeps only ~35-45% of true b jets as b and has no gluon-splitting
// (bGS) label, so their b template was narrower than the light one at high pT.
//
// Three fit configurations, all RooFit binned likelihood on the 0.1 GeV
// histogram binning from 0 GeV up to where the light+c template dies out
// (lightTailEdge(), its 0.98 quantile, as in PbPb), with the purity converted
// back to all jets in 0-5 GeV (purityFull). c is folded into light at its
// MC-truth fraction as in templateFitter():
//   2tpl_naturalGS   b (+bGS at PYTHIA's own share) vs light+c
//   2tpl_GSplus0p175 as above with the bGS share raised by 0.175 ABSOLUTE,
//                    which is what bGS_multiplier = 1.175 does in
//                    calculateBJetsPerZ.cc
//   3tpl_limitGS     b (flavour creation), bGS and light+c, the bGS share of b limited to
//                    [1.0, 1.3] x PYTHIA (gsShareLimitLo/Hi, 2026-10-09; 3tpl_freeGS when Hi = 0), both b fractions
//                    free; purity = their sum
//
// Outputs (PDF) in figures/bPurity/caloJets_pp/:
//   ptRelFit_<config>_jetPt<lo>-<hi>.pdf   one fit per jet-pT window
//   bPurity_vsJetPt.pdf                    purity vs jet pT, all configs + MC truth
//   bGSShare_vsJetPt.pdf                   fitted vs natural bGS share (3tpl)
//
// Inputs, templates and the fit itself live in
// headers/functions/caloJetBPurityFit_pp.h, shared with the bGS systematic.
//
// The calo data histogram is empty below 70 GeV and 70-80 looks like a turn-on,
// so the windows start at 70 and the first point should be read with care.
//
// axisSigma: jet-axis smearing of the templates (eta and phi), default the
// chain's axisSigmaNominal (measured from the pp muon-jet DeltaR in
// plotAxisSmearTune_caloJets_pp.C); -1 unsmeared. Any value other than the
// nominal writes to <outDir>/axisSmear_sigma<s>/.
//
// Usage: root -l -b -q plotBPurity_caloJets_pp.C
//        root -l -b -q 'plotBPurity_caloJets_pp.C(-1)'      unsmeared templates
// Run from: src/plots/bPurity/

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TColor.h"
#include "TGaxis.h"
#include "TStyle.h"
#include "RooRealVar.h"
#include "RooDataHist.h"
#include "RooHistPdf.h"
#include "RooAddPdf.h"
#include "RooMsgService.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/plotting/ptRelFitPanel.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/functions/caloJetBPurityFit_pp.h"

// set from the jet collection in the macro: figures/bPurity/<coll>_pp and
// rootFiles/bPurityResults/bPurity_<coll>_pp.root (nominal axis smearing only)
TString outDirColl, outRootColl;


// display copy: shared ptRel binning, converted to a density
TH1D* forDisplay(TH1D *h05, const char *name)
{
  TH1D *r = rebinFit05(h05, name);
  divideByBinwidth(r);
  return r;
}

TString axisLabel = "";   // set when the templates are axis-smeared

// one fit figure, drawn by the shared panel so pp and PbPb look the same
// (headers/plotting/ptRelFitPanel.h); configLabel, pur and epur go to the
// printout and the summary figures, not onto the panel
void drawFit(TH1D *data05, const FitRes &fr, bool threeTpl, double lo, double hi,
             const char *configLabel, const TString &pdf, double hiFit, double pur, double epur)
{
  TH1D *hD = forDisplay(data05, Form("dD%d", uidP++));
  TH1D *hB = forDisplay(fr.compB, Form("dB%d", uidP++));
  // b / c / light nominal model (fitCLSeparate): the middle component is c
  const bool cl = !threeTpl && fr.compBGS;
  TH1D *hG = (threeTpl || cl) ? forDisplay(fr.compBGS, Form("dG%d", uidP++)) : nullptr;
  TH1D *hL = forDisplay(fr.compL, Form("dL%d", uidP++));
  TH1D *hT = forDisplay(fr.total, Form("dT%d", uidP++));
  std::vector<PtRelComponent> comps;
  if(threeTpl){
    comps.push_back({hB, Form("b, flavor creation (%.2f)", fr.fb), hexPtRelB, 2});
    comps.push_back({hG, Form("b, gluon splitting (%.2f)", fr.fGS), hexPtRelBGS, 3});
    comps.push_back({hL, Form("light + c (%.2f)", 1. - fr.fb - fr.fGS), hexPtRelL, 2});
  } else if(cl){
    comps.push_back({hB, Form("b (%.3f #pm %.3f)", fr.fb, fr.efb), hexPtRelB, 2});
    comps.push_back({hG, Form("c (%.3f #pm %.3f)", fr.fGS, fr.efGS), hexPtRelBGS, 3});
    comps.push_back({hL, Form("light (%.3f)", 1. - fr.fb - fr.fGS), hexPtRelL, 2});
  } else {
    comps.push_back({hB, Form("b (%.3f #pm %.3f)", fr.fb, fr.efb), hexPtRelB, 2});
    comps.push_back({hL, "light + c", hexPtRelL, 2});
  }
  drawPtRelFitPanel(hD, hT, comps, Form("pp 5.02 TeV, %s", collLabel()), lo, hi, fr.chi2, fr.ndf, hiFit, pdf);
}

// coll: jet collection (caloJetBPurityFitCore.h setJetCollection; "" = BJET_JETCOLL
// env or caloJets). axisSigma < -998: the collection's axisSigmaNominal.
// clSplit (study, PFJets): the "natural" fit becomes 3 templates b / c / light
// with the c share of non-b free (doFitCL), compared with the 2-template
// b / light+c fit; figures go to <outDir>/bCLight_3tpl and NO results file is
// written, so the chain's inputs are untouched. cMultSigma > 0 (with clSplit):
// the c weight is constrained instead, a multiplier on PYTHIA's c weight with a
// Gaussian of mean 1 and this width; folder bCLight_3tpl_cMultSigma<w>.
void plotBPurity_caloJets_pp(const char *coll = "", double axisSigma = -999., bool clSplit = false, double cMultSigma = -1.)
{
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  setJetCollection(coll);
  if(!dataPath[0] || !mcPath[0]){ printf("ERROR: the %s collection has no pp data / template scan yet\n", collTag()); return; }
  if(axisSigma < -998.) axisSigma = axisSigmaNominal;
  outDirColl  = Form("/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity/%s_pp", collTag());
  outRootColl = Form("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bPurity_%s_pp.root", collTag());
  TString outDirS = outDirColl;
  if(axisSigma != axisSigmaNominal) outDirS += Form("/axisSmear_sigma%.4f", TMath::Max(axisSigma, 0.));
  if(clSplit){ fitCLSeparatePF = true; outDirS += "/bCLight_3tpl"; if(cMultSigma > 0.) outDirS += Form("_cMultSigma%.2f", cMultSigma); }
  if(axisSigma >= 0.) axisLabel = axisSigmaPerWindow && axisSigma == axisSigmaNominal ? TString("axis smear #sigma per window (#DeltaR tune)") : TString(Form("axis smear #sigma = %.4f", axisSigma));
  const char *outDir = outDirS.Data();
  gSystem->mkdir(outDir, kTRUE);

  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  if(!fD || fD->IsZombie() || !fM || fM->IsZombie()){ printf("ERROR: cannot open inputs\n"); return; }

  double x[NPt], ex[NPt];
  double p2n[NPt], e2n[NPt], p2g[NPt], e2g[NPt], p3[NPt], e3[NPt], truth[NPt];
  double gsFit[NPt], egsFit[NPt], gsNat[NPt];
  double rcFit[NPt] = {0}, ercFit[NPt] = {0}, rcMC[NPt] = {0};   // clSplit: c share of non-b, fit and MC
  bool fitted[NPt];

  printf("\n%-9s %-15s %-15s %-15s %-8s | %-12s %-7s\n", "jet pT", "2tpl natGS", "2tpl GS+0.175",
         gsTplTag(), "truth", "GS fit", "GS nat");
  for(int i = 0; i < NPt; i++){
    double lo = ptEdges[i], hi = ptEdges[i+1];
    x[i] = 0.5*(lo + hi); ex[i] = 0.5*(hi - lo);

    TH1D *d05 = range05(projWin(fD, hName, lo, hi), Form("d05_%d", i));
    Tpl t = buildTemplates(fM, lo, hi, 1.0, 0, axisSigma);
    truth[i] = t.truthB; gsNat[i] = t.fGSnat;
    fitted[i] = fittable(d05);
    if(!fitted[i]){
      p2n[i] = e2n[i] = p2g[i] = e2g[i] = p3[i] = e3[i] = gsFit[i] = egsFit[i] = 0.;
      printf("%3.0f-%-5.0f not fitted: %.0f data entries (MC truth %.3f)\n", lo, hi, d05->Integral(), truth[i]);
      continue;
    }

    TH1D *bNat = bWithGS(t, t.fGSnat);
    TH1D *bUp  = bWithGS(t, TMath::Min(1., t.fGSnat + 0.175));

    // fit up to where light+c dies out; purity converted back to 0-5 GeV
    const double hiFit = lightTailEdge(t);
    // nominal model: b / light+c, or b / c / light for PFJets (fitCLSeparate)
    std::vector<TH1D*> vN, vU;
    FitRes rN = (clSplit && cMultSigma > 0.) ? doFitCL(d05, bNat, t.c, t.l, cShareOfLC(t), fitLo, hiFit, nullptr, cMultSigma)
                                             : fitNominal(d05, bNat, t, fitLo, hiFit, &vN);
    if(clSplit && cMultSigma > 0.) vN = {bNat, t.c, t.l};
    FitRes rU = clSplit ? doFit(d05, {bNat, t.lc}, fitLo, hiFit) : fitNominal(d05, bUp,  t, fitLo, hiFit, &vU);
    if(clSplit){
      vU = {bNat, t.lc};
      CLExtra ex; doFitCL(d05, bNat, t.c, t.l, cShareOfLC(t), fitLo, hiFit, &ex, cMultSigma);
      rcFit[i] = ex.rc; ercFit[i] = ex.erc; rcMC[i] = cShareOfLC(t);
      printf("%3.0f-%-5.0f c share of non-b: fit %.2f+-%.2f, MC %.2f, c multiplier %.2f+-%.2f, corr(b, c) %+.2f, fit status %d\n",
             lo, hi, ex.rc, ex.erc, rcMC[i], ex.m, ex.em, ex.corr, ex.status);
    }
    FitRes r3 = doFitGSLimited(d05, t, fitLo, hiFit);   // g->bb share 1.0-1.3 x PYTHIA (gsShareLimitLo/Hi, 2026-10-09); Hi 0: free

    p2n[i] = purityFull(rN, vN, 1, d05, fitLo, hiFit, &e2n[i]);
    p2g[i] = purityFull(rU, vU, 1, d05, fitLo, hiFit, &e2g[i]);
    // purity error for the 3tpl fit: the two fractions are anticorrelated, so
    // adding in quadrature overstates it; quoted as an upper bound
    p3[i]  = purityFull(r3, {t.bFC, t.bGS, t.lc}, 2, d05, fitLo, hiFit, &e3[i]);
    { // bGS share of the converted b count
      const int b1 = d05->FindBin(fitLo + 1e-6), b2 = d05->FindBin(hiFit - 1e-6);
      const double sF = t.bFC->Integral(b1, b2)/t.bFC->Integral(1, t.bFC->GetNbinsX()), sG = t.bGS->Integral(b1, b2)/t.bGS->Integral(1, t.bGS->GetNbinsX());
      const double nF = sF > 0. ? r3.fb/sF : 0., nG = sG > 0. ? r3.fGS/sG : 0.;
      gsFit[i]  = nF + nG > 0. ? nG/(nF + nG) : 0.;
      egsFit[i] = nF + nG > 0. && sG > 0. ? r3.efGS/sG/(nF + nG) : 0.;
    }

    printf("%3.0f-%-5.0f %.3f+-%.3f(%4.1f) %.3f+-%.3f(%4.1f) %.3f+-%.3f(%4.1f) %.3f   | %.2f+-%.2f  %.2f | fit 0-%.1f\n",
           lo, hi, p2n[i], e2n[i], rN.chi2, p2g[i], e2g[i], rU.chi2, p3[i], e3[i], r3.chi2, truth[i],
           gsFit[i], egsFit[i], gsNat[i], hiFit);

    drawFit(d05, rN, false, lo, hi, (cMultSigma > 0. ? TString(Form("b / c / light, c weight #pm %.0f%%, natural g#rightarrowb#bar{b}", 100.*cMultSigma)) : TString(Form("%s, natural g#rightarrowb#bar{b} share", nomModelLabel()))).Data(),
            Form("%s/ptRelFit_%s_naturalGS_jetPt%.0f-%.0f.pdf", outDir, clSplit ? "bCLight" : "2tpl", lo, hi), hiFit, p2n[i], e2n[i]);
    if(clSplit) drawFit(d05, rU, false, lo, hi, "2 templates b / light+c, natural g#rightarrowb#bar{b} share",
            Form("%s/ptRelFit_2tpl_naturalGS_jetPt%.0f-%.0f.pdf", outDir, lo, hi), hiFit, p2g[i], e2g[i]);
    else drawFit(d05, rU, false, lo, hi, Form("%s, g#rightarrowb#bar{b} share + 0.175", nomModelLabel()),
            Form("%s/ptRelFit_2tpl_GSplus0p175_jetPt%.0f-%.0f.pdf", outDir, lo, hi), hiFit, p2g[i], e2g[i]);
    drawFit(d05, r3, true, lo, hi, gsTplLabel().Data(),
            Form("%s/ptRelFit_%s_jetPt%.0f-%.0f.pdf", outDir, gsTplTag(), lo, hi), hiFit, p3[i], e3[i]);
  }

  // ---- results file (nominal smearing only), on ptEdges, for the b-jet chain ----
  if(axisSigma == axisSigmaNominal && !clSplit){
    gSystem->mkdir(gSystem->DirName(outRootColl), kTRUE);
    TFile *fo = TFile::Open(outRootColl, "recreate");
    auto book = [&](const char *name, const char *title, const double *v, const double *e){
      TH1D *h = new TH1D(name, Form("%s;#it{p}_{T}^{jet} [GeV];b purity", title), NPt, ptEdges);
      for(int i = 0; i < NPt; i++){ h->SetBinContent(i+1, v[i]); h->SetBinError(i+1, e ? e[i] : 0.); }
      h->Write(); };
    double zero[NPt] = {0};
    book("h_bPurity_2tpl_naturalGS",   "2 templates, natural bGS share", p2n, e2n);
    book("h_bPurity_2tpl_GSplus0p175", "2 templates, bGS share + 0.175 (nominal)", p2g, e2g);
    book(Form("h_bPurity_%s", gsTplTag()), gsTplLabel().Data(), p3, e3);
    book("h_bPurity_truth",            "PYTHIA truth", truth, zero);
    book("h_bGSShare_fit",             "fitted bGS share of b (3 templates)", gsFit, egsFit);
    book("h_bGSShare_nat",             "natural bGS share of b (PYTHIA)", gsNat, zero);
    TNamed info("info", Form("pp %s, ptRel template fits per jet-pT window, fit 0 to the light+c %.2f quantile, purity over 0-5 GeV; "
                              "axis smearing sigma %.4f (<0: none). data: %s. templates: %s",
                              collLabel(), lcTailQuantileNominal, axisSigma, gSystem->BaseName(dataPath), gSystem->BaseName(mcPath)));
    info.Write(); fo->Close();
    printf("written %s\n", outRootColl.Data());
  }

  // ---- summary: purity vs jet pT ------------------------------------------
  {
    TCanvas *c = new TCanvas("cSum", "", 800, 700);
    c->SetLeftMargin(0.14); c->SetBottomMargin(0.13); c->SetRightMargin(0.04); c->SetTopMargin(0.06);
    TH1F *fr = c->DrawFrame(ptEdges[0], 0., ptEdges[NPt], 1.0);
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]");
    fr->GetYaxis()->SetTitle("b-jet purity");
    fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.048);
    fr->GetXaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetLabelSize(0.040);

    TGraphErrors *gN = new TGraphErrors(NPt, x, p2n, ex, e2n);
    TGraphErrors *gU = new TGraphErrors(NPt, x, p2g, ex, e2g);
    TGraphErrors *g3 = new TGraphErrors(NPt, x, p3,  ex, e3);
    double zero[NPt] = {0};
    TGraphErrors *gT = new TGraphErrors(NPt, x, truth, ex, zero);
    // unfitted windows: no data point (the MC truth stays, it exists there)
    for(int i = NPt-1; i >= 0; i--) if(!fitted[i]){ gN->RemovePoint(i); gU->RemovePoint(i); g3->RemovePoint(i); }
    drawUnderflowBand(0., 1.0, 0.05);
    auto sty = [](TGraphErrors *g, const char *hex, int m){ int col = TColor::GetColor(hex);
      g->SetLineColor(col); g->SetMarkerColor(col); g->SetMarkerStyle(m); g->SetMarkerSize(1.3); g->SetLineWidth(2); };
    sty(gN, "#D55E00", markFilledCircle);
    sty(gU, "#0072B2", markFilledSquare);
    sty(g3, "#009E73", markFilledDiamond);
    sty(gT, "#000000", markOpenCircle);
    gT->Draw("P same"); gU->Draw("P same"); g3->Draw("P same"); gN->Draw("P same");

    // upper right is empty (purities stay below ~0.7, errors included)
    TLegend *leg = makeLegend(0.45, 0.74, 0.95, 0.93, 0.032);
    leg->AddEntry(gN, (cMultSigma > 0. ? TString(Form("b / c / light, c weight #pm %.0f%%, natural g#rightarrowb#bar{b}", 100.*cMultSigma)) : TString(Form("%s, natural g#rightarrowb#bar{b} share", nomModelLabel()))).Data(), "lp");
    leg->AddEntry(gU, clSplit ? "2 templates b / light+c, natural g#rightarrowb#bar{b} share" : Form("%s, g#rightarrowb#bar{b} share + 0.175", nomModelLabel()), "lp");
    leg->AddEntry(g3, "3 templates, g#rightarrowb#bar{b} share free", "lp");
    leg->AddEntry(gT, "PYTHIA truth", "p");
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040);
    la.DrawLatex(0.18, 0.87, Form("pp 5.02 TeV, %s", collLabel()));
    la.SetTextSize(0.032);
    la.DrawLatex(0.18, 0.82, Form("fit from %.0f GeV to the light+c %.0f%% quantile", fitLo, 100*lcTailQuantileNominal));
    if(axisLabel != "") la.DrawLatex(0.18, 0.70, axisLabel);
    savePdfTight(c, Form("%s/bPurity_vsJetPt.pdf", outDir));
    delete c;
  }

  // ---- clSplit: fitted vs MC c share of the non-b jets ------------------------
  if(clSplit){
    TCanvas *c = new TCanvas("cCS", "", 800, 700);
    c->SetLeftMargin(0.14); c->SetBottomMargin(0.13); c->SetRightMargin(0.04); c->SetTopMargin(0.06);
    TH1F *fr = c->DrawFrame(ptEdges[0], 0., ptEdges[NPt], 1.4);
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]");
    fr->GetYaxis()->SetTitle("c share of non-b jets, c / (c + light)");
    fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.044);
    fr->GetXaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetLabelSize(0.040);
    double zero[NPt] = {0};
    TGraphErrors *gF = new TGraphErrors(NPt, x, rcFit, ex, ercFit), *gM = new TGraphErrors(NPt, x, rcMC, ex, zero);
    for(int i = NPt-1; i >= 0; i--) if(!fitted[i]){ gF->RemovePoint(i); gM->RemovePoint(i); }
    drawUnderflowBand(0., 1.4, 0.05);
    auto sty = [](TGraphErrors *g, const char *hex, int m){ int col = TColor::GetColor(hex);
      g->SetLineColor(col); g->SetMarkerColor(col); g->SetMarkerStyle(m); g->SetMarkerSize(1.3); g->SetLineWidth(2); };
    sty(gF, "#D55E00", markFilledCircle); sty(gM, "#000000", markOpenCircle);
    TLine *l1 = new TLine(ptEdges[0], 1., ptEdges[NPt], 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray+2); l1->Draw();
    gM->Draw("P same"); gF->Draw("P same");
    TLegend *leg = makeLegend(0.50, 0.80, 0.95, 0.93, 0.034);
    leg->AddEntry(gF, cMultSigma > 0. ? Form("fit, b / c / light, c weight #pm %.0f%% constraint", 100.*cMultSigma) : "fit, 3 templates b / c / light", "lp");
    leg->AddEntry(gM, "PYTHIA, inside light+c", "p");
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040);
    la.DrawLatex(0.18, 0.87, Form("pp 5.02 TeV, %s", collLabel()));
    savePdfTight(c, Form("%s/cShare_vsJetPt.pdf", outDir));
    delete c;
  }

  // ---- summary: fitted vs natural bGS share --------------------------------
  {
    TCanvas *c = new TCanvas("cGS", "", 800, 700);
    c->SetLeftMargin(0.14); c->SetBottomMargin(0.13); c->SetRightMargin(0.04); c->SetTopMargin(0.06);
    TH1F *fr = c->DrawFrame(ptEdges[0], 0., ptEdges[NPt], 0.8);
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]");
    fr->GetYaxis()->SetTitle("g#rightarrowb#bar{b} share of b jets");
    fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.048);
    fr->GetXaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetLabelSize(0.040);
    double zero[NPt] = {0}, up[NPt];
    for(int i = 0; i < NPt; i++) up[i] = TMath::Min(1., gsNat[i] + 0.175);
    TGraphErrors *gF = new TGraphErrors(NPt, x, gsFit, ex, egsFit);
    TGraphErrors *gNt = new TGraphErrors(NPt, x, gsNat, ex, zero);
    TGraphErrors *gUp = new TGraphErrors(NPt, x, up, ex, zero);
    for(int i = NPt-1; i >= 0; i--) if(!fitted[i]) gF->RemovePoint(i);
    drawUnderflowBand(0., 0.8, 0.04);
    auto sty = [](TGraphErrors *g, const char *hex, int m){ int col = TColor::GetColor(hex);
      g->SetLineColor(col); g->SetMarkerColor(col); g->SetMarkerStyle(m); g->SetMarkerSize(1.3); g->SetLineWidth(2); };
    sty(gF, "#009E73", markFilledDiamond);
    sty(gNt, "#000000", markOpenCircle);
    sty(gUp, "#0072B2", markOpenSquare);
    gNt->Draw("P same"); gUp->Draw("P same"); gF->Draw("P same");
    TLegend *leg = makeLegend(0.17, 0.70, 0.94, 0.86, 0.034);
    leg->AddEntry(gF, "fitted (3 templates)", "lp");
    leg->AddEntry(gNt, "PYTHIA natural", "p");
    leg->AddEntry(gUp, "natural + 0.175 (bGS_multiplier = 1.175)", "p");
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040);
    la.DrawLatex(0.18, 0.885, Form("pp 5.02 TeV, %s", collLabel()));
    savePdfTight(c, Form("%s/bGSShare_vsJetPt.pdf", outDir));
    delete c;
  }

  printf("\nfigures written to %s\n", outDir);
}
