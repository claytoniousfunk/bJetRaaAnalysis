// Unfold the pp calo-jet data spectrum with the PYTHIA calo response, and show
// what the unfolding does to it: unfolded / measured vs jet pT.
//
// RESPONSE. PYTHIA dijet, calo jets, manual AK4Calo JEC, pThat-weighted: the
// even and odd halves of 2026-09-22 added together (the full sample -- the
// "full" file of that date predates the pThat-correlation-cut fix). Bayesian
// (D'Agostini) unfolding, nominal 2 iterations: the minimum-MSE choice of the
// tilt:0.5 closure test (unfoldClosureTest.C), where it closes to ~1%.
//
//   - Misses are included: unmatched gen jets are added to the truth, so the
//     unfolded spectrum is corrected for jets that were not reconstructed.
//   - Fakes are NOT included. pp PYTHIA has no genuine fakes, and the
//     unmatched-reco histogram is where the few very heavy events sit (they are
//     filled before the pThat-correlation filter in PYTHIA_scan_response.C);
//     folding them in would stamp their spikes (~230, ~300 GeV) onto the data.
//   - Reco floor 50 GeV: the data start there, so response entries with reco
//     below 50 are removed. Jets that migrate below the floor then count as
//     inefficiency, which is what they are for this measurement.
//
// DATA, both unfolded with the same response:
//   MinBias   the manual-JEC pp MinBias scan alone (2026-09-21, 2.8e8 events).
//             Same energy scale as the response. <2% statistics to 150 GeV,
//             5% at 150-200, ~12% at 200-250.
//   stitched  that MinBias spliced to the 2026-09-15 pp Jet80 / Jet100 scans at
//             pp's own validated thresholds (70 / 90 GeV), exactly as
//             stitchSpectra_caloJets.C builds pp. CAVEAT: those trigger scans
//             still take the forest jtpt, which corrects calo jets with the AK4PF
//             payload and sits 20-40% below the manual AK4Calo scale. Above the
//             splice this spectrum is on a different scale from the response,
//             so its correction there measures the scale mismatch, not the
//             unfolding. It is shown next to MinBias to make that visible;
//             rescan the pp triggers with useManualJEC to fix it.
//
// Reference curve: the MC's own truth / reco (with the same floor and misses),
// i.e. the correction the unfolding would apply to a spectrum shaped like PYTHIA.
//
// Figures (figures/unfoldTest/):
//   unfold_ppData_caloJets_MinBias.pdf    spectra + unfolded/measured, N=1..4
//   unfold_ppData_caloJets_stitched.pdf   same for the stitched spectrum
//   unfold_ppData_caloJets_effect.pdf     unfolded/measured at N=2, both inputs
//
// Usage: root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                          gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
//                     'unfoldppData_caloJets.C'
// Run from: src/unfoldTest/

#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "../../headers/functions/triggerStitch.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TColor.h"
#include "TMatrixD.h"
#include <cstdio>
#include <vector>

const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *mcDir = "rootFiles/scanningOuput/PYTHIA/";
const char *mcEven = "PYTHIA_DiJet_response_caloJets_manualJEC_evenEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-22.root";
const char *mcOdd  = "PYTHIA_DiJet_response_caloJets_manualJEC_oddEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-22.root";
const char *ppMB   = "rootFiles/scanningOuput/pp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-21.root";
const char *ppTrigFmt = "rootFiles/scanningOuput/pp/pp_HighEGJet_caloJets_%sHLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-15.root";
const char *thrFile = "src/newFractionCalculation/rootFiles/JetsPerZ/triggerThresholds_caloJets.txt";
const char *outDir  = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/unfoldTest/";

const double recoFloor    = 50.;
const double minBiasFloor = 50.;
const double overlapWidth = 40.;   // as stitchSpectra_caloJets.C
const double ptCeiling    = 500.;
const int    nIterNominal = 2;
const int    nIterMax     = 4;
const double xLo = 50., xHi = 400.;

int cbBlue()   { return TColor::GetColor("#0072B2"); }
int cbVermil() { return TColor::GetColor("#D55E00"); }
int cbGreen()  { return TColor::GetColor("#009E73"); }
int cbOrange() { return TColor::GetColor("#E69F00"); }

static TH1* getH(TFile *f, const char *name)
{
  TH1 *h = nullptr; f->GetObject(name, h);
  if(!h) printf("ERROR: %s missing in %s\n", name, f->GetName());
  return h;
}

// zero every bin whose centre is below xMin (1D) -- the data floor
static void zeroBelow(TH1D *h, double xMin)
{
  for(int b = 0; b <= h->GetNbinsX(); b++)
    if(h->GetXaxis()->GetBinCenter(b) < xMin){ h->SetBinContent(b, 0.); h->SetBinError(b, 0.); }
}

// unfold h_data N = 1..nIterMax times; returns unfolded[N] (index 0 = measured)
static std::vector<TH1D*> unfoldAll(RooUnfoldResponse &resp, TH1D *h_data, const char *tag)
{
  std::vector<TH1D*> out(nIterMax + 1, nullptr);
  out[0] = (TH1D*) h_data->Clone(Form("meas_%s", tag)); out[0]->SetDirectory(nullptr);
  RooUnfoldBayes unfold(&resp, h_data, 1);
  unfold.SetVerbose(0);
  for(int n = 1; n <= nIterMax; n++){
    unfold.SetIterations(n);
    TH1D *h = (TH1D*) unfold.Hunfold();
    h->SetName(Form("unf_%s_N%d", tag, n)); h->SetDirectory(nullptr);
    TMatrixD cov = unfold.Eunfold();
    for(int b = 1; b <= h->GetNbinsX(); b++){ double v = cov(b-1, b-1); h->SetBinError(b, v > 0. ? sqrt(v) : 0.); }
    out[n] = h;
  }
  return out;
}

static TH1D* ratioOf(TH1D *num, TH1D *den, const char *name)
{
  TH1D *r = (TH1D*) num->Clone(name); r->SetDirectory(nullptr);
  for(int b = 1; b <= r->GetNbinsX(); b++){
    double n = num->GetBinContent(b), d = den->GetBinContent(b);
    if(d > 0. && n > 0.){
      r->SetBinContent(b, n/d);
      // unfolded errors are correlated with the measured ones; quote the
      // measured relative error, which is what the statistics support
      r->SetBinError(b, (n/d) * den->GetBinError(b)/d);
    }
    else { r->SetBinContent(b, 0.); r->SetBinError(b, 0.); }
  }
  return r;
}

// The correction is quoted in these wider bins: in 5 GeV bins the sparse
// measured spectrum fluctuates while the unfolded one is smooth, so a bin-by-bin
// ratio shows measured-bin noise, not the effect of the unfolding.
const double wideEdges[] = {50, 60, 70, 80, 100, 120, 150, 200, 250, 300, 400};
const int    nWide = sizeof(wideEdges)/sizeof(double) - 1;

static TH1D* wide(TH1D *h, const char *name)
{
  TH1D *r = (TH1D*) h->Rebin(nWide, name, wideEdges);   // new histogram
  r->SetDirectory(nullptr);
  return r;
}

static TH1D* wideRatio(TH1D *num, TH1D *den, const char *name)
{
  TH1D *n = wide(num, Form("%s_n", name)), *d = wide(den, Form("%s_d", name));
  TH1D *r = ratioOf(n, d, name);
  delete n; delete d;
  return r;
}

static void drawOne(std::vector<TH1D*> &u, TH1D *corrMC, const char *label, const char *note,
                    double splice, const char *outPath)
{
  TCanvas *c = new TCanvas(Form("c_%s", label), "", 700, 800);
  TPad *up = new TPad(Form("up_%s", label), "", 0, 0.40, 1, 1);
  TPad *dn = new TPad(Form("dn_%s", label), "", 0, 0, 1, 0.40);
  up->SetLeftMargin(0.16); dn->SetLeftMargin(0.16);
  up->SetRightMargin(0.04); dn->SetRightMargin(0.04);
  up->SetTopMargin(0.12); up->SetBottomMargin(0.);
  dn->SetTopMargin(0.);   dn->SetBottomMargin(0.28);
  up->SetLogy(); up->Draw(); dn->Draw();

  up->cd();
  TH1D *m = (TH1D*) u[0]->Clone(Form("dm_%s", label));
  TH1D *f = (TH1D*) u[nIterNominal]->Clone(Form("df_%s", label));
  m->SetStats(0); m->SetTitle("");
  m->GetXaxis()->SetRangeUser(xLo, xHi);
  m->GetYaxis()->SetTitle("counts");
  m->GetYaxis()->SetTitleSize(0.055); m->GetYaxis()->SetTitleOffset(1.30); m->GetYaxis()->SetLabelSize(0.045);
  m->SetLineColor(kBlack); m->SetLineWidth(2); m->SetLineStyle(2);
  f->SetLineColor(cbVermil()); f->SetLineWidth(3);
  m->Draw("hist");
  f->Draw("hist same");
  TLegend *leg = new TLegend(0.55, 0.70, 0.94, 0.86);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.042);
  leg->AddEntry(m, "measured", "l");
  leg->AddEntry(f, Form("unfolded, %d iterations", nIterNominal), "l");
  leg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.048);
  la.DrawLatex(0.16, 0.925, Form("pp 5.02 TeV, calo jets: %s", label));
  la.SetTextSize(0.036);
  la.DrawLatex(0.16, 0.895, note);

  dn->cd();
  TH1F *fr = dn->DrawFrame(xLo, 0.5, xHi, 1.25);
  fr->GetXaxis()->SetTitle("jet #it{p}_{T} [GeV]");
  fr->GetYaxis()->SetTitle("unfolded / measured");
  fr->GetXaxis()->SetTitleSize(0.085); fr->GetXaxis()->SetLabelSize(0.075); fr->GetXaxis()->SetTitleOffset(1.20);
  fr->GetYaxis()->SetTitleSize(0.075); fr->GetYaxis()->SetLabelSize(0.075); fr->GetYaxis()->SetTitleOffset(0.95);
  fr->GetYaxis()->SetNdivisions(505);
  TLine one; one.SetLineStyle(7); one.SetLineColor(kGray+1); one.DrawLine(xLo, 1., xHi, 1.);
  if(splice > 0.){ TLine s; s.SetLineStyle(3); s.SetLineColor(kGray+2); s.DrawLine(splice, 0.5, splice, 1.25); }

  // upper left is empty: the correction is below 1 and rises with pT
  TLegend *l2 = new TLegend(0.19, 0.66, 0.70, 0.97);
  l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.058); l2->SetNColumns(3);
  const int col[5] = {0, (int)kGray+1, cbVermil(), cbBlue(), cbGreen()};
  for(int n = 1; n <= nIterMax; n++){
    TH1D *r = wideRatio(u[n], u[0], Form("r_%s_%d", label, n));
    r->SetLineColor(col[n]); r->SetMarkerColor(col[n]);
    r->SetLineWidth(n == nIterNominal ? 3 : 1);
    r->GetXaxis()->SetRangeUser(xLo, xHi);
    r->Draw(n == nIterNominal ? "E1 same" : "hist same");
    l2->AddEntry(r, Form("N = %d", n), "l");
  }
  TH1D *mc = corrMC;
  mc->SetLineColor(kBlack); mc->SetLineStyle(2); mc->SetLineWidth(2);
  mc->Draw("hist same");
  l2->AddEntry(mc, "PYTHIA", "l");
  l2->Draw();

  c->SaveAs(outPath);
  delete c;
}

void unfoldppData_caloJets()
{
  gSystem->mkdir(outDir, kTRUE);

  // ---- response: full pThat-weighted sample = even + odd ---------------------
  TFile *fe = TFile::Open(Form("%s/%s%s", repo, mcDir, mcEven));
  TFile *fo = TFile::Open(Form("%s/%s%s", repo, mcDir, mcOdd));
  if(!fe || fe->IsZombie() || !fo || fo->IsZombie()){ printf("ERROR: cannot open the PYTHIA halves\n"); return; }
  TH2D *resp2D = (TH2D*) getH(fe, "h_matchedRecoJetPt_genJetPt_allJets");
  TH2D *resp2Do= (TH2D*) getH(fo, "h_matchedRecoJetPt_genJetPt_allJets");
  TH1D *miss   = (TH1D*) getH(fe, "h_unmatchedGenJetPt");
  TH1D *missO  = (TH1D*) getH(fo, "h_unmatchedGenJetPt");
  if(!resp2D || !resp2Do || !miss || !missO) return;
  resp2D = (TH2D*) resp2D->Clone("resp2D"); resp2D->SetDirectory(nullptr); resp2D->Add(resp2Do);
  miss   = (TH1D*) miss  ->Clone("miss");   miss  ->SetDirectory(nullptr); miss  ->Add(missO);

  // truth: every gen jet (matched + missed), BEFORE the reco floor is applied
  TH1D *truth = resp2D->ProjectionY("truth", 1, resp2D->GetNbinsX());
  truth->SetDirectory(nullptr);
  truth->Add(miss);

  // reco floor: matched jets reconstructed below 50 GeV become inefficiency
  for(int ix = 0; ix <= resp2D->GetNbinsX(); ix++)
    if(resp2D->GetXaxis()->GetBinCenter(ix) < recoFloor)
      for(int iy = 0; iy <= resp2D->GetNbinsY() + 1; iy++){ resp2D->SetBinContent(ix, iy, 0.); resp2D->SetBinError(ix, iy, 0.); }
  TH1D *meas = resp2D->ProjectionX("measMC", 1, resp2D->GetNbinsY());
  meas->SetDirectory(nullptr);

  RooUnfoldResponse resp(meas, truth, resp2D, "resp_pp_calo", "PYTHIA calo response");

  // MC reference: the correction a PYTHIA-shaped spectrum would receive
  TH1D *corrMC = wideRatio(truth, meas, "corrMC");
  for(int b = 1; b <= corrMC->GetNbinsX(); b++) corrMC->SetBinError(b, 0.);

  // ---- data: MinBias alone ----------------------------------------------------
  TFile *fmb = TFile::Open(Form("%s/%s", repo, ppMB));
  if(!fmb || fmb->IsZombie()){ printf("ERROR: cannot open %s\n", ppMB); return; }
  { TH1D *g = nullptr; fmb->GetObject("h_nEventsNoJetTrigSel", g);
    if(g && g->GetMean() > 0.5){ printf("ERROR: the pp MinBias scan is jet-triggered\n"); return; } }
  TH1D *hMB = (TH1D*) getH(fmb, "h_inclRecoJetPt");
  if(!hMB) return;
  hMB = (TH1D*) hMB->Clone("dataMB"); hMB->SetDirectory(nullptr);
  zeroBelow(hMB, recoFloor);

  // ---- data: stitched, as stitchSpectra_caloJets.C builds pp ------------------
  std::map<TString, double> thr = stitchReadThresholds(Form("%s/%s", repo, thrFile));
  if(!thr.count("pp/inclusive/Jet80") || !thr.count("pp/inclusive/Jet100")){ printf("ERROR: pp thresholds missing\n"); return; }
  TFile *f80  = TFile::Open(Form("%s/%s", repo, Form(ppTrigFmt, "Jet80")));
  TFile *f100 = TFile::Open(Form("%s/%s", repo, Form(ppTrigFmt, "Jet100")));
  if(!f80 || f80->IsZombie() || !f100 || f100->IsZombie()){ printf("ERROR: cannot open the pp trigger scans\n"); return; }
  TH1D *h80  = (TH1D*) getH(f80,  "h_inclRecoJetPt");
  TH1D *h100 = (TH1D*) getH(f100, "h_inclRecoJetPt");
  if(!h80 || !h100) return;
  std::vector<StitchSample> s = {
    {"MinBias", minBiasFloor,                 (TH1D*) fmb->Get("h_inclRecoJetPt"), 0.},
    {"Jet80",   thr["pp/inclusive/Jet80"],    h80,  0.},
    {"Jet100",  thr["pp/inclusive/Jet100"],   h100, 0.}
  };
  printf("\n  pp stitch: MinBias from %.0f, Jet80 from %.0f, Jet100 from %.0f GeV\n",
         minBiasFloor, thr["pp/inclusive/Jet80"], thr["pp/inclusive/Jet100"]);
  TH1D *hST = stitchTriggerSamples(s, "dataStitched", overlapWidth, ptCeiling, true);
  if(!hST) return;
  zeroBelow(hST, recoFloor);
  const double splice = thr["pp/inclusive/Jet80"];

  // ---- unfold -------------------------------------------------------------------
  std::vector<TH1D*> uMB = unfoldAll(resp, hMB, "MinBias");
  std::vector<TH1D*> uST = unfoldAll(resp, hST, "stitched");

  // ---- table --------------------------------------------------------------------
  TH1D *cMB = wideRatio(uMB[nIterNominal], uMB[0], "corrMB");
  TH1D *cST = wideRatio(uST[nIterNominal], uST[0], "corrST");
  TH1D *wMB = wide(hMB, "wMB");
  printf("\n  unfolded / measured, %d iterations (misses included, no fakes, reco floor %.0f GeV)\n", nIterNominal, recoFloor);
  printf("  %-9s | %9s %9s | %9s | %s\n", "pT", "MinBias", "stitched", "PYTHIA", "MinBias stat");
  for(int b = 1; b <= nWide; b++){
    double n = wMB->GetBinContent(b);
    printf("  %3.0f-%-5.0f | %9.3f %9.3f | %9.3f | %5.1f%%%s\n", wideEdges[b-1], wideEdges[b],
           cMB->GetBinContent(b), cST->GetBinContent(b), corrMC->GetBinContent(b),
           n > 0 ? 100./sqrt(n) : 0., wideEdges[b-1] >= splice ? "   (stitched: trigger, forest-JEC scale)" : "");
  }

  // ---- figures ------------------------------------------------------------------
  drawOne(uMB, corrMC, "MinBias", "manual-JEC MinBias only (same energy scale as the response)", -1.,
          Form("%sunfold_ppData_caloJets_MinBias.pdf", outDir));
  drawOne(uST, corrMC, "stitched", Form("MinBias + Jet80 + Jet100; above %.0f GeV the triggers are on the forest-JEC scale", splice),
          splice, Form("%sunfold_ppData_caloJets_stitched.pdf", outDir));

  {
    TCanvas *c = new TCanvas("c_effect", "", 700, 600);
    c->SetLeftMargin(0.14); c->SetRightMargin(0.04); c->SetTopMargin(0.10); c->SetBottomMargin(0.13);
    TH1F *fr = c->DrawFrame(xLo, 0.5, xHi, 1.25);
    fr->GetXaxis()->SetTitle("jet #it{p}_{T} [GeV]");
    fr->GetYaxis()->SetTitle(Form("unfolded / measured  (%d iterations)", nIterNominal));
    fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
    fr->GetYaxis()->SetTitleOffset(1.25);
    TLine one; one.SetLineStyle(7); one.SetLineColor(kGray+1); one.DrawLine(xLo, 1., xHi, 1.);
    TLine sp; sp.SetLineStyle(3); sp.SetLineColor(kGray+2); sp.DrawLine(splice, 0.5, splice, 1.25);
    cMB->SetLineColor(cbBlue());   cMB->SetMarkerColor(cbBlue());   cMB->SetMarkerStyle(20); cMB->SetMarkerSize(0.8);
    cST->SetLineColor(cbVermil()); cST->SetMarkerColor(cbVermil()); cST->SetMarkerStyle(21); cST->SetMarkerSize(0.8);
    TH1D *mc = (TH1D*) corrMC->Clone("mc_eff"); mc->SetLineColor(kBlack); mc->SetLineStyle(2); mc->SetLineWidth(2);
    cMB->GetXaxis()->SetRangeUser(xLo, 299.);   // MinBias runs out of statistics above
    mc->Draw("hist same");
    cST->Draw("E1 same");
    cMB->Draw("E1 same");
    TLegend *leg = new TLegend(0.17, 0.70, 0.70, 0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.040);
    leg->AddEntry(cMB, "MinBias only (manual JEC)", "lp");
    leg->AddEntry(cST, "stitched (triggers on forest JEC)", "lp");
    leg->AddEntry(mc,  "PYTHIA truth / reco", "l");
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.045);
    la.DrawLatex(0.14, 0.925, "pp 5.02 TeV, calo jets: effect of unfolding");
    c->SaveAs(Form("%sunfold_ppData_caloJets_effect.pdf", outDir));
    delete c;
  }
  printf("\n  figures in %s\n", outDir);
}
