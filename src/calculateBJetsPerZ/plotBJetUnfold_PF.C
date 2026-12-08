// plotBJetUnfold_PF.C  (2026-12-07)
//
// Measured (muon-tagged x purity) and unfolded b-jet spectra, dN/dpT in counts per GeV, with
// unfolded / measured below, one column per system, reported range only (80-300 GeV), CMS style
// (user: "remake figure 25 to modern style standards"; replaces the chain's own figures
// unfold_PFJets_pp_measuredVsUnfolded*.pdf and bJetUnfold_<class>.pdf in the AN).
//   which = "main": pp and 0-10%                  (AN fig:bUnfold)
//           "app" : 50-80%, 30-50%, 10-30%        (AN fig:bUnfoldApp)
//           "all" : pp and the four classes, peripheral to central
// Inputs (tag default the 7-bin nominal _csvV2_2D7bins_nIterOpt):
//   pp   h_bJetPt_measured, h_bJetPt_unfolded (already per GeV) of unfoldedBJetSpectrum_PFJets_pp<tag>.root
//   PbPb bJetPt_meas_C<i>, bJetPt_unf_C<i> (counts, divided by the bin width here) of
//        bJetChain_PFJets_PbPb_dedicatedPurity<tag>.root
// Error bars: statistical (measured: counts and purity fit; unfolded: propagated by RooUnfold).
// The ratio carries the unfolded error only (same events). N = the nominal N_opt per system.
// Output: figures/bJetSpectra/bJetUnfold_<which>_PF<tag>.pdf
// Run from src/calculateBJetsPerZ/:  root -l -b -q 'plotBJetUnfold_PF.C("main")'

#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/divideByBinwidth.h"

void plotBJetUnfold_PF(TString which = "main", TString tag = "_csvV2_2D7bins_nIterOpt", double xLo = 80., double xHi = 300.)
{
  initPlotStyle(); gStyle->SetOptStat(0); gStyle->SetEndErrorSize(0);
  const TString base = "../../";
  TFile *fpp = TFile::Open(base + "rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp" + tag + ".root");
  TFile *fAA = TFile::Open(base + "rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity" + tag + ".root");
  if(!fpp || !fAA){ printf("ERROR: input missing\n"); return; }

  // system index: 0 pp, 1..4 = C1..C4 (0-10 ... 50-80%)
  std::vector<int> sys;
  if(which == "main") sys = {0, 1};
  else if(which == "app") sys = {4, 3, 2};
  else sys = {0, 4, 3, 2, 1};
  const char *lab[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const int nIt[5] = {2, 2, 2, 2, 1};   // nominal N_opt (bJetUnfoldExt.h, BJET_NITER=opt, 80-300 GeV)
  const int nC = sys.size();

  TH1D *hm[5] = {nullptr}, *hu[5] = {nullptr}, *hr[5] = {nullptr};
  for(int s : sys){
    TH1D *m = (TH1D*) (s == 0 ? fpp->Get("h_bJetPt_measured") : fAA->Get(Form("bJetPt_meas_C%d", s)));
    TH1D *u = (TH1D*) (s == 0 ? fpp->Get("h_bJetPt_unfolded") : fAA->Get(Form("bJetPt_unf_C%d", s)));
    if(!m || !u){ printf("ERROR: spectra missing for %s\n", lab[s]); return; }
    hm[s] = (TH1D*) m->Clone(Form("m_%d", s)); hu[s] = (TH1D*) u->Clone(Form("u_%d", s));
    hm[s]->SetDirectory(nullptr); hu[s]->SetDirectory(nullptr);
    if(s > 0){ divideByBinwidth(hm[s]); divideByBinwidth(hu[s]); }
    hr[s] = (TH1D*) hu[s]->Clone(Form("r_%d", s)); hr[s]->SetDirectory(nullptr);
    printf("%-12s unfolded / measured:", lab[s]);
    for(int b = 1; b <= hr[s]->GetNbinsX(); b++){
      const double lo = hr[s]->GetBinLowEdge(b), hi = lo + hr[s]->GetBinWidth(b), d = hm[s]->GetBinContent(b);
      const bool in = lo > xLo - 1e-6 && hi < xHi + 1e-6;
      if(!in || d <= 0.){ for(TH1D *h : {hm[s], hu[s], hr[s]}){ h->SetBinContent(b, -999.); h->SetBinError(b, 0.); } continue; }
      hr[s]->SetBinContent(b, hu[s]->GetBinContent(b)/d); hr[s]->SetBinError(b, hu[s]->GetBinError(b)/d);
      printf("  %3.0f-%3.0f %.3f", lo, hi, hr[s]->GetBinContent(b));
    }
    printf("\n");
    styleH(hm[s], "#0072B2", markOpenSquare, 1.7); styleH(hu[s], hexData, markFilledCircle, 1.6); styleH(hr[s], hexData, markFilledCircle, 1.6);
    for(TH1D *h : {hm[s], hu[s], hr[s]}) h->SetLineWidth(2);
  }
  double rMax = 0., rMin = 1e9;   // one ratio range for every column
  for(int s : sys) for(int b = 1; b <= hr[s]->GetNbinsX(); b++) if(hr[s]->GetBinContent(b) > 0.){
    rMax = TMath::Max(rMax, hr[s]->GetBinContent(b) + hr[s]->GetBinError(b)); rMin = TMath::Min(rMin, hr[s]->GetBinContent(b) - hr[s]->GetBinError(b)); }
  rMax = 0.2*TMath::Ceil(5.*(rMax + 0.05)); rMin = TMath::Max(0., 0.2*TMath::Floor(5.*(rMin - 0.05)));

  // one column per system: spectrum (log y) over the ratio, each with its own y axis
  const int colW = 560, H = 760;
  TCanvas *c = new TCanvas("cBU", "", nC*colW, H);
  const double split = 0.34, lm = 0.20, rm = 0.04, tm = 0.10, bm = 0.32;   // ratio pad: bm of its own height
  for(int i = 0; i < nC; i++){
    const int s = sys[i];
    const double x1 = double(i)/nC, x2 = double(i + 1)/nC;
    c->cd();
    TPad *pt = new TPad(Form("pt%d", i), "", x1, split, x2, 1.), *pb = new TPad(Form("pb%d", i), "", x1, 0., x2, split);
    pt->SetMargin(lm, rm, 0.015, tm); pb->SetMargin(lm, rm, bm, 0.02); pt->SetLogy();
    pt->Draw(); pb->Draw();

    pt->cd();
    double yMin = 1e30, yMax = 0.;
    for(TH1D *h : {hm[s], hu[s]}) for(int b = 1; b <= h->GetNbinsX(); b++) if(h->GetBinContent(b) > 0.){ yMin = TMath::Min(yMin, h->GetBinContent(b)); yMax = TMath::Max(yMax, h->GetBinContent(b)); }
    TH1F *f = pt->DrawFrame(xLo, 0.3*yMin, xHi, 12.*yMax);
    f->GetXaxis()->SetLabelSize(0); f->GetXaxis()->SetTickLength(0.03);
    f->GetYaxis()->SetTitle("d#it{N}/d#it{p}_{T} [GeV^{-1}]");
    f->GetYaxis()->SetTitleSize(0.062); f->GetYaxis()->SetLabelSize(0.055); f->GetYaxis()->SetTitleOffset(1.45);
    hm[s]->Draw("E1 X0 same"); hu[s]->Draw("E1 X0 same");
    TLatex la; la.SetNDC(); la.SetTextFont(42);
    if(i == 0){
      la.SetTextFont(62); la.SetTextSize(0.068); la.DrawLatex(lm, 1. - tm + 0.025, "CMS");
      la.SetTextFont(52); la.SetTextSize(0.055); la.DrawLatex(lm + 0.15, 1. - tm + 0.025, "Internal");
    }
    if(i == nC - 1){ la.SetTextFont(42); la.SetTextSize(0.050); la.SetTextAlign(31); la.DrawLatex(1. - rm, 1. - tm + 0.025, "#sqrt{#it{s}_{NN}} = 5.02 TeV"); la.SetTextAlign(11); }
    la.SetTextFont(42); la.SetTextSize(0.060); la.DrawLatex(lm + 0.05, 1. - tm - 0.08, lab[s]);
    la.SetTextSize(0.046); la.DrawLatex(lm + 0.05, 1. - tm - 0.145, Form("muon-tagged #it{b} jets, #it{N} = %d", nIt[s]));
    if(i == 0){
      TLegend *lg = makeLegend(lm + 0.03, 0.04, 0.66, 0.20, 0.050);
      lg->AddEntry(hm[s], "measured #times purity", "lp");
      lg->AddEntry(hu[s], "unfolded", "lp");
      lg->Draw();
    }

    pb->cd();
    TH1F *fb = pb->DrawFrame(xLo, rMin, xHi, rMax);
    fb->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fb->GetYaxis()->SetTitle("unfolded / meas.");
    fb->GetXaxis()->SetTitleSize(0.118); fb->GetXaxis()->SetLabelSize(0.105); fb->GetXaxis()->SetTitleOffset(1.12);
    fb->GetYaxis()->SetTitleSize(0.106); fb->GetYaxis()->SetLabelSize(0.100); fb->GetYaxis()->SetTitleOffset(0.85);
    fb->GetYaxis()->SetNdivisions(505); fb->GetXaxis()->SetTickLength(0.06);
    TLine one; one.SetLineStyle(2); one.SetLineColor(kGray + 2); one.SetLineWidth(2); if(rMin < 1.) one.DrawLine(xLo, 1., xHi, 1.);
    hr[s]->Draw("E1 X0 same");
  }
  gSystem->mkdir(base + "figures/bJetSpectra", true);
  savePdfTight(c, base + "figures/bJetSpectra/bJetUnfold_" + which + "_PF" + tag + ".pdf");
}
