// HLT_HIL3Mu12 single-muon trigger efficiency vs muon pT, pp and the four PbPb
// classes in one 1 x 5 row of shared-border panels, peripheral to central
// (pp, 50-80, 30-50, 10-30, 0-10%), CMS style (AN figure, 2026-11-03).
//
// Same measurement and fit as plotMuonTriggerEfficiency.C (included; its
// makeEff / fitEff, binning and fit range are used unchanged), same nominal
// inputs as the AN: pp HighEGJet + Jet60, PbPb MinBias Parts 1-4 merged into
// the nominal classes. Fit parameters printed here must match that macro's
// HLTFitParams_{pp_HighEGJet_Jet60,PbPb_MinBias_Parts1-4}.h.
//
// Usage:
//   root -l -b -q 'plotMuonTriggerEfficiency_grid_PF.C'
// Writes figures/triggerEfficiency/triggerEfficiency_mu12_grid_PF.pdf
//   root -l -b -q 'plotMuonTriggerEfficiency_grid_PF.C(true)'
// pp column from the 2026-09-23 HIZeroBias1 scan (pp_scan.C h_muTrigEff
// histograms: prescale-1, unweighted, other-muon veto, as PbPb) instead of
// HighEGJet + Jet60 (2026-12-04, user); writes ..._grid_PF_ppZeroBias.pdf.
// Only 64 tight muons above 15 GeV: shown, not used.

#include "plotMuonTriggerEfficiency.C"
#include "../../../headers/plotting/gridPads.h"

void plotMuonTriggerEfficiency_grid_PF(bool ppZeroBias = false)
{
  initPlotStyle();
  gSystem->mkdir(outDir.c_str(), true);

  // column -> (file, class index); pp has no centrality suffix
  struct Col { std::string file; bool from2D; int c; const char *label; };
  const std::string ppFile   = ppZeroBias
    ? "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-23.root"
    : scanDir + "pp/latest/triggerEff/pp_HighEGJet_triggerEffScan_Jet60HLT_mu12_tight_onlyOneMuonPerEvent.root";
  const std::string PbPbFile = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/triggerEfficiency/PbPb_MinBias_Parts1-4_muTrigEff_nominalCentBins_2026-9-21.root";
  const std::vector<Col> cols = {
    {ppFile,   ppZeroBias, 0, ppZeroBias ? "pp ZeroBias" : "pp"},
    {PbPbFile, true,  4, "PbPb 50-80%"},
    {PbPbFile, true,  3, "PbPb 30-50%"},
    {PbPbFile, true,  2, "PbPb 10-30%"},
    {PbPbFile, true,  1, "PbPb 0-10%"},
  };

  const int cFit = TColor::GetColor(hexMC);
  const double yMax = 1.32;   // room above the plateau for the panel label
  TCanvas *cv = new TCanvas("cv", "", 2000, 720);
  GridPads g = makeGridPads(cv, 5, 1, 0.065, 0.012, 0.17, 0.10);

  TGraphAsymmErrors *gLeg = nullptr; TF1 *fLeg = nullptr, *fxLeg = nullptr; TLine *lLeg = nullptr;
  for (int ix = 0; ix < (int)cols.size(); ix++) {
    const Col &C = cols[ix];
    TFile *F = TFile::Open(C.file.c_str());
    if (!F || F->IsZombie()) { printf("cannot open %s\n", C.file.c_str()); return; }
    TH1D *pass = nullptr, *tot = nullptr;
    if (C.from2D) {
      // pp files have no centrality suffix
      TString sfx = (ix == 0) ? TString("") : TString::Format("_C%d", C.c);
      TH2D *P = (TH2D*)F->Get("h_muTrigEff_pass" + sfx);
      TH2D *A = (TH2D*)F->Get("h_muTrigEff_all" + sfx);
      int e1 = A->GetYaxis()->FindBin(-etaMax2D + 1e-6), e2 = A->GetYaxis()->FindBin(etaMax2D - 1e-6);
      pass = P->ProjectionX(Form("pass_grid_%d", ix), e1, e2);
      tot  = A->ProjectionX(Form("tot_grid_%d",  ix), e1, e2);
    } else {
      pass = (TH1D*)F->Get(Form("muPt_trigOn_C%d", C.c));
      tot  = (TH1D*)F->Get(Form("muPt_all_C%d", C.c));
    }
    TGraphAsymmErrors *gr = makeEff(pass, tot);
    TF1 *f = new TF1(Form("f_grid_%d", ix), "[0]*(1-(1-[1])*exp(-[2]*x))", fitMin, fitMax);
    FitOut o = fitEff(gr, f, tot);
    printf("  %-12s a=%.4f+-%.4f  b=%.3f+-%.3f  k=%.4f+-%.4f  chi2/ndf=%.1f/%d\n",
           C.label, o.p[0], o.e[0], o.p[1], o.e[1], o.p[2], o.e[2], o.chi2, o.ndf);

    g.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(0., 0., 100., yMax);
    g.styleFrame(fr, ix, 0, 0.075);

    TLine *thr = new TLine(fitMin, 0., fitMin, 1.08);
    thr->SetLineStyle(7); thr->SetLineWidth(2); thr->SetLineColor(kGray + 1); thr->Draw();
    TLine *one = new TLine(0., 1., 100., 1.);
    one->SetLineStyle(3); one->SetLineWidth(2); one->SetLineColor(kGray + 1); one->Draw();

    TF1 *fx = (TF1*)f->Clone(Form("fx_grid_%d", ix));
    fx->SetRange(0., fitMin); fx->SetLineStyle(2); fx->SetLineWidth(3); fx->SetLineColor(cFit);
    fx->Draw("same");
    f->SetLineColor(cFit); f->SetLineWidth(4); f->SetLineStyle(1);
    f->Draw("same");

    gr->SetMarkerStyle(markFilledCircle); gr->SetMarkerSize(1.5);
    gr->SetMarkerColor(kBlack); gr->SetLineColor(kBlack); gr->SetLineWidth(2);
    gr->Draw("P same");

    g.text(ix, 0, 0.10, C.label, 0.075);
    gPad->RedrawAxis();
    if (ix == 0) { gLeg = gr; fLeg = f; fxLeg = fx; lLeg = thr; }
  }

  // legend in the pp panel, below the plateau and right of the turn-on
  g.at(0, 0)->cd();
  const double xl = g.frameLeft(0) + 0.20;
  TLegend *leg = makeLegend(xl, g.frameBottom(0) + 0.06, 0.99, g.frameBottom(0) + 0.50, 0.047 * g.sizeScale());
  leg->AddEntry(gLeg,  "Data", "pe");
  leg->AddEntry(fLeg,  "Fit", "l");
  leg->AddEntry(fxLeg, "Extrapolation", "l");
  leg->AddEntry(lLeg,  "#it{p}_{T}^{#mu} = 15 GeV", "l");
  leg->Draw();

  g.titles(cv, "Muon #it{p}_{T} (GeV)", "Single-muon trigger efficiency", 0.062, 0.018, 0.030);
  g.cmsLabel(cv, "Internal", "HLT_HIL3Mu12,  tight muon ID,  |#it{#eta}^{#mu}| < 2.0     #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.4);

  savePdfTight(cv, outDir + (ppZeroBias ? "triggerEfficiency_mu12_grid_PF_ppZeroBias.pdf" : "triggerEfficiency_mu12_grid_PF.pdf"));
}
