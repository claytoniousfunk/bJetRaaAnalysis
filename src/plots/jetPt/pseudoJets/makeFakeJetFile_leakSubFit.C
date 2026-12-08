// Fitted, leak-subtracted combinatorial-jet estimate for the coarse classes (2026-10-21, user):
// the subtraction of calculateJetsPerZ.cc in MBcaloMatched mode. Per class, the leak-subtracted
// fake fraction q = (fake - 0.026 x MinBias) / MinBias is fitted with exp(a + b pT) over 60-140
// GeV and the file holds f(pT) x MinBias per event (headers/functions/fakeJetLeakFit.h, the same
// code inclusiveJetsPerZSys_PF.C runs internally). Why a fit: the estimate is mostly leakage plus
// statistical spikes outside 0-10% (studyFakeFractionVsCent_PF.C).
//
// Inputs: rootFiles/fakeJets/fakeJets_forestCS.root (mixed-event forest-CS estimate, per event; fakeJets.root, random cone, until 2026-11-05), the calo-matched
//         2026-10-06 MinBias scan (summed into the classes, per event)
// Output: rootFiles/fakeJets/fakeJets_leakSubFit.root, h_fakeJets_C1..C4 (C0 copied unchanged)
//         figures/systematics/fakeJets/fakeSys_fit_PF.pdf (fraction, fit and its band per class)
// Usage:  root -l -b -q makeFakeJetFile_leakSubFit.C   (from src/plots/jetPt/pseudoJets/)
#include "../../../../headers/plotting/coarseCent.h"
#include "../../../../headers/plotting/plotStyle.h"
#include "../../../../headers/plotting/gridPads.h"
#include "../../../../headers/functions/fakeJetLeakFit.h"

void makeFakeJetFile_leakSubFit(){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  // forest-CS estimate and its plateau 0.026 since 2026-11-05 (user; inclusiveJetsPerZSys_PF.C fakeLeakNom);
  // the random-cone fakeJets.root with 0.030 before
  const double fLeak = 0.026;
  TFile *ff = TFile::Open(Form("%s/rootFiles/fakeJets/fakeJets_forestCS.root", repo));
  TFile *fm = TFile::Open(Form("%s/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root", repo));
  if(!ff || !fm){ printf("ERROR: an input did not open\n"); return; }
  TFile *fo = TFile::Open(Form("%s/rootFiles/fakeJets/fakeJets_leakSubFit.root", repo), "RECREATE");

  initPlotStyle();
  TCanvas *c = new TCanvas("cFkFit", "", 1800, 650);
  GridPads g = makeGridPads(c, 4, 1, 0.075, 0.012, 0.16, 0.10);
  const int ord[4] = {4, 3, 2, 1};   // panels peripheral to central
  printf("\n  fit of the leak-subtracted fake fraction, exp(a + b pT), 60-140 GeV\n");
  for(int c1 = 0; c1 <= 4; c1++){
    TH1D *fk = nullptr; ff->GetObject(Form("h_fakeJets_C%d", c1), fk);
    if(!fk){ printf("ERROR: h_fakeJets_C%d missing\n", c1); return; }
    if(c1 == 0){ fo->cd(); fk->Clone("h_fakeJets_C0")->Write(); continue; }
    TH1D *mb = coarseSum1(fm, "h_inclRecoJetPt", c1 - 1, "lkfit"); const double nev = coarseEvents(fm, c1 - 1, "h_vz");
    if(!mb || nev <= 0.){ printf("ERROR: MinBias class %d\n", c1); return; }
    mb = (TH1D*) mb->Clone(Form("mb%d", c1)); mb->SetDirectory(nullptr); mb->Scale(1./nev);
    double p[4];
    TH1D *o = fakeLeakFit(fk, mb, fLeak, 0, Form("h_fakeJets_C%d", c1), p);
    TH1D *oU = fakeLeakFit(fk, mb, fLeak, +1, Form("fu%d", c1)), *oD = fakeLeakFit(fk, mb, fLeak, -1, Form("fd%d", c1));
    printf("    %-7s  a = %7.3f  b = %8.5f /GeV   chi2/ndf = %5.1f/%2.0f   f(70) = %6.3f%%  f(100) = %6.3f%%  f(140) = %7.4f%%\n",
           coarseLabel[c1-1], p[0], p[1], p[2], p[3], 100.*exp(p[0] + 70.*p[1]), 100.*exp(p[0] + 100.*p[1]), 100.*exp(p[0] + 140.*p[1]));
    fo->cd(); o->Write();

    // figure: the fitted points and the fit with its band
    int pIdx = 0; for(int k = 0; k < 4; k++) if(ord[k] == c1) pIdx = k;
    g.at(pIdx, 0)->cd();
    TH1F *fr = gPad->DrawFrame(60., -4., 160., 55.); g.styleFrame(fr, pIdx, 0, 0.060);
    fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    if(pIdx > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
    TLine *z = new TLine(60., 0., 160., 0.); z->SetLineStyle(3); z->SetLineColor(kGray+2); z->Draw();
    TGraph *band = new TGraph(), *cen = new TGraph();
    std::vector<double> xs, up, dn;
    for(int b = 1; b <= mb->GetNbinsX(); b++){
      const double x = mb->GetBinCenter(b), m = mb->GetBinContent(b); if(x < 60. || x > 160. || m <= 0.) continue;
      xs.push_back(x); up.push_back(100.*oU->GetBinContent(b)/m); dn.push_back(100.*oD->GetBinContent(b)/m);
      cen->SetPoint(cen->GetN(), x, 100.*o->GetBinContent(b)/m);
    }
    for(size_t i = 0; i < xs.size(); i++) band->SetPoint(band->GetN(), xs[i], up[i]);
    for(int i = (int) xs.size() - 1; i >= 0; i--) band->SetPoint(band->GetN(), xs[i], dn[i]);
    band->SetFillColorAlpha(TColor::GetColor(okabeHex[5]), 0.35); band->SetLineWidth(0); band->Draw("f same");
    cen->SetLineColor(TColor::GetColor(okabeHex[5])); cen->SetLineWidth(3); cen->Draw("l same");
    // the fitted points
    TGraphErrors *pts = new TGraphErrors();
    using namespace fakeleakfit;
    for(int k = 0; k < nFitE; k++){
      double f = 0., f2 = 0., m = 0., m2 = 0.;
      for(int b = 1; b <= mb->GetNbinsX(); b++){ const double x = mb->GetBinCenter(b); if(x < fitEdges[k] || x > fitEdges[k+1]) continue; f += fk->GetBinContent(b); f2 += pow(fk->GetBinError(b), 2); m += mb->GetBinContent(b); m2 += pow(mb->GetBinError(b), 2); }
      if(m <= 0.) continue;
      const int n = pts->GetN(); pts->SetPoint(n, 0.5*(fitEdges[k] + fitEdges[k+1]), 100.*(f - fLeak*m)/m); pts->SetPointError(n, 0., 100.*sqrt(f2 + fLeak*fLeak*m2)/m);
    }
    pts->SetMarkerStyle(markFilledCircle); pts->SetMarkerSize(1.2); pts->SetLineWidth(2); pts->Draw("pz same");
    g.text(pIdx, 0, 0.08, Form("PbPb %s", coarseLabel[c1-1]), 0.060);
    g.text(pIdx, 0, 0.17, Form("#chi^{2}/ndf = %.1f/%.0f", p[2], p[3]), 0.048);
    gPad->RedrawAxis();
  }
  TNamed info("info", Form("Per class: (fakeJets.root - %.3f x MinBias)/MinBias fitted with exp(a + b pT) over 60-140 GeV; h_fakeJets_C<n> = fit x MinBias per event (headers/functions/fakeJetLeakFit.h, makeFakeJetFile_leakSubFit.C, 2026-10-21). C0 copied unchanged.", fLeak));
  fo->cd(); info.Write(); fo->Close();
  g.titles(c, "Jet #it{p}_{T} (GeV)", "(Fakes #minus 3% #times MinBias) / MinBias (%)", 0.050, 0.020, 0.035, 0.050);
  g.cmsLabel(c, "Internal", "PbPb MinBias, #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
  gSystem->mkdir(Form("%s/figures/systematics/fakeJets", repo), true);
  savePdfTight(c, Form("%s/figures/systematics/fakeJets/fakeSys_fit_PF.pdf", repo));
  printf("written rootFiles/fakeJets/fakeJets_leakSubFit.root\n");
}
