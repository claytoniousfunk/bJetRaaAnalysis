// Fake calo jets per event in every ultraFine (5%) centrality slice, on one
// plot, from the mixed-event tower-level PU subtraction scan.
//
// h_fastJetPt_towerPUSub_JEC_C{1..18}: jets surviving the forest-style tower
// subtraction in cell-by-cell mixed events, filled at w / nMixedResamples, so
// dividing by the slice's h_vz gives fakes per real event.
//
// Two figures (figures/jetKinematics/fakeJets/):
//   fakeJets_perEvent_fineCent.pdf     dN/dpT per event vs corrected pT, one
//                                      curve per 5% slice, kViridis from
//                                      central (dark) to peripheral (light)
//   fakeJets_perEvent_vsCent.pdf       fakes per event above 30/40/60/100 GeV
//                                      vs centrality
//
// READ WITH plotTowerPUSubFakeJets.C: above ~60 GeV corrected this "fake"
// rate is the cell-mixing artifact (real-jet towers copied into the mixed
// event; ~10% of the real jet rate in every class), not combinatorial jets.
// The steep, centrality-driven part at low pT is the combinatorial one.
//
// PF variant (2026-10-13, for the DNP deck): the plain-PF mixed-event scan with
// its RC-subtracted, JEC-corrected FastJet spectra, 16 slices (0-80%):
//   root -l -b -q 'plotFakeJetsFineCent.C("<2026-8-11 mixedEventPFClustering file>","h_fastJetPt_PF_JEC_bkgSub_RC",16,"_PF")'
// -> fakeJets_perEvent_fineCent_PF.pdf. Its plateau above ~100 GeV is the
// real-jet leading-fragment leakage (makeFakeJetFile_leakSub.C), ~3% of the
// real rate. Both variants carry the "CMS Internal" label.
//
// Usage: root -l -b -q 'plotFakeJetsFineCent.C'
// Run from: src/plots/jetPt/fakeJets/

#include <vector>
#include "TFile.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../../../../headers/plotting/plotStyle.h"

void plotFakeJetsFineCent(
  const char *path = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_caloJets_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_mixedEventPFClustering_fastJetResamples-100_pseudoJetCandPtMin-0.0_towers_etMin-0.30_etaCluster-3.0_towerPUSubVeto_bkgMapOverride_2026-10-3_ultraFineCentBins.root",
  const char *hBase = "h_fastJetPt_towerPUSub_JEC", int nSl = 18, const char *tag = "")
{
  initPlotStyle();
  const char *outDir = "../../../../figures/jetKinematics/fakeJets/";
  gSystem->mkdir(outDir, kTRUE);
  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }

  // to 150 GeV: above it the peripheral slices are a few entries each
  const double e[] = {20, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80, 100, 120, 150};
  const int ne = sizeof(e)/sizeof(double) - 1;

  // sequential palette, one colour per slice: central dark, peripheral light
  gStyle->SetPalette(kViridis);
  const TArrayI &pal = TColor::GetPalette();
  auto sliceColor = [&](int i){ return pal[(int)((i - 1) * (pal.GetSize() - 1) / double(nSl - 1))]; };

  std::vector<TH1D*> h(nSl + 1, nullptr);
  std::vector<double> nEvt(nSl + 1, 0.);
  const double thr[4] = {30., 40., 60., 100.};
  TGraphErrors *g[4];
  for(int t = 0; t < 4; t++) g[t] = new TGraphErrors();

  printf("  %-7s %9s | fakes per event above (corrected pT)\n", "slice", "events");
  printf("  %-7s %9s | %10s %10s %10s %10s\n", "", "", "30 GeV", "40 GeV", "60 GeV", "100 GeV");
  for(int i = 1; i <= nSl; i++){
    TH1D *raw = nullptr, *vz = nullptr;
    f->GetObject(Form("%s_C%d", hBase, i), raw);
    f->GetObject(Form("h_vz_C%d", i), vz);
    if(!raw || !vz){ printf("ERROR: slice %d missing\n", i); return; }
    nEvt[i] = vz->Integral();
    printf("  %2d-%-4d %9.0f |", (i-1)*5, i*5, nEvt[i]);
    for(int t = 0; t < 4; t++){
      double err = 0.;
      const double n = raw->IntegralAndError(raw->FindBin(thr[t] + 1e-6), raw->GetNbinsX() + 1, err) / nEvt[i];
      const int p = g[t]->GetN();
      g[t]->SetPoint(p, (i - 0.5) * 5., n);
      g[t]->SetPointError(p, 2.5, err / nEvt[i]);
      printf(" %10.3e", n);
    }
    printf("\n");
    h[i] = rebinTo(raw, ne, e, Form("fk_%d", i));
    h[i]->Scale(1. / nEvt[i]);
    h[i]->Scale(1., "width");
  }

  // ---- 1. spectra, all slices ----
  {
    TCanvas *c = new TCanvas("c1", "", 900, 800);
    c->SetLeftMargin(0.14); c->SetBottomMargin(0.12); c->SetRightMargin(0.20); c->SetTopMargin(0.08);
    c->SetLogy();   // spans ~9 decades from central/low pT to peripheral/high pT
    double mn = 1e30, mx = 0.;
    for(int i = 1; i <= nSl; i++) for(int b = 1; b <= ne; b++){
      const double v = h[i]->GetBinContent(b);
      if(v > 0.){ mn = TMath::Min(mn, v); mx = TMath::Max(mx, v); }
    }
    TLegend *lg = makeLegend(0.81, 0.10, 0.99, 0.88, 0.028);
    for(int i = 1; i <= nSl; i++){
      const int col = sliceColor(i);
      h[i]->SetLineColor(col); h[i]->SetMarkerColor(col);
      h[i]->SetMarkerStyle(markFilledCircle); h[i]->SetMarkerSize(0.7); h[i]->SetLineWidth(2);
      h[i]->SetStats(0); h[i]->SetTitle("");
      if(i == 1){
        h[i]->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)");
        h[i]->GetYaxis()->SetTitle("combinatorial jets per event, d#it{N}/d#it{p}_{T} (GeV^{-1})");
        h[i]->GetXaxis()->SetTitleSize(0.045); h[i]->GetYaxis()->SetTitleSize(0.045);
        h[i]->GetYaxis()->SetTitleOffset(1.4);
        h[i]->SetMinimum(mn * 0.3); h[i]->SetMaximum(mx * 5.);
        h[i]->Draw("E");
      }
      else h[i]->Draw("E SAME");
      lg->AddEntry(h[i], Form("%d-%d%%", (i-1)*5, i*5), "pl");
    }
    lg->Draw();
    TLatex l; l.SetNDC(); l.SetTextAlign(11);
    l.SetTextFont(62); l.SetTextSize(0.040); l.DrawLatex(0.14, 0.945, "CMS Internal");
    l.SetTextFont(42); l.SetTextSize(0.034); l.SetTextAlign(31); l.DrawLatex(0.80, 0.945, "mixed events");
    savePdfTight(c, Form("%sfakeJets_perEvent_fineCent%s.pdf", outDir, tag));
  }

  // ---- 2. integrated rate vs centrality ----
  {
    TCanvas *c = new TCanvas("c2", "", 850, 700);
    c->SetLeftMargin(0.14); c->SetBottomMargin(0.12); c->SetRightMargin(0.04); c->SetTopMargin(0.08);
    c->SetLogy();   // the four thresholds differ by up to ~6 decades
    TH1D *fr = new TH1D("fr2", "", 18, 0., 90.);
    fr->SetStats(0);
    fr->GetXaxis()->SetTitle("centrality [%]");
    fr->GetYaxis()->SetTitle("fake jets per event above threshold");
    fr->GetXaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleOffset(1.4);
    double mn = 1e30, mx = 0.;
    for(int t = 0; t < 4; t++) for(int p = 0; p < g[t]->GetN(); p++){
      const double v = g[t]->GetY()[p];
      if(v > 0.){ mn = TMath::Min(mn, v); mx = TMath::Max(mx, v); }
    }
    fr->SetMinimum(mn * 0.3); fr->SetMaximum(mx * 10.);
    fr->Draw("AXIS");
    const char *hex[4] = {okabeHex[0], okabeHex[5], okabeHex[3], okabeHex[6]};
    const int mk[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle};
    TLegend *lg = makeLegend(0.66, 0.62, 0.94, 0.86, 0.036);
    lg->SetHeader("corrected #it{p}_{T} above");
    for(int t = 0; t < 4; t++){
      const int col = TColor::GetColor(hex[t]);
      g[t]->SetMarkerStyle(mk[t]); g[t]->SetMarkerColor(col); g[t]->SetLineColor(col);
      g[t]->SetMarkerSize(1.1); g[t]->SetLineWidth(2);
      g[t]->Draw("P SAME");
      lg->AddEntry(g[t], Form("%.0f GeV", thr[t]), "pl");
    }
    lg->Draw();
    TLatex l; l.SetNDC(); l.SetTextAlign(11);
    l.SetTextFont(62); l.SetTextSize(0.040); l.DrawLatex(0.14, 0.955, "CMS Internal");
    l.SetTextFont(42); l.SetTextSize(0.034); l.SetTextAlign(31); l.DrawLatex(0.94, 0.955, "PbPb MinBias, mixed events");
    savePdfTight(c, Form("%sfakeJets_perEvent_vsCent%s.pdf", outDir, tag));
  }
  printf("\n  figures in %s\n", outDir);
}
