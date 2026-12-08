// POISSON-TOY CLOSURE of the simple surface b-purity fit (25 CSVv2 x 25 ptRel cells, f_b free, c / light at MC) with
// the TVirtualFitter global chi2 (tvfChi2Fit.h, sigma^2 = data + MC variance, the nominal engine since 2026-11-30, user)
// against the Poisson + Barlow-Beeston-lite likelihood (Minuit2, the engine before), pp and the four classes, 7-bin
// windows 80-300 GeV (2026-11-30: an Asimov fit cannot show a chi2's low-count bias, toys can).
// Per window: Asimov = the MC mixture at its true b fraction scaled to the data's size (as the nominal step), nToy
// pseudo-data with every cell Poisson-fluctuated, templates fixed; both fits on the same toys. Prints the mean bias
// (fit - truth), the toy RMS, the pull mean / width (pull = (fit - truth) / fit error) per engine.
// Output: rootFiles/bPurityResults/closureSurfaceTVF_PF_7bins.root (h_bias_<tvf|minuit>_<sys>, error = toy RMS;
//         h_pullW_<tvf|minuit>_<sys>, h_truth_<sys>); the fitBias purity source (makePurityFitBias_PF.C) is built from it, figure figures/bPurity/PFJets_PbPb/csvV2/fitEngines/closureSurfaceTVF_7bins.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q -e '#define BJET_PT_7BINS 1' 'closureSurfaceTVF_PF.C(100)'
//   (BJET_SS_ENGINE must be unset: the Minuit2 reference goes through ssurf::psimple)
#include "../../systematics/systematics_simpleSurface_PF.C"
#include "../../../headers/plotting/gridPads.h"
#include "TLegend.h"
#include "TLine.h"

void closureSurfaceTVF_PF(int nToy = 100, unsigned seed = 4357){
  using namespace ssurf;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if(tvfEng){ printf("ERROR: unset BJET_SS_ENGINE (the Minuit2 reference uses psimple)\n"); return; }
  setUniform(); nFit = nPR; gsMult = 1.175;
  setJetCollection("PFJets"); initPlotStyle();
  fDpp = TFile::Open(Form("%s/%s", repo, dataName)); fMpp = TFile::Open(Form("%s/%s", repo, mcName)); fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDAA || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  TRandom3 rnd(seed);
  const char *eTag[2] = {"tvf", "minuit"};
  TH1D *hB[2][NSY], *hPW[2][NSY], *hPM[2][NSY], *hT[NSY];
  for(int sy = 0; sy < NSY; sy++) hT[sy] = book(Form("h_truth_%s", syTag[sy]));
  for(int e = 0; e < 2; e++) for(int sy = 0; sy < NSY; sy++){
    hB[e][sy] = book(Form("h_bias_%s_%s", eTag[e], syTag[sy])); hPW[e][sy] = book(Form("h_pullW_%s_%s", eTag[e], syTag[sy])); hPM[e][sy] = book(Form("h_pullM_%s_%s", eTag[e], syTag[sy]));
  }
  for(int ix = 0; ix < NSY; ix++){
    const int sy = order[ix];
    printf("\n==== %s, %d toys per window: fit - truth (mean +- toy RMS), pull mean / width\n", syName[sy], nToy);
    printf("  window   | truth  | TVirtualFitter chi2 + MC var.        | Poisson + BB (Minuit2)\n");
    for(int w = 0; w < NW; w++){
      static Win X; if(!build(sy, w, X)) return;
      double one[NF][KMAX]; for(int F = 0; F < NF; F++) for(int k = 0; k < K; k++) one[F][k] = 1.;
      static Win A; A = X; double sd = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) sd += X.d[k][j];
      A.nData = sd; static double mu[KMAX][NPR]; const double tr = asimov(A, one, mu);
      hT[sy]->SetBinContent(w + 1, tr);
      double s1[2] = {}, s2[2] = {}, p1[2] = {}, p2[2] = {}; int n[2] = {};
      for(int t = 0; t < nToy; t++){
        static Win T; T = A; double st = 0.;
        for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ T.d[k][j] = mu[k][j] > 0. ? rnd.Poisson(mu[k][j]) : 0.; st += T.d[k][j]; }
        T.nData = st;
        const tvf::R a = tvf::fit(T, true);
        const Fit b = psimple(T);
        const double v[2] = {a.pur, b.fb}, ev[2] = {a.epur, b.efb};
        for(int e = 0; e < 2; e++){ if(ev[e] <= 0.) continue; const double d = v[e] - tr; s1[e] += d; s2[e] += d*d; p1[e] += d/ev[e]; p2[e] += d*d/(ev[e]*ev[e]); n[e]++; }
      }
      printf("  %3.0f-%3.0f  | %.3f  |", wLo[w], wHi[w], tr);
      for(int e = 0; e < 2; e++){
        const double m = n[e] ? s1[e]/n[e] : 0., rms = n[e] ? sqrt(TMath::Max(0., s2[e]/n[e] - m*m)) : 0.;
        const double pm = n[e] ? p1[e]/n[e] : 0., pw = n[e] ? sqrt(TMath::Max(0., p2[e]/n[e] - pm*pm)) : 0.;
        hB[e][sy]->SetBinContent(w + 1, m); hB[e][sy]->SetBinError(w + 1, rms); hPM[e][sy]->SetBinContent(w + 1, pm); hPW[e][sy]->SetBinContent(w + 1, pw);
        printf(" %+.4f +- %.4f  pull %+.2f / %.2f |", m, rms, pm, pw);
      }
      printf("\n");
    }
  }
  const TString outRoot = Form("%s/rootFiles/bPurityResults/closureSurfaceTVF_PF%s.root", repo, ptBinTag());
  TFile *fo = TFile::Open(outRoot, "RECREATE");
  for(int e = 0; e < 2; e++) for(int sy = 0; sy < NSY; sy++){ hB[e][sy]->Write(); hPM[e][sy]->Write(); hPW[e][sy]->Write(); }
  for(int sy = 0; sy < NSY; sy++) hT[sy]->Write();
  TNamed info("info", Form("Poisson-toy closure of the simple surface purity fit, %d toys per window, templates fixed: tvf = TVirtualFitter chi2 + MC variance, minuit = Poisson + Barlow-Beeston lite; h_bias = fit - truth (error = toy RMS)", nToy));
  info.Write(); fo->Close();

  // figure: 1x5 row, bias with the toy RMS as error bar, both engines
  TCanvas *cv = new TCanvas("cvClos", "", 2300, 800);
  GridPads g = makeGridPads(cv, NSY, 1, 0.055, 0.01, 0.14, 0.09);
  const char *hex[2] = {okabeHex[1], okabeHex[6]}; const int mk[2] = {34, markFilledSquare}; const double sz[2] = {2.6, 2.0};
  const char *leg[2] = {"TVirtualFitter #chi^{2} + MC var.", "Poisson + BB (Minuit2)"};
  for(int ix = 0; ix < NSY; ix++){
    const int sy = order[ix];
    g.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., -0.25, 300., 0.25); g.styleFrame(fr, ix, 0, 0.055);
    fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(34); fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(ix == 0 ? 34 : 0);
    TLine *z = new TLine(80., 0., 300., 0.); z->SetLineStyle(2); z->SetLineColor(kGray + 2); z->SetLineWidth(2); z->Draw();
    for(int e = 1; e >= 0; e--){ styleH(hB[e][sy], hex[e], mk[e], sz[e]); hB[e][sy]->SetLineWidth(3); hB[e][sy]->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
    g.text(ix, 0, 0.10, syName[sy], 0.065, 62);
    if(ix == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin(), fT = 1. - gPad->GetTopMargin();
      TLegend *lg = new TLegend(fL + 0.04*fW, fT - 0.30, fL + fW, fT - 0.13);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(30);
      for(int e = 0; e < 2; e++) lg->AddEntry(hB[e][sy], leg[e], "pe");
      lg->Draw();
    }
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.050); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.02, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90); t.DrawLatex(0.016, g.bm + 0.5*(1. - g.tm - g.bm), "fitted #minus true b purity"); }
  g.cmsLabel(cv, "Simulation Internal", "Poisson toys of the template mixture, 25 #times 25 cells", 1.0);
  const TString fig = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/fitEngines/closureSurfaceTVF%s.pdf", repo, ptBinTag());
  savePdfTight(cv, fig);
}
