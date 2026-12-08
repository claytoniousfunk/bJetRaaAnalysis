// b-purity source "fitBias": the Poisson-toy CLOSURE BIAS of the nominal purity fit, the TVirtualFitter chi2 on the
// 25 x 25 surface (2026-11-30, user: "TVF + closure-bias syst."; the chi2 with sigma^2 = data + MC variance is biased low
// where cells are sparse, 50-80% above 120 GeV and every PbPb class at 200-300 GeV). Uncorrelated (pp-PbPb, b-incl).
// Input: closureSurfaceTVF_PF.C's rootFiles/bPurityResults/closureSurfaceTVF_PF_7bins.root (h_bias_tvf_<sys> = fit - truth,
//   error = toy RMS; h_truth_<sys>).
// Per system: relative bias r_w = bias / truth per 7-bin window (80-300 GeV), sigma_w = toy RMS / sqrt(nToy) / truth.
// ASSIGNED (mode "raw", default): |r_w| of each window, buffer bins below 80 / above 300 GeV the 80-90 / 200-300 GeV value.
// NOT smoothed, unlike the other purity sources: the straight line a + b ln(pT / 100 GeV) (weights 1 / sigma^2, mode
// "smooth", envelope as the other sources) fits the bias with chi2/ndf 83-489 / 6 (2026-11-30): the bias follows the
// sparseness of each window, not a pT trend, and the line understated it where it is real (0-10% 200-300 GeV 6.6% vs
// 19%); with 200 toys r_w is measured to ~1% per window, so there is no noise to smooth. The fit is still drawn.
// Stored unsigned in the chain binning as h_sysRel_fitBias[_C<i>] (fractions), the layout replacePuritySources_PF.C reads.
// Output: rootFiles/systematics/purityFitBias_PF_7bins_tvf" + (mode == "smooth" ? TString("_smooth") : TString("")) + ".root, figure
//         figures/bPurity/PFJets_PbPb/csvV2/fitEngines/purityFitBias_smooth_7bins_tvf.pdf; table printed
// Usage, from src/plots/bPurity/:  root -l -b -q 'makePurityFitBias_PF.C(200)'   (nToy of the closure run; 2nd arg "smooth" = the smoothed form)
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TMath.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void makePurityFitBias_PF(int nToy = 200, TString mode = "raw"){
  if(mode != "raw" && mode != "smooth"){ printf("ERROR: mode raw | smooth\n"); return; }
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fin = TFile::Open(repo + "/rootFiles/bPurityResults/closureSurfaceTVF_PF_7bins.root");
  if(!fin){ printf("ERROR: run closureSurfaceTVF_PF.C (7 bins) first\n"); return; }
  const int NSY = 5; const char *sys[NSY] = {"pp", "C4", "C3", "C2", "C1"}, *name[NSY] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const char *sfx[NSY] = {"", "_C4", "_C3", "_C2", "_C1"};
  const int NC = 12; const double ce[NC + 1] = {50, 60, 70, 80, 90, 100, 110, 120, 135, 150, 200, 300, 500};   // the chain's purity binning
  TFile *fo = TFile::Open(repo + "/rootFiles/systematics/purityFitBias_PF_7bins_tvf" + (mode == "smooth" ? TString("_smooth") : TString("")) + ".root", "RECREATE");
  TGraphErrors *gR[NSY]; TF1 *fS[NSY]; TH1D *hA[NSY];
  printf("\nfitBias: relative toy-closure bias of the TVirtualFitter surface fit, smoothed a + b ln(pT/100), envelope\n");
  printf("  system | raw r_w (%%) at 85 ... 250 GeV                              | a (%%)          b (%%)          chi2/ndf | smoothed at 85 / 105 / 127.5 / 175 / 250 GeV (%%)\n");
  for(int s = 0; s < NSY; s++){
    TH1D *b = (TH1D*) fin->Get(Form("h_bias_tvf_%s", sys[s])), *t = (TH1D*) fin->Get(Form("h_truth_%s", sys[s]));
    if(!b || !t){ printf("ERROR: h_bias_tvf / h_truth %s missing (closure run with the truth stored?)\n", sys[s]); return; }
    gR[s] = new TGraphErrors();
    for(int w = 1; w <= b->GetNbinsX(); w++){
      const double tr = t->GetBinContent(w); if(tr <= 0.) continue;
      const int n = gR[s]->GetN();
      gR[s]->SetPoint(n, b->GetBinCenter(w), b->GetBinContent(w)/tr);
      gR[s]->SetPointError(n, 0., b->GetBinError(w)/sqrt((double) nToy)/tr);
    }
    fS[s] = new TF1(Form("fBias_%s", sys[s]), "[0] + [1]*log(x/100.)", 80., 300.);
    fS[s]->SetParameters(0., 0.);
    gR[s]->Fit(fS[s], "Q0R");
    auto absS = [&](double x){ x = TMath::Max(80., TMath::Min(300., x)); return fabs(fS[s]->Eval(x)); };
    const double e85 = absS(85.), e175 = absS(175.);
    auto env = [&](double x){
      x = TMath::Max(80., TMath::Min(300., x));
      double ch = x <= 85. ? e85 : (x >= 175. ? e175 : e85 + (e175 - e85)*log(x/85.)/log(175./85.));
      return TMath::Max(absS(x), ch); };
    hA[s] = new TH1D(Form("h_sysRel_fitBias%s", sfx[s]), "fit closure bias (TVirtualFitter chi2, smoothed)", NC, ce);
    hA[s]->SetDirectory(nullptr);
    auto rawAt = [&](double x){ x = TMath::Max(80.5, TMath::Min(299.5, x)); const int w = b->FindBin(x); const double tr = t->GetBinContent(w); return tr > 0. ? fabs(b->GetBinContent(w)/tr) : 0.; };
    for(int i = 1; i <= NC; i++){ const double x = hA[s]->GetBinCenter(i); hA[s]->SetBinContent(i, mode == "raw" ? rawAt(x) : env(x)); }
    printf("  %-6s |", name[s]); for(int i = 0; i < gR[s]->GetN(); i++) printf(" %+5.1f", 100.*gR[s]->GetY()[i]);
    printf("  | %+.2f +- %.2f  %+.2f +- %.2f  %5.1f / %d |", 100.*fS[s]->GetParameter(0), 100.*fS[s]->GetParError(0), 100.*fS[s]->GetParameter(1), 100.*fS[s]->GetParError(1), fS[s]->GetChisquare(), fS[s]->GetNDF());
    for(double x : {85., 105., 127.5, 175., 250.}) printf(" %5.2f", 100.*env(x));
    printf("  | ASSIGNED (%s) per window:", mode.Data()); for(int i = 4; i <= 11; i++) printf(" %5.2f", 100.*hA[s]->GetBinContent(i)); printf("\n");
    fo->cd(); hA[s]->Write(); gR[s]->Write(Form("g_relBias_%s", sys[s])); fS[s]->Write();
  }
  TNamed info("info", Form("b-purity source fitBias: relative toy-closure bias (%d toys per window) of the TVirtualFitter chi2 surface fit, %s (raw = |bias / truth| per window; smooth = a + b ln(pT/100 GeV), weights 1 / sigma^2, envelope), unsigned, fractions; makePurityFitBias_PF.C, 2026-11-30", nToy, mode.Data()));
  fo->cd(); info.Write(); fo->Close();

  // figure: 1x5 row, raw relative bias (points) and the smoothed fit, assigned envelope as -E (dashed, the bias is low)
  TCanvas *cv = new TCanvas("cvFB", "", 2300, 800);
  GridPads g = makeGridPads(cv, NSY, 1, 0.055, 0.01, 0.14, 0.09);
  for(int s = 0; s < NSY; s++){
    g.at(s, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., -40., 300., 15.); g.styleFrame(fr, s, 0, 0.055);
    fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(34); fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(s == 0 ? 34 : 0);
    TLine *z = new TLine(80., 0., 300., 0.); z->SetLineStyle(2); z->SetLineColor(kGray + 2); z->SetLineWidth(2); z->Draw();
    TGraphErrors *gp = (TGraphErrors*) gR[s]->Clone(); for(int i = 0; i < gp->GetN(); i++){ gp->SetPoint(i, gp->GetX()[i], 100.*gp->GetY()[i]); gp->SetPointError(i, 0., 100.*gp->GetEY()[i]); }
    gp->SetMarkerStyle(markFilledCircle); gp->SetMarkerSize(2.2); gp->SetMarkerColor(TColor::GetColor(hexData)); gp->SetLineColor(TColor::GetColor(hexData)); gp->SetLineWidth(3); gp->Draw("P SAME");
    TF1 *fp = new TF1(Form("fp%d", s), Form("100.*(%g + %g*log(x/100.))", fS[s]->GetParameter(0), fS[s]->GetParameter(1)), 80., 300.);
    fp->SetLineColor(TColor::GetColor(okabeHex[1])); fp->SetLineWidth(4); fp->Draw("SAME");
    TH1D *ha = (TH1D*) hA[s]->Clone(Form("ha%d", s)); ha->Scale(-100.); ha->GetXaxis()->SetRangeUser(80., 300.);
    ha->SetLineColor(TColor::GetColor(okabeHex[6])); ha->SetLineStyle(2); ha->SetLineWidth(4); ha->Draw("HIST SAME");
    gPad->RedrawAxis();
    g.text(s, 0, 0.10, name[s], 0.065, 62);
    if(s == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin(), fB = gPad->GetBottomMargin();
      TLegend *lg = new TLegend(fL + 0.04*fW, fB + 0.04, fL + fW, fB + 0.30);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
      lg->AddEntry(gp, "toy closure", "pe"); lg->AddEntry(fp, "a + b ln(#it{p}_{T}/100) (not used)", "l"); lg->AddEntry(ha, "#minus assigned", "l");
      lg->Draw();
    }
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.050); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.02, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90); t.DrawLatex(0.016, g.bm + 0.5*(1. - g.tm - g.bm), "(fitted #minus true) / true (%)"); }
  g.cmsLabel(cv, "Simulation Internal", "TVirtualFitter #chi^{2} surface fit, Poisson toys", 1.0);
  savePdfTight(cv, repo + "/figures/bPurity/PFJets_PbPb/csvV2/fitEngines/purityFitBias_7bins_tvf" + (mode == "smooth" ? TString("_smooth") : TString("")) + ".pdf");
}
