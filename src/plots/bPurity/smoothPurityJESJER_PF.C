// b-purity JES / JER SMOOTHED OVER JET pT (2026-11-19, user: "Smooth over pT"), from the migration refit with template
// toys (refitPurityJESJER_migrate_PF.C(-1., 50)): per system the shift of each window with its toy RMS, fitted with
// s(pT) = a + b ln(pT / 100 GeV), weights 1 / RMS^2, over every window 80-300 GeV; assigned = |s(pT)| at each bin centre
// (pT clamped to the fitted range, so the chain's buffer bins below 80 and above 300 GeV take the edge values).
//   JES = the ANTISYMMETRIC shift (up - down) / 2 (the template noise common to up and down cancels; toy RMS h_toyRMS_JESanti)
//   JER = the shift of the +15% expected smearing (one-sided)
// Writes a source file with h_sysRel_JEU / h_sysRel_JER (pp) and h_sysRel_JEU_C<i> / h_sysRel_JER_C<i> (PbPb) on the axis of
// the nominal purity files, for src/systematics/makePurityJESPlaceholder_PF.C (which swaps them into a copy of the purity
// files and rebuilds the totals), and two figures (JES, JER): points +- toy RMS, the fit, the assigned uncertainty as a gray band.
// Usage, from src/plots/bPurity/:
//   root -l -b -q 'smoothPurityJESJER_PF.C("_7bins_toys50", "_csvV2_2D7bins")'
// Output: rootFiles/systematics/purityJESJER_smooth_PF<inTag>.root, figures/bPurity/PFJets_PbPb/csvV2/purityJESJER/purityJESJER_smooth<inTag>_{JES,JER}.pdf
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "TGraphErrors.h"
#include "TSystem.h"
#include "TMath.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

namespace psm {
struct Fit { double a = 0., b = 0., caa = 0., cab = 0., cbb = 0., chi2 = 0.; int ndf = 0; double lo = 80., hi = 300.; };
double L(double x){ return log(x/100.); }
// weighted linear least squares in L
// floor (absolute) added in quadrature to every error (2026-11-19, c fraction: some toy RMS ~0.01%% would pin the fit to one window); 0 = off
Fit fit(TH1D *y, TH1D *e, double floor = 0.){
  Fit f; double S = 0, Sx = 0, Sxx = 0, Sy = 0, Sxy = 0; int n = 0;
  f.lo = y->GetXaxis()->GetXmin(); f.hi = y->GetXaxis()->GetXmax();
  for(int i = 1; i <= y->GetNbinsX(); i++){ const double s = sqrt(pow(e->GetBinContent(i), 2) + floor*floor); if(s <= 0.) continue;
    const double w = 1./(s*s), x = L(y->GetBinCenter(i)), v = y->GetBinContent(i); S += w; Sx += w*x; Sxx += w*x*x; Sy += w*v; Sxy += w*x*v; n++; }
  const double D = S*Sxx - Sx*Sx; if(n < 2 || D <= 0.) return f;
  f.a = (Sxx*Sy - Sx*Sxy)/D; f.b = (S*Sxy - Sx*Sy)/D; f.caa = Sxx/D; f.cbb = S/D; f.cab = -Sx/D; f.ndf = n - 2;
  for(int i = 1; i <= y->GetNbinsX(); i++){ const double s = sqrt(pow(e->GetBinContent(i), 2) + floor*floor); if(s <= 0.) continue; const double r = (y->GetBinContent(i) - f.a - f.b*L(y->GetBinCenter(i)))/s; f.chi2 += r*r; }
  return f;
}
double val(const Fit &f, double x){ x = TMath::Max(f.lo, TMath::Min(f.hi, x)); return f.a + f.b*L(x); }
double err(const Fit &f, double x){ x = TMath::Max(f.lo, TMath::Min(f.hi, x)); const double l = L(x); return sqrt(TMath::Max(0., f.caa + 2*l*f.cab + l*l*f.cbb)); }
}

void smoothPurityJESJER_PF(TString inTag = "_7bins_toys50", TString purTag = "_csvV2_2D7bins"){
  using namespace psm;
  initPlotStyle();
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fi = TFile::Open(Form("%s/rootFiles/bPurityResults/purityJESJER_migrate_PF%s.root", repo, inTag.Data()));
  TFile *fpp = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp%s.root", repo, purTag.Data()));
  TFile *faa = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb%s.root", repo, purTag.Data()));
  if(!fi || !fpp || !faa){ printf("ERROR: inputs\n"); return; }
  const char *sys[5] = {"pp", "C4", "C3", "C2", "C1"}, *name[5] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  TFile *fo = TFile::Open(Form("%s/rootFiles/systematics/purityJESJER_smooth_PF%s.root", repo, inTag.Data()), "RECREATE");
  // one 1 x 5 row per source, in the style of the other smoothing figures (refitPurityCMult_PF.C; 2026-12-07 user)
  TCanvas *cvs[2]; GridPads gs[2];
  for(int r = 0; r < 2; r++){ cvs[r] = new TCanvas(Form("cvSm%d", r), "", 2200, 700); gs[r] = makeGridPads(cvs[r], 5, 1, 0.082, 0.024, 0.22, 0.13); }
  const double yLo = -16., yHi = 26.;
  printf("smoothed b-purity JES / JER, s(pT) = a + b ln(pT/100), weights 1 / toy RMS^2, %s\n", inTag.Data());
  printf("  system  source   a (%%)          b (%%)          chi2/ndf  | assigned at 85 / 105 / 127.5 / 175 / 250 GeV (%%)\n");
  for(int s = 0; s < 5; s++){
    TH1D *up = (TH1D*) fi->Get(Form("h_shift_JESup_%s", sys[s])), *dn = (TH1D*) fi->Get(Form("h_shift_JESdn_%s", sys[s])), *jr = (TH1D*) fi->Get(Form("h_shift_JER_%s", sys[s]));
    TH1D *ea = (TH1D*) fi->Get(Form("h_toyRMS_JESanti_%s", sys[s])), *ej = (TH1D*) fi->Get(Form("h_toyRMS_JER_%s", sys[s]));
    if(!up || !dn || !jr || !ea || !ej){ printf("ERROR: histograms for %s missing (run with toys)\n", sys[s]); return; }
    TH1D *an = (TH1D*) up->Clone(Form("anti_%s", sys[s])); an->SetDirectory(nullptr); an->Add(dn, -1.); an->Scale(0.5);
    TH1D *ys[2] = {an, jr}, *es[2] = {ea, ej}; const char *src[2] = {"JEU", "JER"};
    TFile *ft = s == 0 ? fpp : faa; const TString sx = s == 0 ? TString("") : TString(Form("_%s", sys[s]));
    for(int r = 0; r < 2; r++){
      Fit f = fit(ys[r], es[r]);
      TH1 *tpl = (TH1*) ft->Get("h_sysRel_" + TString(src[r]) + sx);
      if(!tpl){ printf("ERROR: h_sysRel_%s%s missing in the purity file\n", src[r], sx.Data()); return; }
      TH1D *o = new TH1D("h_sysRel_" + TString(src[r]) + sx, Form("smoothed %s;jet p_{T} (GeV);relative", src[r]), tpl->GetNbinsX(), tpl->GetXaxis()->GetXbins()->GetArray());
      if(!tpl->GetXaxis()->GetXbins()->GetSize()) o->SetBins(tpl->GetNbinsX(), tpl->GetXaxis()->GetXmin(), tpl->GetXaxis()->GetXmax());
      for(int i = 1; i <= o->GetNbinsX(); i++){ const double x = o->GetBinCenter(i); o->SetBinContent(i, fabs(val(f, x))); o->SetBinError(i, err(f, x)); }
      o->SetDirectory(fo);
      printf("  %-7s %s   %+6.2f +- %4.2f   %+6.2f +- %4.2f   %5.1f / %d  |", r == 0 ? name[s] : "", r == 0 ? "JES" : "JER", 100*f.a, 100*sqrt(f.caa), 100*f.b, 100*sqrt(f.cbb), f.chi2, f.ndf);
      for(double x : {85., 105., 127.5, 175., 250.}) printf(" %5.2f", 100*fabs(val(f, x))); printf("\n");
      // panel: assigned uncertainty (+- |fit| per bin, 80-300 GeV) as a gray band behind the fit and the points
      cvs[r]->cd(); GridPads &g = gs[r]; g.at(s, 0)->cd();
      TH1F *fr = gPad->DrawFrame(80., yLo, 300., yHi); g.styleFrame(fr, s, 0, 0.075);
      for(int i = 1; i <= o->GetNbinsX(); i++){ const double lo = o->GetXaxis()->GetBinLowEdge(i), hi = o->GetXaxis()->GetBinUpEdge(i), v = 100*o->GetBinContent(i);
        if(lo < 80. - 1e-6 || hi > 300. + 1e-6 || v <= 0.) continue;
        TBox *bx = new TBox(lo, -v, hi, v); bx->SetFillColorAlpha(TColor::GetColor("#808080"), 0.35); bx->SetLineWidth(0); bx->Draw(); }
      TLine l0; l0.SetLineColor(kGray + 2); l0.SetLineWidth(2); l0.SetLineStyle(2); l0.DrawLine(80., 0., 300., 0.);
      const int NP = 60; TGraph *line = new TGraph(NP);
      for(int k = 0; k < NP; k++){ const double x = 80. + 220.*k/(NP - 1); line->SetPoint(k, x, 100*val(f, x)); }
      line->SetLineColor(TColor::GetColor(okabeHex[5])); line->SetLineWidth(4); line->Draw("L SAME");
      TGraphErrors *pt = new TGraphErrors();
      for(int i = 1; i <= ys[r]->GetNbinsX(); i++){ const int n = pt->GetN(); pt->SetPoint(n, ys[r]->GetBinCenter(i), 100*ys[r]->GetBinContent(i)); pt->SetPointError(n, 0., 100*es[r]->GetBinContent(i)); }
      pt->SetMarkerStyle(20); pt->SetMarkerSize(1.6); pt->SetMarkerColor(TColor::GetColor(okabeHex[5])); pt->SetLineColor(TColor::GetColor(okabeHex[5])); pt->SetLineWidth(1); pt->Draw("P SAME");
      gPad->RedrawAxis();
      g.text(s, 0, 0.11, name[s], 0.095, 62);
    }
  }
  for(int r = 0; r < 2; r++){
    cvs[r]->cd(); GridPads &g = gs[r]; g.at(0, 0)->cd();
    TLegend *lg = makeLegend(g.frameLeft(0) + 0.04, 0.62, 0.99, 0.735); lg->SetTextSize(0.056); lg->SetMargin(0.15);
    TGraphErrors *p = new TGraphErrors(); p->SetMarkerStyle(20); p->SetMarkerSize(1.6); p->SetMarkerColor(TColor::GetColor(okabeHex[5])); p->SetLineColor(TColor::GetColor(okabeHex[5])); p->SetLineWidth(4);
    TBox *bk = new TBox(0, 0, 1, 1); bk->SetFillColorAlpha(TColor::GetColor("#808080"), 0.35); bk->SetLineWidth(0);
    lg->AddEntry(p, r == 0 ? "(up #minus down) / 2" : "+15% smearing", "pl"); lg->AddEntry(bk, "assigned uncertainty", "f"); lg->Draw();
    g.titles(cvs[r], "#it{p}_{T}^{jet} (GeV)", "purity shift (%)", 0.085, 0.028, 0.03);
    g.cmsLabel(cvs[r], "Internal", r == 0 ? "b purity, jet energy scale, data fixed" : "b purity, jet energy resolution, data fixed", 1.8);
  }
  const TString dir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/purityJESJER/", repo); gSystem->mkdir(dir, true);
  for(int r = 0; r < 2; r++) savePdfTight(cvs[r], dir + "purityJESJER_smooth" + inTag + (r == 0 ? "_JES.pdf" : "_JER.pdf"));
  fo->Write(); fo->Close();
  printf("wrote rootFiles/systematics/purityJESJER_smooth_PF%s.root\n", inTag.Data());
}
