// One-panel version of the spectra figures of inclusiveJetsPerZSys_PF.C and
// bJetsPerZSys_PF_PbPb.C (2026-10-08): the unfolded jets per Z of ONE PbPb
// class, with the total systematic as a band and pp drawn for reference (open
// boxes: pp total systematic), CMS publication style, for talks. Reads the
// systematics output of the lane:
//   lane "incl": inclJetsPerZSys_<tag>.root, h_nom_<q>_incl (counts per bin,
//                divided by width here), drawn to 500 GeV
//   lane "b":    bJetsPerZSys_<tag>.root,    h_nom_b_<q>    (already per GeV),
//                drawn to 200 GeV as the panel figure
// Same points and bands as the 3x2 panel figures, bin by bin.
//
// Usage: root -l -b -q 'plotSpectrumPerZ_oneClass_PF.C("C1")'              // inclusive, 0-10%
//        root -l -b -q 'plotSpectrumPerZ_oneClass_PF.C("C1","b")'          // b jets, 0-10%
//        root -l -b -q 'plotSpectrumPerZ_oneClass_PF.C("C2","incl","PF_MBcaloMatched_JEUppCorr")'
//        root -l -b -q 'plotSpectrumPerZ_oneClass_PF.C("C1","b","PF_MBcaloMatched_JEUppCorr",300)'  // b to 300 GeV (_to300)
// Output: figures/systematics/{incl,b}JetsPerZ_<tag>_spectrum_<cls>_withSys<sfx>.pdf
// Run from: src/calculateJetsPerZ/
#include "../../headers/plotting/plotStyle.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TBox.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TMath.h"
#include "TColor.h"

void plotSpectrumPerZ_oneClass_PF(const char *cls = "C1", const char *lane = "incl", const char *tag = "PF_MBcaloMatched_JEUppCorr", double drawMax = -1.){
  const bool bLane = TString(lane) == "b";
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const double ptReportMin = 80.;          // as inclusiveJetsPerZSys_PF.C
  const char *clsLabel = TString(cls) == "C1" ? "PbPb 0-10%" : TString(cls) == "C2" ? "PbPb 10-30%" :
                         TString(cls) == "C3" ? "PbPb 30-50%" : "PbPb 50-80%";
  TFile *fo = TFile::Open(Form("%s/rootFiles/systematics/%sJetsPerZSys_%s.root", repo, bLane ? "b" : "incl", tag));
  if(!fo){ printf("ERROR: systematics file missing\n"); return; }
  auto hname = [&](const char *kind, const char *q){ return bLane ? Form("%s_b_%s", kind, q) : Form("%s_%s_incl", kind, q); };
  TH1D *v    = (TH1D*) fo->Get(hname("h_nom", cls));          TH1D *to   = (TH1D*) fo->Get(hname("h_sysRel_total", cls));
  TH1D *pp   = (TH1D*) fo->Get(hname("h_nom", "pp"));         TH1D *toPP = (TH1D*) fo->Get(hname("h_sysRel_total", "pp"));
  if(!v || !to || !pp || !toPP){ printf("ERROR: histogram missing for %s / %s\n", lane, cls); return; }
  v = (TH1D*) v->Clone("spec"); v->SetDirectory(nullptr); pp = (TH1D*) pp->Clone("specPP"); pp->SetDirectory(nullptr);
  if(!bLane){ v->Scale(1., "width"); pp->Scale(1., "width"); }   // the b chain stores per GeV already
  const double ptDrawMax = drawMax > 0. ? drawMax : bLane ? 200. : v->GetXaxis()->GetXmax();   // drawMax: override, e.g. 300 for the b lane
  for(TH1D *h : {v, pp}) for(int i = 1; i <= h->GetNbinsX(); i++) if(h->GetBinLowEdge(i) >= ptDrawMax - 1e-6) h->SetBinContent(i, 0.);

  initPlotStyle();
  const int col = TColor::GetColor(hexCorrected);   // Okabe-Ito vermilion, as the panel figure
  TCanvas *cv = new TCanvas("cvSpec1", "", 600, 600);
  gPad->SetLogy(); gPad->SetTicks(1, 1);
  gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);

  double ymax = 0., ymin = 1e30;
  for(TH1D *h : {v, pp}) for(int i = 1; i <= h->GetNbinsX(); i++)
    if(h->GetBinLowEdge(i) >= ptReportMin - 1e-6 && h->GetBinContent(i) > 0.){
      double s = h == v ? to->GetBinContent(i) : toPP->GetBinContent(i);
      ymax = TMath::Max(ymax, h->GetBinContent(i)*(1. + s)); ymin = TMath::Min(ymin, h->GetBinContent(i)*(1. - s)); }
  TH1F *fr = gPad->DrawFrame(ptReportMin, 0.03*ymin, ptDrawMax, 5.*ymax);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)");
  fr->GetYaxis()->SetTitle(bLane ? "(1/#it{N}_{Z}) d#it{N}_{#it{b} jet}/d#it{p}_{T} (GeV^{-1})" : "(1/#it{N}_{Z}) d#it{N}_{jet}/d#it{p}_{T} (GeV^{-1})");
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); ax->SetTitleSize(0.050); ax->SetLabelSize(0.045); }
  fr->GetXaxis()->SetTitleOffset(1.1); fr->GetYaxis()->SetTitleOffset(1.5);
  fr->GetXaxis()->SetNdivisions(505); fr->GetYaxis()->SetNdivisions(505);

  for(int i = 1; i <= v->GetNbinsX(); i++){
    double y = v->GetBinContent(i); if(y <= 0. || v->GetBinLowEdge(i) < ptReportMin - 1e-6) continue;
    TBox *bx = new TBox(v->GetBinLowEdge(i), y*(1. - to->GetBinContent(i)), v->GetBinLowEdge(i+1), y*(1. + to->GetBinContent(i)));
    bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
  }
  const int colPP = TColor::GetColor(hexMC);         // Okabe-Ito blue for the pp reference
  for(int i = 1; i <= pp->GetNbinsX(); i++){
    double y = pp->GetBinContent(i); if(y <= 0. || pp->GetBinLowEdge(i) < ptReportMin - 1e-6) continue;
    TBox *bx = new TBox(pp->GetBinLowEdge(i), y*(1. - toPP->GetBinContent(i)), pp->GetBinLowEdge(i+1), y*(1. + toPP->GetBinContent(i)));
    bx->SetFillStyle(0); bx->SetLineColor(colPP); bx->SetLineWidth(1); bx->Draw();
  }
  for(TH1D *h : {v, pp}) for(int i = 1; i <= h->GetNbinsX(); i++)
    if(h->GetBinLowEdge(i) < ptReportMin - 1e-6 || h->GetBinContent(i) <= 0.){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); }
  styleH(pp, hexMC, markOpenDiamond, 1.3); pp->Draw("E1 X0 same");
  styleH(v, "#000000", markFilledCircle, 1.1); v->Draw("E1 X0 same");

  // CMS label above the frame, luminosities at the right, selection inside
  TLatex la; la.SetNDC();
  la.SetTextFont(62); la.SetTextSize(0.046); la.SetTextAlign(11); la.DrawLatex(0.16, 0.935, "CMS Internal");
  la.SetTextFont(42); la.SetTextSize(0.031); la.SetTextAlign(31); la.DrawLatex(0.96, 0.935, "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)");   // luminosities beside the energy (user, 2026-11-05)
  la.SetTextAlign(11); la.SetTextSize(0.040);
  la.DrawLatex(0.20, 0.235, bLane ? "anti-#it{k}_{T} #it{R} = 0.4 PF #it{b} jets, |#it{#eta}^{jet}| < 1.6" : "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
  // legend: marker and its systematic box in one entry each ("pf")
  TLegend *lg = makeLegend(0.60, 0.72, 0.93, 0.88, 0.050);
  TH1D *lv = (TH1D*) v->Clone("legPbPb");  lv->SetFillColorAlpha(col, 0.30); lv->SetLineColor(col);
  TH1D *lp = (TH1D*) pp->Clone("legPP");   lp->SetFillStyle(0);              lp->SetLineColor(colPP);
  lg->AddEntry(lv, clsLabel, "pf"); lg->AddEntry(lp, "pp", "pf"); lg->Draw();

  TString tagS = tag; TString base = tagS; base.ReplaceAll("_JEUppCorr", ""); base.ReplaceAll("_JEUppUncorr", "");
  TString sfx = tagS.Contains("JEUppCorr") ? "_JEUppCorr" : tagS.Contains("JEUppUncorr") ? "_JEUppUncorr" : "";
  savePdfTight(cv, Form("%s/figures/systematics/%sJetsPerZ_%s_spectrum_%s_withSys%s%s.pdf", repo, bLane ? "b" : "incl", base.Data(), cls, sfx.Data(), drawMax > 0. ? Form("_to%.0f", drawMax) : ""));
  delete cv; fo->Close();
}
