// Same-sign background subtraction behind N_Z in calculateJetsPerZ.cc, per
// system: the opposite-sign dimuon mass, the same-sign spectrum scaled so its
// out-of-peak integral matches the opposite-sign one, and their difference,
// whose integral over 60-120 GeV is the (pre-efficiency) N_Z. Out-of-peak =
// 60-75 and 105-120 GeV (shaded); the scanned axis stops at 60-120, so these
// are the only sidebands available. k = OS_side / SS_side is taken per coarse
// class from the summed 5% slices, as in calculateJetsPerZ.cc. Linear axis,
// 3 GeV bins (the scan's 1 GeV bins leave the scaled same-sign mostly empty
// bins times k), shown per GeV.
//
// Inputs: the Z-count files of calculateJetsPerZ.cc
//   PbPb  2026-09-24 ultraFine SingleMuon scan, 5% slices summed per class
//   pp    2026-05-04 SingleMuon scan (sibling repo, read only)
// Outputs:
//   figures/dimuonMass/dimuonMass_sameSignSubtraction_coarseCent.pdf        2x3 grid
//   figures/dimuonMass/dimuonMass_sameSignSubtraction_<pp|0to10pct|...>.pdf one per system
//
// Usage: root -l -b -q plotDimuonMass_sameSignSubtraction_coarseCent.C
// Run from: src/plots/dimuonMass/
#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/plotting/plotStyle.h"

const double zMassLo = 60., zMassHi = 120., zPeakLo = 75., zPeakHi = 105.;
const int    rebinBy = 3;   // 60/3 = 20 bins; 75 and 105 stay on edges

static double count(TH1D *h, double lo, double hi){
  return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6));
}

static void drawPanel(TH1D *os, TH1D *ss, const char *label, const char *tag,
                      double tSize, double lSize, TLegend *leg, bool fillLegend, double headroom){
  const double osSide = count(os, zMassLo, zPeakLo) + count(os, zPeakHi, zMassHi);
  const double ssSide = count(ss, zMassLo, zPeakLo) + count(ss, zPeakHi, zMassHi);
  const double k = ssSide > 0. ? osSide/ssSide : 0.;

  TH1D *o = (TH1D*) os->Rebin(rebinBy, Form("os_%s", tag));
  TH1D *s = (TH1D*) ss->Rebin(rebinBy, Form("ssk_%s", tag));
  o->SetDirectory(nullptr); s->SetDirectory(nullptr);
  s->Scale(k);
  TH1D *d = (TH1D*) o->Clone(Form("sub_%s", tag)); d->SetDirectory(nullptr);
  d->Add(s, -1.);

  double eSub;
  const double nOS  = count(o, zMassLo, zMassHi);
  const double nSub = d->IntegralAndError(d->FindBin(zMassLo + 1e-6), d->FindBin(zMassHi - 1e-6), eSub);
  printf("%-14s k = %6.2f  OS %9.1f  k*SS %8.1f  OS - k*SS %9.1f +- %6.1f (stat, OS and SS only)  removed %.1f%%\n",
         label, k, nOS, count(s, zMassLo, zMassHi), nSub, eSub, 100.*(1. - nSub/nOS));

  // counts above, densities below
  o->Scale(1./rebinBy); s->Scale(1./rebinBy); d->Scale(1./rebinBy);

  styleH(o, hexData, markFilledCircle, 0.9);
  styleH(s, okabeHex[1], markOpenSquare, 0.9);
  styleH(d, hexCorrected, markOpenDiamond, 1.2);
  o->SetTitle("");
  o->GetXaxis()->SetTitle("#it{m}_{#mu#mu} [GeV]");
  o->GetYaxis()->SetTitle("pairs / GeV");
  o->GetXaxis()->SetTitleSize(tSize); o->GetYaxis()->SetTitleSize(tSize);
  o->GetXaxis()->SetLabelSize(lSize); o->GetYaxis()->SetLabelSize(lSize);
  o->GetYaxis()->SetTitleOffset(1.45);

  double yMin = 0.;
  for(TH1D *h : {s, d}) for(int b = 1; b <= h->GetNbinsX(); b++)
    yMin = std::min(yMin, h->GetBinContent(b) - h->GetBinError(b));
  const double yMax = headroom*(o->GetMaximum() + o->GetBinError(o->GetMaximumBin()));
  yMin = yMin < 0. ? 1.1*yMin : 0.;
  o->GetYaxis()->SetRangeUser(yMin, yMax);
  o->Draw("e1");

  TBox *box = new TBox(); box->SetFillColorAlpha(kGray, 0.45);
  box->DrawBox(zMassLo, yMin, zPeakLo, yMax);
  box->DrawBox(zPeakHi, yMin, zMassHi, yMax);
  TLine *z = new TLine(); z->SetLineStyle(2); z->SetLineColor(kGray+2);
  z->DrawLine(zMassLo, 0., zMassHi, 0.);

  s->Draw("e1 same");
  d->Draw("e1 same");
  o->Draw("e1 same");
  gPad->RedrawAxis();

  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(1.25*tSize);
  t.DrawLatex(0.20, 0.86, label);
  t.SetTextSize(tSize);
  t.DrawLatex(0.20, 0.80, Form("k = %.1f", k));
  t.DrawLatex(0.20, 0.74, Form("#it{N}_{OS} = %.0f", nOS));
  t.DrawLatex(0.20, 0.68, Form("#it{N}_{OS} #minus k#it{N}_{SS} = %.0f", nSub));
  t.DrawLatex(0.20, 0.62, Form("removed %.1f%%", 100.*(1. - nSub/nOS)));

  if(fillLegend){
    leg->AddEntry(o, "opposite sign (OS)", "pe");
    leg->AddEntry(s, "same sign #times k", "pe");
    leg->AddEntry(d, "OS #minus k #times SS", "pe");
    leg->AddEntry(box, "out-of-peak (sets k)", "f");
  }
}

void plotDimuonMass_sameSignSubtraction_coarseCent(){

  const char *fPbPb = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
  const char *fPP   = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-5-4.root";

  TFile *fa = TFile::Open(fPbPb), *fp = TFile::Open(fPP);
  if(!fa || !fp){ printf("ERROR: input missing\n"); return; }

  TH1D *os[5], *ss[5];
  TString lab[5] = {"pp", TString::Format("PbPb %s", coarseLabel[0]), TString::Format("PbPb %s", coarseLabel[1]), TString::Format("PbPb %s", coarseLabel[2]), TString::Format("PbPb %s", coarseLabel[3])};
  const char *tag[5] = {"pp", coarseTag[0], coarseTag[1], coarseTag[2], coarseTag[3]};
  fp->GetObject("h_dimuonMass", os[0]);
  fp->GetObject("h_dimuonMass_sameSign", ss[0]);
  for(int ci = 0; ci < NCoarse; ci++){
    os[ci+1] = coarseSum1(fa, "h_dimuonMass", ci, "os");
    ss[ci+1] = coarseSum1(fa, "h_dimuonMass_sameSign", ci, "ss");
  }
  for(int i = 0; i < 5; i++) if(!os[i] || !ss[i]){ printf("ERROR: histogram missing for %s\n", lab[i].Data()); return; }

  initPlotStyle();
  gSystem->mkdir("../../../figures/dimuonMass", true);

  // ---- one panel per system
  for(int i = 0; i < 5; i++){
    TCanvas *c = new TCanvas(Form("c_%s", tag[i]), "", 700, 650);
    c->SetLeftMargin(0.17); c->SetBottomMargin(0.13); c->SetTopMargin(0.06); c->SetRightMargin(0.04);
    TLegend *leg = makeLegend(0.58, 0.70, 0.94, 0.92, 0.034);
    drawPanel(os[i], ss[i], lab[i].Data(), Form("%s_single", tag[i]), 0.044, 0.040, leg, true, 1.8);
    leg->Draw();
    savePdfTight(c, Form("../../../figures/dimuonMass/dimuonMass_sameSignSubtraction_%s.pdf", tag[i]));
  }

  // ---- grid
  TCanvas *c = new TCanvas("cDimuSS", "", 1500, 900);
  c->Divide(3, 2, 0.002, 0.002);
  TLegend *leg = makeLegend(0.12, 0.50, 0.85, 0.85, 0.058);
  for(int i = 0; i < 5; i++){
    c->cd(i+1);
    gPad->SetLeftMargin(0.17); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.06); gPad->SetRightMargin(0.03);
    drawPanel(os[i], ss[i], lab[i].Data(), tag[i], 0.050, 0.046, leg, i == 0, 1.3);
  }
  c->cd(6);
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.055);
  t.DrawLatex(0.12, 0.90, "Same-sign subtraction for #it{N}_{Z}");
  t.SetTextSize(0.045);
  t.DrawLatex(0.12, 0.40, "k = OS / SS over 60-75 and 105-120 GeV");
  t.DrawLatex(0.12, 0.33, "#it{N}_{Z} = (OS #minus k SS) over 60-120 GeV, pre-eff.");
  t.DrawLatex(0.12, 0.26, "PbPb: 5% slices summed per class");
  t.DrawLatex(0.12, 0.19, "tight muons, #it{p}_{T}^{#mu} > 15 GeV");
  leg->Draw();
  savePdfTight(c, "../../../figures/dimuonMass/dimuonMass_sameSignSubtraction_coarseCent.pdf");
  return;
}
