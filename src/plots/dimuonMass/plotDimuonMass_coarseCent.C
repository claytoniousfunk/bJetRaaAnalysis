// Dimuon invariant mass in the Z window, pp and the four coarse PbPb classes,
// opposite sign against same sign on a log axis so the same-sign spectrum is
// visible. Counts are quoted for 75 < m < 105 GeV (dotted lines), no
// background subtraction. NOTE: calculateJetsPerZ.cc normalizes by the
// 60-120 GeV count (the published window); both are printed.
//
// Inputs: the Z-count files of calculateJetsPerZ.cc
//   PbPb  2026-09-24 ultraFine SingleMuon scan, 5% slices summed per class
//   pp    2026-05-04 SingleMuon scan (sibling repo, read only)
// Outputs:
//   figures/dimuonMass/dimuonMass_coarseCent.pdf       2x3 grid, all systems
//   figures/dimuonMass/dimuonMass_<pp|0to10pct|...>.pdf one panel per system
//
// Usage: root -l -b -q plotDimuonMass_coarseCent.C
// Run from: src/plots/dimuonMass/
#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/fitParameters/muonRecoEff_tagAndProbe.h"

static void drawPanel(TH1D *os, TH1D *ss, const char *label, double mLo, double mHi,
                      double tSize, double lSize, TLegend *leg, bool fillLegend){
  TH1D *o = (TH1D*) os->Clone(Form("os_%s", label)), *s = (TH1D*) ss->Clone(Form("ss_%s", label));
  o->SetDirectory(nullptr); s->SetDirectory(nullptr);
  styleH(o, hexData, markFilledCircle, 0.9);
  styleH(s, okabeHex[1], markOpenSquare, 0.9);
  o->SetTitle("");
  o->GetXaxis()->SetTitle("#it{m}_{#mu#mu} [GeV]");
  o->GetYaxis()->SetTitle("pairs / GeV");
  o->GetXaxis()->SetTitleSize(tSize); o->GetYaxis()->SetTitleSize(tSize);
  o->GetXaxis()->SetLabelSize(lSize); o->GetYaxis()->SetLabelSize(lSize);
  o->GetYaxis()->SetTitleOffset(1.35);
  double yMax = 30.*o->GetMaximum();
  double yMin = 0.3;
  for(int b = 1; b <= s->GetNbinsX(); b++) if(s->GetBinContent(b) > 0.) yMin = std::min(yMin, 0.5*s->GetBinContent(b));
  o->GetYaxis()->SetRangeUser(yMin, yMax);
  gPad->SetLogy();
  o->Draw("e1");
  s->Draw("e1 same");
  TLine *l = new TLine(); l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(kGray+3);
  l->DrawLine(mLo, yMin, mLo, yMax); l->DrawLine(mHi, yMin, mHi, yMax);
  double e;
  double nOS = o->IntegralAndError(o->FindBin(mLo), o->FindBin(mHi-1e-6), e);
  double nSS = s->Integral(s->FindBin(mLo), s->FindBin(mHi-1e-6));
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(1.25*tSize);
  t.DrawLatex(0.21, 0.86, label);
  t.SetTextSize(tSize);
  t.DrawLatex(0.21, 0.80, Form("#it{N}_{Z} = %.0f, SS %.0f", nOS, nSS));
  if(fillLegend){
    leg->AddEntry(o, "opposite sign", "pe");
    leg->AddEntry(s, "same sign", "pe");
    leg->AddEntry(l, Form("%.0f < #it{m}_{#mu#mu} < %.0f GeV", mLo, mHi), "l");
  }
}

void plotDimuonMass_coarseCent(){

  const char *fPbPb = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
  const char *fPP   = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-5-4.root";
  const double mLo = 75., mHi = 105.;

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

  gStyle->SetOptStat(0);

  // counts, raw and / eps_reco^2, simulation efficiencies as calculateJetsPerZ.cc
  // applies them (useTagAndProbeMuonEff = false); the tag-and-probe values are in
  // muonRecoEff_tagAndProbe.h for comparison
  const double eff[5] = {0.9708, 0.8627, 0.9069, 0.9856, 0.9778};
  printf("%-14s %10s %10s %10s %10s\n", "system", "OS 75-105", "corr", "OS 60-120", "corr");
  for(int i = 0; i < 5; i++){
    double n1 = os[i]->Integral(os[i]->FindBin(75.), os[i]->FindBin(105.-1e-6));
    double n2 = os[i]->Integral(os[i]->FindBin(60.), os[i]->FindBin(120.-1e-6));
    printf("%-14s %10.0f %10.0f %10.0f %10.0f\n", lab[i].Data(), n1, n1/(eff[i]*eff[i]), n2, n2/(eff[i]*eff[i]));
  }

  // ---- one panel per system
  for(int i = 0; i < 5; i++){
    TCanvas *c = new TCanvas(Form("c_%s", tag[i]), "", 700, 650);
    c->SetLeftMargin(0.16); c->SetBottomMargin(0.13); c->SetTopMargin(0.06); c->SetRightMargin(0.04);
    TLegend *leg = makeLegend(0.60, 0.72, 0.94, 0.90, 0.036);
    drawPanel(os[i], ss[i], lab[i].Data(), mLo, mHi, 0.048, 0.042, leg, true);
    leg->Draw();
    savePdfTight(c, Form("../../../figures/dimuonMass/dimuonMass_%s.pdf", tag[i]));
  }

  // ---- grid
  TCanvas *c = new TCanvas("cDimu", "", 1500, 900);
  c->Divide(3, 2, 0.002, 0.002);
  TLegend *leg = makeLegend(0.15, 0.55, 0.85, 0.85, 0.06);
  for(int i = 0; i < 5; i++){
    c->cd(i+1);
    gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.06); gPad->SetRightMargin(0.03);
    drawPanel(os[i], ss[i], lab[i].Data(), mLo, mHi, 0.055, 0.048, leg, i == 0);
  }
  c->cd(6);
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.055);
  t.DrawLatex(0.12, 0.90, "Z #rightarrow #mu#mu candidates");
  t.SetTextSize(0.045);
  t.DrawLatex(0.12, 0.45, "tight muons, #it{p}_{T}^{#mu} > 15 GeV, |#eta^{#mu}| < 2.4");
  t.DrawLatex(0.12, 0.38, "PbPb: 5% slices summed per class");
  t.DrawLatex(0.12, 0.31, "no background subtraction");
  leg->Draw();
  savePdfTight(c, "../../../figures/dimuonMass/dimuonMass_coarseCent.pdf");
  return;
}
