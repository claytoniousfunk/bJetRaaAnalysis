// Central b-template shape vs data at high jet pT, PF jets (2026-10-08 study).
// Question: in 0-10% at 150-300 GeV the data sit BELOW the PYTHIA+HYDJET b
// template's ptRel tail, so extending the fit range lowers the purity. Which
// template knob, if any, describes the whole 0-10 GeV shape?
//
// Per class, window 150-300 GeV (150-200 and 200-300 merged for statistics):
//   A. the nominal fit (fixed-component fakes, fit edge = the nominal 0-5 GeV
//      domain's light+c 0.98 edge) shown over the whole 0-10 GeV scan axis --
//      the tail beyond the edge is the fit's EXTRAPOLATION; data vs model per bin
//   B. knob scan, each variant refitted over the WHOLE 0-10 GeV range (the
//      shape test): extra axis smearing of the PYTHIA+HYDJET templates
//      (axisSigmaExtraPbPbPF), the g->bb share of the b template, and the pp
//      PYTHIA b template smeared to the window's sigma in place of the
//      PYTHIA+HYDJET b. Reported: purity, chi2/ndf, data / model above 4.5 GeV
//   C. muon pT of the tagged jets, data vs PYTHIA+HYDJET (all flavors; the
//      PYTHIA+HYDJET scan has no per-flavor muon pT), normalised shapes
//
// Inputs as the nominal purity (caloJetBPurityFit_PbPb.h, setJetCollection("PFJets")).
// Outputs: figures/bPurity/PFJets_PbPb/bTemplateShape/{dataVsModel_150-300,knobScan_tail,muonPt_150-300}.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q studyBTemplateShape_PF_PbPb.C
#include "RooMsgService.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

namespace sbt {
const double wLo = 150., wHi = 300., tailFrom = 4.5;
const char *figDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity/PFJets_PbPb/bTemplateShape/";
struct Var { const char *name; double sigExtra; double gsShare; bool ppB; };   // gsShare < 0: natural; ppB: pp b smeared
// one fit; edge = upper fit edge; returns purity, chi2/ndf and data/model above tailFrom over the 0-10 domain
struct Res { double p = 0, ep = 0, chi2 = 0, tail = 0, etail = 0; int ndf = 0; FitRes fr; TH1D *d = nullptr; std::vector<TH1D*> v; };
Res fitVar(TFile *fD, PHFiles &ph, int c, const Var &var, double edge){
  Res R;
  axisSigmaExtraPbPbPF = var.sigExtra;
  TH1D *d = dataWin(fD, c, wLo, wHi);
  Tpl t = buildTemplatesPbPb(ph, c, wLo, wHi);
  TH1D *b = nullptr;
  if(var.ppB){   // pp PYTHIA b (+g->bb, natural mix of the pp sample) smeared to the window's sigma
    const double sg = fitAxisSigma(ph, c, wLo, wHi);
    int k = 0; while(k < NAxisSmearPP-2 && sg > axisSmearSigmaPP[k+1]) k++;
    double fr = (sg - axisSmearSigmaPP[k])/(axisSmearSigmaPP[k+1] - axisSmearSigmaPP[k]);
    TH1D *a = ppSmearShape({"b", "bGS"}, k, wLo, wHi), *a2 = ppSmearShape({"b", "bGS"}, k+1, wLo, wHi);
    a->Scale((1. - fr)/a->Integral()); a2->Scale(fr/a2->Integral()); a->Add(a2); delete a2;
    b = a; b->Scale(1./b->Integral());
  } else b = bWithGS(t, var.gsShare < 0. ? t.fGSnat : var.gsShare);
  R.fr = fitNominal(d, b, t, fitLo, edge, &R.v);
  double e; R.p = purityFull(R.fr, R.v, 1, d, fitLo, edge, &e); R.ep = e;
  // chi2 over the whole domain with the fitted model (fit range = whole domain in the scan)
  R.chi2 = R.fr.chi2; R.ndf = R.fr.ndf;
  // tail: data vs model above tailFrom; the model there = the fitted components extended with the templates
  const int t1 = d->FindBin(tailFrom + 1e-6), nB = d->GetNbinsX();
  const int b1 = d->FindBin(fitLo + 1e-6), b2 = d->FindBin(edge - 1e-6);
  const double nIn = d->Integral(b1, b2);
  double mT = 0.;
  { const double wb = R.fr.fb*nIn/R.v[0]->Integral(b1, b2), wl = (1. - R.fr.fb - (activeFakeTpl ? activeFakeTpl->Integral(b1, b2)/nIn : 0.))*nIn/R.v.back()->Integral(b1, b2);
    for(int i = t1; i <= nB; i++){ mT += wb*R.v[0]->GetBinContent(i) + wl*R.v.back()->GetBinContent(i); if(activeFakeTpl) mT += activeFakeTpl->GetBinContent(i); } }
  const double dT = d->Integral(t1, nB);
  R.tail = mT > 0. ? dT/mT : 0.; R.etail = mT > 0. ? sqrt(TMath::Max(dT, 1.))/mT : 0.;
  R.d = d;
  axisSigmaExtraPbPbPF = 0.;
  return R;
}
} // namespace sbt
using namespace sbt;

void studyBTemplateShape_PF_PbPb(){
  setJetCollection("PFJets");
  RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  initPlotStyle(); gSystem->mkdir(figDir, true);
  TFile *fD = TFile::Open(dataPathPbPb); PHFiles ph; if(!fD || !openPH(ph)){ printf("ERROR: inputs\n"); return; }

  // nominal edge per class from the 0-5 GeV domain
  double edgeNom[NCls];
  setPtRelMax(5.);
  for(int c = 0; c < NCls; c++){ Tpl t = buildTemplatesPbPb(ph, c, wLo, wHi); edgeNom[c] = lightTailEdge(t); }
  setPtRelMax(10.);

  // ---- A: nominal fit, shown over 0-10
  printf("A. nominal fit (fit 0-edge), 150-300 GeV, data vs model over 0-10 GeV (beyond the edge: extrapolation)\n");
  Res nomR[NCls];
  for(int c = 0; c < NCls; c++){
    nomR[c] = fitVar(fD, ph, c, {"nominal", 0., -1., false}, edgeNom[c]);
    Res &R = nomR[c];
    printf("%s  edge %.1f  purity %.3f +- %.3f  chi2/ndf (in range) %.1f/%d   data %.0f\n   bin      data    model    data/model\n", clsTag[c], edgeNom[c], R.p, R.ep, R.chi2, R.ndf, R.d->Integral());
    const int b1 = R.d->FindBin(1e-6), b2 = R.d->FindBin(edgeNom[c] - 1e-6); const double nIn = R.d->Integral(b1, b2);
    const double wb = R.fr.fb*nIn/R.v[0]->Integral(b1, b2), phiV = activeFakeTpl ? activeFakeTpl->Integral(b1, b2)/nIn : 0., wl = (1. - R.fr.fb - phiV)*nIn/R.v.back()->Integral(b1, b2);
    for(int i = 1; i <= R.d->GetNbinsX(); i++){
      double m = wb*R.v[0]->GetBinContent(i) + wl*R.v.back()->GetBinContent(i) + (activeFakeTpl ? activeFakeTpl->GetBinContent(i) : 0.);
      if(R.d->GetBinLowEdge(i) >= 2.0 - 1e-6) printf("   %4.1f-%4.1f %6.0f  %7.1f   %5.2f%s\n", R.d->GetBinLowEdge(i), R.d->GetBinLowEdge(i+1), R.d->GetBinContent(i), m, m > 0 ? R.d->GetBinContent(i)/m : 0., R.d->GetBinLowEdge(i) >= edgeNom[c] - 1e-6 ? "   (extrapolated)" : "");
    }
    printf("   above %.1f GeV: data / model = %.2f +- %.2f\n", tailFrom, R.tail, R.etail);
  }

  // ---- B: knob scan, whole-shape fits
  std::vector<Var> vars = {{"nominal (PH b, natural g#rightarrowb#bar{b})", 0., -1., false},
                           {"PH, extra axis #sigma 0.004", 0.004, -1., false}, {"PH, extra axis #sigma 0.008", 0.008, -1., false},
                           {"PH b, g#rightarrowb#bar{b} share 0", 0., 0., false}, {"PH b, g#rightarrowb#bar{b} share 0.5", 0., 0.5, false}, {"PH b, g#rightarrowb#bar{b} share 1", 0., 1.0, false},
                           {"pp PYTHIA b, smeared to #sigma", 0., -1., true}};
  printf("\nB. knob scan, fit over the WHOLE 0-10 GeV (shape test), 150-300 GeV\n%-46s", "variant");
  for(int c = 0; c < NCls; c++) printf(" | %-31s", Form("%s: purity  chi2/ndf  tail d/m", clsTag[c])); printf("\n");
  std::vector<std::vector<Res>> scan(vars.size(), std::vector<Res>(NCls));
  for(size_t k = 0; k < vars.size(); k++){
    TString nm = vars[k].name; nm.ReplaceAll("#sigma", "sigma").ReplaceAll("g#rightarrowb#bar{b}", "g->bb");
    printf("%-46s", nm.Data());
    for(int c = 0; c < NCls; c++){ scan[k][c] = fitVar(fD, ph, c, vars[k], 10.); Res &R = scan[k][c];
      printf(" | %.3f  %5.1f/%-3d  %.2f+-%.2f   ", R.p, R.chi2, R.ndf, R.tail, R.etail); }
    printf("\n");
  }

  // ---- C: muon pT, data vs PYTHIA+HYDJET (all flavors), normalised
  printf("\nC. tagged-jet muon pT, 150-300 GeV, normalised: data / PYTHIA+HYDJET (all flavors)\n");
  TH1D *muD[NCls], *muM[NCls];
  for(int c = 0; c < NCls; c++){
    muD[c] = projWinCls(fD, "h_mupt_recoJetPt_inclRecoMuonTag_triggerOn_C%d", c, wLo, wHi);
    muM[c] = projWinCls(phFile(ph, kDiJet, wLo), "h_mupt_recoJetPt_inclRecoMuonTag_triggerOn_allJets_C%dT0", c, wLo, wHi);
    if(!muD[c] || !muM[c]){ printf("  %s: muon pT histograms missing\n", clsTag[c]); continue; }
    muD[c]->Rebin(5); muM[c]->Rebin(5);
    muD[c]->Scale(1./muD[c]->Integral()); muM[c]->Scale(1./muM[c]->Integral());
    printf("  %s  <pT_mu> data %.1f, MC %.1f |", clsTag[c], muD[c]->GetMean(), muM[c]->GetMean());
    for(int i = 1; i <= muD[c]->GetNbinsX(); i++){ double lo = muD[c]->GetBinLowEdge(i); if(lo < 15. - 1e-6 || lo > 60.) continue; if(muM[c]->GetBinContent(i) > 0) printf(" %2.0f:%.2f", lo, muD[c]->GetBinContent(i)/muM[c]->GetBinContent(i)); }
    printf("\n");
  }

  // ---- figures
  // 1. data vs nominal model over 0-10, with the fit edge; ratio panel
  { TCanvas *cv = new TCanvas("cA", "", 1100, 1000); cv->Divide(2, 2, 0.001, 0.001);
    for(int c = 0; c < NCls; c++){
      cv->cd(c + 1); Res &R = nomR[c];
      gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
      const int b1 = R.d->FindBin(1e-6), b2 = R.d->FindBin(edgeNom[c] - 1e-6); const double nIn = R.d->Integral(b1, b2);
      const double wb = R.fr.fb*nIn/R.v[0]->Integral(b1, b2), phiV = activeFakeTpl ? activeFakeTpl->Integral(b1, b2)/nIn : 0., wl = (1. - R.fr.fb - phiV)*nIn/R.v.back()->Integral(b1, b2);
      TH1D *rr = (TH1D*) R.d->Clone(Form("rr%d", c)); rr->SetDirectory(nullptr);
      for(int i = 1; i <= rr->GetNbinsX(); i++){ double m = wb*R.v[0]->GetBinContent(i) + wl*R.v.back()->GetBinContent(i);
        if(m > 0){ rr->SetBinContent(i, R.d->GetBinContent(i)/m); rr->SetBinError(i, R.d->GetBinError(i)/m); } else { rr->SetBinContent(i, -999.); rr->SetBinError(i, 0.); } }
      TH1F *fr = gPad->DrawFrame(0., 0., 10., 2.5); fr->GetXaxis()->SetTitle("#it{p}_{T}^{rel} [GeV]"); fr->GetYaxis()->SetTitle("data / nominal model");
      fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleOffset(1.3);
      TBox *bx = new TBox(edgeNom[c], 0., 10., 2.5); bx->SetFillColorAlpha(kGray, 0.35); bx->Draw();
      TLine *l = new TLine(0., 1., 10., 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw();
      styleH(rr, hexData, markFilledCircle, 1.1); rr->Draw("E1 X0 same");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.048);
      la.DrawLatex(0.17, 0.935, Form("PbPb %s, %.0f-%.0f GeV, PF jets", clsName[c], wLo, wHi));
      la.SetTextSize(0.040); la.DrawLatex(0.17, 0.85, Form("fit 0-%.1f GeV (grey: extrapolated), purity %.2f", edgeNom[c], R.p));
    }
    savePdfTight(cv, Form("%sdataVsModel_150-300.pdf", figDir)); delete cv; }
  // 2. knob scan: tail data/model per variant and class
  { TCanvas *cv = new TCanvas("cB", "", 900, 650); gPad->SetLeftMargin(0.12); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.40); gPad->SetTopMargin(0.06);
    const int nV = vars.size();
    TH1F *fr = gPad->DrawFrame(-0.5, 0., nV - 0.5, 2.0); fr->GetYaxis()->SetTitle(Form("data / model above %.1f GeV", tailFrom)); fr->GetXaxis()->SetLabelSize(0);
    TLine *l = new TLine(-0.5, 1., nV - 0.5, 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw();
    const int mk[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross}; const char *hx[4] = {okabeHex[6], okabeHex[5], okabeHex[3], okabeHex[0]};
    TLegend *lg = makeLegend(0.70, 0.75, 0.96, 0.93, 0.035);
    for(int c = 0; c < NCls; c++){
      TGraphErrors *g = new TGraphErrors();
      for(int k = 0; k < nV; k++){ g->SetPoint(k, k, scan[k][c].tail); g->SetPointError(k, 0., scan[k][c].etail); }
      g->SetMarkerStyle(mk[c]); g->SetMarkerColor(TColor::GetColor(hx[c])); g->SetLineColor(TColor::GetColor(hx[c])); g->SetMarkerSize(mk[c] == markFilledDiamond ? 1.8 : 1.2);
      g->Draw("P same"); lg->AddEntry(g, clsName[c], "pe");
    }
    lg->Draw();
    TLatex la; la.SetTextFont(42); la.SetTextSize(0.030); la.SetTextAngle(35); la.SetTextAlign(33);
    for(int k = 0; k < nV; k++) la.DrawLatex(k, -0.05, vars[k].name);
    TLatex lt; lt.SetNDC(); lt.SetTextFont(42); lt.SetTextSize(0.040); lt.DrawLatex(0.13, 0.955, Form("PbPb, %.0f-%.0f GeV, whole-shape fits 0-10 GeV, PF jets", wLo, wHi));
    savePdfTight(cv, Form("%sknobScan_tail.pdf", figDir)); delete cv; }
  // 3. muon pT ratio
  { TCanvas *cv = new TCanvas("cC", "", 800, 620); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06);
    TH1F *fr = gPad->DrawFrame(15., 0., 80., 2.0); fr->GetXaxis()->SetTitle("#it{p}_{T}^{#mu} [GeV]"); fr->GetYaxis()->SetTitle("data / PYTHIA+HYDJET (shapes)");
    TLine *l = new TLine(15., 1., 80., 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw();
    const int mk[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross}; const char *hx[4] = {okabeHex[6], okabeHex[5], okabeHex[3], okabeHex[0]};
    TLegend *lg = makeLegend(0.70, 0.74, 0.96, 0.92, 0.038);
    for(int c = 0; c < NCls; c++){ if(!muD[c] || !muM[c]) continue;
      TH1D *r = (TH1D*) muD[c]->Clone(Form("mur%d", c)); r->Divide(muM[c]);
      styleH(r, hx[c], mk[c], mk[c] == markFilledDiamond ? 1.8 : 1.1); r->Draw("E1 X0 same"); lg->AddEntry(r, clsName[c], "pe"); }
    lg->Draw();
    TLatex lt; lt.SetNDC(); lt.SetTextFont(42); lt.SetTextSize(0.040); lt.DrawLatex(0.15, 0.955, Form("tagged jets %.0f-%.0f GeV, PF jets; MC all flavors", wLo, wHi));
    savePdfTight(cv, Form("%smuonPt_150-300.pdf", figDir)); delete cv; }
  setPtRelMax(5.);
  printf("\nfigures in %s\n", figDir);
}
