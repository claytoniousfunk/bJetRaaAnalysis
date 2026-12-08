// Study (2026-10-12, user): fit the 0-10% and 10-30% PbPb data with ptRel
// templates built from the merged 0-30% PYTHIA+HYDJET (setTemplateMerge0to30,
// caloJetBPurityFit_PbPb.h) instead of each class's own MC. If the two classes'
// template shapes agree, merging them is legitimate and halves the
// template-statistics part of the purity systematic (tplStat, 2-5% of the
// 5-10% total in 0-10%). The nominal fit configuration is otherwise untouched
// (PFJets: 2 templates, natural g->bb share, smeared-pp light, fakes as a fixed
// component, upper edge at the light+c 0.98 quantile), and the unmerged pass
// here is checked against plotBPurity_caloJets_PbPb.C's stored purities.
//
// Outputs
//   rootFiles/bPurityResults/bPurity_PFJets_PbPb_tpl0to30.root
//     h_bPurity_2tpl_naturalGS_C<n>   own-class templates (nominal, recomputed)
//     h_bPurity_2tpl_tpl0to30_C<n>    0-30% templates (C1, C2; C3, C4 copied)
//     h_chi2ndf_{nominal,tpl0to30}_C<n>
//   figures/bPurity/PFJets_PbPb/tpl0to30/
//     templateShapes_jetPt<lo>-<hi>.pdf   b and light+c shapes: 0-10%, 10-30%, 0-30%, ratios to 0-30%
//     purity_ownVsMerged.pdf              purity per class, own vs merged templates, ratio
//     bJetRZ_ownVsMerged.pdf              b-jet R_Z (reverse-unfold nominal) rescaled by the purity
//                                         ratio per bin -- an estimate, the chain is not rerun
//                                         (the unfolding mixes neighbouring bins at the few-% level)
// Usage, from src/plots/bPurity/:  root -l -b -q studyMergedTemplates0to30_PF.C
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TStyle.h"
#include "RooMsgService.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

namespace mt030 {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *figDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity/PFJets_PbPb/tpl0to30";
const char *outRoot = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bPurity_PFJets_PbPb_tpl0to30.root";
const char *rzPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold.root";
const char *storedPur = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bPurity_PFJets_PbPb.root";
const double shapeWin[2][2] = {{80., 100.}, {120., 150.}};
TH1D* bookPt(const char *n, const char *t){ TH1D *h = new TH1D(n, t, NPt, ptEdges); h->SetDirectory(nullptr); return h; }
TH1D* disp(TH1D *h05, const char *n){ TH1D *r = rebinFit05(h05, n); r->Scale(1./r->Integral()); divideByBinwidth(r); return r; }
}
using namespace mt030;

void studyMergedTemplates0to30_PF()
{
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  setJetCollection("PFJets");
  gSystem->mkdir(figDir, kTRUE);
  TFile *fD = TFile::Open(dataPathPbPb);
  PHFiles ph;
  if(!fD || fD->IsZombie() || !openPH(ph)){ printf("ERROR: cannot open inputs\n"); return; }

  // ---- purities, own-class and merged templates, classes 0-10% and 10-30%
  const int NM = 2; const char *mTag[NM] = {"naturalGS", "tpl0to30"}, *mLabel[NM] = {"own-class templates", "0-30% templates"};
  TH1D *pur[NM][NCls], *chi[NM][NCls];
  for(int m = 0; m < NM; m++) for(int c = 0; c < NCls; c++){
    pur[m][c] = bookPt(Form("h_bPurity_2tpl_%s_%s", mTag[m], clsTag[c]), Form("%s, %s;#it{p}_{T}^{jet} [GeV];b purity", mLabel[m], clsName[c]));
    chi[m][c] = bookPt(Form("h_chi2ndf_%s_%s", m == 0 ? "nominal" : mTag[m], clsTag[c]), Form("fit chi2/ndf, %s, %s", mLabel[m], clsName[c]));
  }
  // template shapes kept for the comparison windows: [mode][class][window] b (natural GS mix) and light+c
  TH1D *shB[3][2] = {{nullptr}}, *shL[3][2] = {{nullptr}};   // 0: 0-10% own, 1: 10-30% own, 2: 0-30%
  for(int m = 0; m < NM; m++){
    setTemplateMerge0to30(m == 1);
    printf("\n=== %s ===\n", mLabel[m]);
    for(int c = 0; c < 2; c++){
      for(int i = 0; i < NPt; i++){
        const double lo = ptEdges[i], hi = ptEdges[i+1];
        TH1D *d05 = dataWin(fD, c, lo, hi);
        if(!d05) return;
        Tpl t = buildTemplatesPbPb(ph, c, lo, hi);
        for(int w = 0; w < 2; w++) if(lo == shapeWin[w][0] && hi == shapeWin[w][1]){
          const int k = m == 0 ? c : 2;
          if(!shB[k][w]){ shB[k][w] = bWithGS(t, t.fGSnat); shL[k][w] = (TH1D*) t.lc->Clone(Form("shL%d_%d", k, w)); shL[k][w]->SetDirectory(nullptr); }
        }
        if(!fittable(d05)){ printf("%s %3.0f-%-5.0f not fitted\n", clsName[c], lo, hi); continue; }
        TH1D *bNat = bWithGS(t, t.fGSnat);
        const double hiFit = lightTailEdge(t);
        std::vector<TH1D*> v;
        FitRes r = fitNominal(d05, bNat, t, fitLo, hiFit, &v);
        double e; double p = purityFull(r, v, 1, d05, fitLo, hiFit, &e);
        { const double k = fakeKeepFrac(); p *= k; e *= k; }
        pur[m][c]->SetBinContent(i+1, p); pur[m][c]->SetBinError(i+1, e);
        chi[m][c]->SetBinContent(i+1, r.ndf > 0 ? r.chi2/r.ndf : 0.);
        printf("%s %3.0f-%-5.0f purity %.3f +- %.3f  chi2/ndf %.1f/%d  fit 0-%.1f  truth %.3f  bGS nat %.2f\n", clsName[c], lo, hi, p, e, r.chi2, r.ndf, hiFit, t.truthB, t.fGSnat);
        deleteComps(r); delete bNat; delete d05;
        delete t.bFC; delete t.bGS; delete t.lc; delete t.c; delete t.l;
      }
    }
  }
  setTemplateMerge0to30(false);
  // C3, C4: unchanged, copied from the stored nominal
  TFile *fS = TFile::Open(storedPur);
  for(int c = 0; c < NCls; c++){
    TH1D *hs = nullptr; if(fS) fS->GetObject(Form("h_bPurity_2tpl_naturalGS_%s", clsTag[c]), hs);
    if(!hs) continue;
    if(c >= 2) for(int m = 0; m < NM; m++) for(int i = 1; i <= NPt; i++){ pur[m][c]->SetBinContent(i, hs->GetBinContent(i)); pur[m][c]->SetBinError(i, hs->GetBinError(i)); }
    else { double dmax = 0.; for(int i = 1; i <= NPt; i++) if(hs->GetBinContent(i) > 0.) dmax = TMath::Max(dmax, fabs(pur[0][c]->GetBinContent(i) - hs->GetBinContent(i)));
      printf("check %s: own-class purity vs stored nominal, max |diff| = %.4f%s\n", clsName[c], dmax, dmax > 1e-3 ? "  <-- NOT reproduced" : ""); }
  }

  // ---- figure: template shapes, three sources, ratios to 0-30%
  const char *srcLabel[3] = {"0-10% MC", "10-30% MC", "0-30% MC"}, *srcHex[3] = {"#D55E00", "#0072B2", "#000000"};
  for(int w = 0; w < 2; w++){
    if(!shB[0][w] || !shB[1][w] || !shB[2][w]) continue;
    TCanvas *cv = new TCanvas(Form("cSh%d", w), "", 1400, 700); cv->Divide(2, 1, 0.002, 0.002);
    for(int f = 0; f < 2; f++){
      cv->cd(f+1); TPad *pTop, *pBot; splitPads(pTop, pBot);
      TH1D *d[3]; double ymax = 0.;
      for(int k = 0; k < 3; k++){ d[k] = disp(f == 0 ? shB[k][w] : shL[k][w], Form("sh%d_%d_%d", f, k, w)); styleH(d[k], srcHex[k], k == 0 ? markFilledCircle : k == 1 ? markFilledSquare : markFilledDiamond, 1.1); ymax = TMath::Max(ymax, d[k]->GetMaximum()); }
      pTop->cd();
      d[2]->SetTitle(""); d[2]->SetMinimum(0.); d[2]->SetMaximum(1.4*ymax); d[2]->GetXaxis()->SetLabelSize(0);
      d[2]->GetYaxis()->SetTitle("(1/#it{N}) d#it{N}/d#it{p}_{T}^{rel} [GeV^{-1}]"); d[2]->GetYaxis()->SetTitleSize(0.055); d[2]->GetYaxis()->SetTitleOffset(1.3); d[2]->GetYaxis()->SetLabelSize(0.045);
      d[2]->Draw("E"); d[0]->Draw("E same"); d[1]->Draw("E same");
      TLegend *lg = makeLegend(0.50, 0.66, 0.93, 0.88, 0.045);
      for(int k = 0; k < 3; k++) lg->AddEntry(d[k], srcLabel[k], "pe"); lg->Draw();
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.048);
      la.DrawLatex(0.19, 0.84, f == 0 ? "#it{b} template (natural g#rightarrowb#bar{b} share)" : "light + #it{c} template");
      la.DrawLatex(0.19, 0.78, Form("PYTHIA+HYDJET, %.0f < #it{p}_{T}^{jet} < %.0f GeV", shapeWin[w][0], shapeWin[w][1]));
      pBot->cd();
      TH1D *r0 = makeRatio(d[0], d[2], Form("shr0_%d_%d", f, w), RatioErr::kBoth), *r1 = makeRatio(d[1], d[2], Form("shr1_%d_%d", f, w), RatioErr::kBoth);
      styleH(r0, srcHex[0], markFilledCircle, 1.1); styleH(r1, srcHex[1], markFilledSquare, 1.1);
      styleRatioAxes(r0, "#it{p}_{T}^{rel} [GeV]", "class / 0-30%"); r0->SetMinimum(0.5); r0->SetMaximum(1.5);
      r0->Draw("E"); unityLine(0., fitHi)->Draw(); r0->Draw("E same"); r1->Draw("E same");
    }
    savePdfTight(cv, Form("%s/templateShapes_jetPt%.0f-%.0f.pdf", figDir, shapeWin[w][0], shapeWin[w][1]));
  }

  // ---- figure: purity own vs merged, two classes with ratio
  {
    TCanvas *cv = new TCanvas("cPur", "", 1400, 700); cv->Divide(2, 1, 0.002, 0.002);
    for(int c = 0; c < 2; c++){
      cv->cd(c+1); TPad *pTop, *pBot; splitPads(pTop, pBot);
      TH1D *a = (TH1D*) pur[0][c]->Clone(Form("pa%d", c)), *b = (TH1D*) pur[1][c]->Clone(Form("pb%d", c));
      styleH(a, hexData, markFilledCircle, 1.2); styleH(b, hexCorrected, markFilledSquare, 1.2);
      pTop->cd(); a->SetTitle(""); a->SetMinimum(0.); a->SetMaximum(1.1); a->GetXaxis()->SetRangeUser(80., 300.); a->GetXaxis()->SetLabelSize(0);
      a->GetYaxis()->SetTitle("#it{b} purity"); a->GetYaxis()->SetTitleSize(0.055); a->GetYaxis()->SetTitleOffset(1.3); a->GetYaxis()->SetLabelSize(0.045);
      a->Draw("E"); b->Draw("E same");
      TLegend *lg = makeLegend(0.20, 0.16, 0.70, 0.32, 0.045); lg->AddEntry(a, mLabel[0], "pe"); lg->AddEntry(b, mLabel[1], "pe"); lg->Draw();
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050); la.DrawLatex(0.20, 0.86, Form("PbPb %s, PF jets", clsName[c]));
      la.SetTextSize(0.040); la.DrawLatex(0.20, 0.80, "errors: fit statistics");
      pBot->cd(); TH1D *r = makeRatio(b, a, Form("pr%d", c), RatioErr::kBoth); styleH(r, hexCorrected, markFilledSquare, 1.2);
      styleRatioAxes(r, "#it{p}_{T}^{jet} [GeV]", "merged / own"); r->SetMinimum(0.8); r->SetMaximum(1.2); r->GetXaxis()->SetRangeUser(80., 300.);
      r->Draw("E"); unityLine(80., 300.)->Draw(); r->Draw("E same");
    }
    savePdfTight(cv, Form("%s/purity_ownVsMerged.pdf", figDir));
  }

  // ---- figure: b-jet R_Z rescaled by the purity ratio (estimate)
  {
    TFile *fR = TFile::Open(rzPath);
    if(fR && !fR->IsZombie()){
      TCanvas *cv = new TCanvas("cRZ", "", 1400, 700); cv->Divide(2, 1, 0.002, 0.002);
      for(int c = 0; c < 2; c++){
        TH1D *h = nullptr; fR->GetObject(Form("h_nom_b_PbPbOverPP_C%d", c+1), h); if(!h) continue;
        TH1D *a = (TH1D*) h->Clone(Form("rza%d", c)), *b = (TH1D*) h->Clone(Form("rzb%d", c)); a->SetDirectory(nullptr); b->SetDirectory(nullptr);
        for(int i = 1; i <= b->GetNbinsX(); i++){
          const double lo = b->GetBinLowEdge(i); const int j = pur[0][c]->FindBin(lo + 1e-6);
          const double p0 = pur[0][c]->GetBinContent(j), p1 = pur[1][c]->GetBinContent(j);
          const bool keep = h->GetBinContent(i) > 0. && p0 > 0. && p1 > 0. && lo >= 80. - 1e-6 && lo < 200. - 1e-6;
          if(!keep){ a->SetBinContent(i, -999.); a->SetBinError(i, 0.); b->SetBinContent(i, -999.); b->SetBinError(i, 0.); continue; }
          b->SetBinContent(i, h->GetBinContent(i)*p1/p0); b->SetBinError(i, h->GetBinError(i)*p1/p0);
        }
        cv->cd(c+1); TPad *pTop, *pBot; splitPads(pTop, pBot);
        styleH(a, hexData, markFilledCircle, 1.2); styleH(b, hexCorrected, markFilledSquare, 1.2);
        pTop->cd(); a->SetTitle(""); a->SetMinimum(0.); a->SetMaximum(1.5); a->GetXaxis()->SetRangeUser(80., 200.); a->GetXaxis()->SetLabelSize(0);
        a->GetYaxis()->SetTitle("#it{b}-jet #it{R}_{Z}"); a->GetYaxis()->SetTitleSize(0.055); a->GetYaxis()->SetTitleOffset(1.3); a->GetYaxis()->SetLabelSize(0.045);
        a->Draw("E"); unityLine(80., 200.)->Draw(); b->Draw("E same"); a->Draw("E same");
        TLegend *lg = makeLegend(0.20, 0.68, 0.75, 0.84, 0.045); lg->AddEntry(a, "nominal (own-class templates)", "pe"); lg->AddEntry(b, "purity from 0-30% templates", "pe"); lg->Draw();
        TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050); la.DrawLatex(0.20, 0.88, Form("PbPb %s / pp", clsName[c]));
        la.SetTextSize(0.036); la.DrawLatex(0.20, 0.18, "estimate: nominal #it{R}_{Z} #times purity ratio per bin, chain not rerun; errors stat."); 
        pBot->cd(); TH1D *r = makeRatio(b, a, Form("rzr%d", c), RatioErr::kNumerator); for(int i = 1; i <= r->GetNbinsX(); i++) r->SetBinError(i, 0.); styleH(r, hexCorrected, markFilledSquare, 1.2);
        styleRatioAxes(r, "#it{p}_{T}^{jet} [GeV]", "merged / nominal"); r->SetMinimum(0.8); r->SetMaximum(1.2); r->GetXaxis()->SetRangeUser(80., 200.);
        r->Draw("P"); unityLine(80., 200.)->Draw(); r->Draw("P same");
      }
      savePdfTight(cv, Form("%s/bJetRZ_ownVsMerged.pdf", figDir));
    }
  }

  TFile *fo = TFile::Open(outRoot, "recreate");
  for(int m = 0; m < NM; m++) for(int c = 0; c < NCls; c++){ pur[m][c]->Write(); chi[m][c]->Write(); }
  TNamed info("info", "PbPb PF b purity: own-class templates (nominal, recomputed) vs 0-30% PYTHIA+HYDJET templates for the 0-10% and 10-30% data (setTemplateMerge0to30); C3, C4 copied from bPurity_PFJets_PbPb.root. Errors: fit statistics.");
  info.Write(); fo->Close();
  printf("written %s\nfigures in %s\n", outRoot, figDir);
}
