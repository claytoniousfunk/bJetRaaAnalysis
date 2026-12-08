// g->bb enhancement only at low jet pT (2026-10-09, user): the b template's g->bb
// share at PYTHIA's natural value + 0.175 (the calo-chain enhancement) for windows
// ending at or below 120 GeV, the natural share (PF nominal) above. PbPb per class,
// nominal fit otherwise (fake-ptRel fixed component, smeared-pp light, extra axis
// sigma table as in the header). Compared with the nominal purity; pp from
// studyBGSLowPt_PF_pp.C if its output exists. Study only: the nominal is unchanged.
// Output: figures/bPurity/PFJets_PbPb/bGSLowPt/bPurity_bGSLowPt.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q studyBGSLowPt_PF_pp.C; root -l -b -q studyBGSLowPt_PF.C
#include "RooMsgService.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"
void studyBGSLowPt_PF(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); initPlotStyle();
  TFile *fD = TFile::Open(dataPathPbPb); PHFiles ph; if(!fD || !openPH(ph)){ printf("ERROR: inputs\n"); return; }
  TH1D *hN[NCls], *hL[NCls];
  for(int c = 0; c < NCls; c++){
    hN[c] = new TH1D(Form("hN_%d", c), "", NPt, ptEdges); hL[c] = new TH1D(Form("hL_%d", c), "", NPt, ptEdges);
    hN[c]->SetDirectory(nullptr); hL[c]->SetDirectory(nullptr);
    printf("\n%s  window   natural g->bb       +0.175 below 120 GeV\n", clsName[c]);
    for(int i = 0; i < NPt; i++){
      const double lo = ptEdges[i], hi = ptEdges[i+1];
      TH1D *d = dataWin(fD, c, lo, hi); if(!d || !fittable(d)) continue;
      Tpl t = buildTemplatesPbPb(ph, c, lo, hi); const double e = lightTailEdge(t);
      for(int k = 0; k < 2; k++){
        const double sh = (k == 1 && hi <= 120. + 1e-6) ? 0.175 : bGSShiftNominal();
        TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + sh)); double er, p = purityNominal(d, b, t, fitLo, e, &er);
        p *= fakeKeepFrac(); er *= fakeKeepFrac();
        (k == 0 ? hN[c] : hL[c])->SetBinContent(i+1, p); (k == 0 ? hN[c] : hL[c])->SetBinError(i+1, er); delete b;
      }
      printf("    %3.0f-%3.0f   %.3f +- %.3f       %.3f%s\n", lo, hi, hN[c]->GetBinContent(i+1), hN[c]->GetBinError(i+1), hL[c]->GetBinContent(i+1), hi <= 120. + 1e-6 ? "  (+0.175)" : "");
    }
  }
  TH1D *pN = nullptr, *pL = nullptr;
  TFile *fp = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bGSLowPt_PF_pp.root");
  if(fp && !fp->IsZombie()){ fp->GetObject("h_bPurity_nominal", pN); fp->GetObject("h_bPurity_bGSLowPt", pL); }
  // figure: 2x3 -- pp and the four classes, nominal (open) vs bGS-low-pT (filled); the 120 GeV switch marked
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  gSystem->mkdir(Form("%s/figures/bPurity/PFJets_PbPb/bGSLowPt", base), true);
  TCanvas *cv = new TCanvas("cbgs", "", 3*420, 2*380); cv->Divide(3, 2, 0.001, 0.001);
  for(int s = 0; s < 5; s++){
    TH1D *a = s == 0 ? pN : hN[s-1], *b = s == 0 ? pL : hL[s-1]; if(!a || !b) continue;
    cv->cd(s + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.14);
    TH1F *fr = gPad->DrawFrame(80., 0., 300., 1.0); fr->GetXaxis()->SetTitle("jet #it{p}_{T} [GeV]"); fr->GetYaxis()->SetTitle("b purity");
    fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055);
    TBox *bx = new TBox(80., 0., 120., 1.0); bx->SetFillColorAlpha(kGray, 0.25); bx->SetLineWidth(0); bx->Draw();
    TH1D *A = (TH1D*) a->Clone(Form("A%d", s)), *B = (TH1D*) b->Clone(Form("B%d", s)); A->SetDirectory(nullptr); B->SetDirectory(nullptr);
    for(TH1D *h : {A, B}) for(int i = 1; i <= h->GetNbinsX(); i++) if(h->GetBinLowEdge(i) < 80. - 1e-6 || h->GetBinLowEdge(i) >= 300. - 1e-6 || h->GetBinContent(i) <= 0.){ h->SetBinContent(i, -9.); h->SetBinError(i, 0.); }
    styleH(A, hexData, markOpenCircle, 1.2); styleH(B, hexCorrected, markFilledCircle, 1.2);
    A->Draw("E1 X0 same"); B->Draw("E1 X0 same");
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.055); la.DrawLatex(0.18, 0.93, s == 0 ? "pp" : Form("PbPb %s", clsName[s-1]));
    if(s == 0){ TLegend *lg = makeLegend(0.20, 0.16, 0.90, 0.36, 0.048); lg->AddEntry(A, "natural g#rightarrowb#bar{b} share (nominal)", "pe");
      lg->AddEntry(B, "+0.175 below 120 GeV (grey)", "pe"); lg->Draw(); }
  }
  savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/bGSLowPt/bPurity_bGSLowPt.pdf", base));
  printf("\nwrote figures/bPurity/PFJets_PbPb/bGSLowPt/bPurity_bGSLowPt.pdf\n");
}
