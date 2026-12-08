// Upper ptRel fit edge scan, PF (2026-10-09, user): the b purity and the fit chi2/ndf
// with the upper edge at 3.0, 3.5, 4.0, 4.5, 5.0 GeV (the PF fit binning) against the
// nominal edge (where light+c reaches 0.98 of its integral). Nominal fit otherwise.
// PbPb here, pp from studyFitEdgeScan_PF_pp.C (run it first) for the figure.
// Output: figures/bPurity/PFJets_PbPb/fitEdgeScan/{bPurity,chi2ndf}_vsEdge.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q studyFitEdgeScan_PF_pp.C; root -l -b -q studyFitEdgeScan_PF.C
#include "RooMsgService.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"
#include "templateEdgeScan.h"
void studyFitEdgeScan_PF(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); initPlotStyle(); fitEdgeRule = kEdgeLC98;   // "nominal" column = the pre-2026-10-09 light+c 0.98 edge
  TFile *fD = TFile::Open(dataPathPbPb); PHFiles ph; if(!fD || !openPH(ph)){ printf("ERROR: inputs\n"); return; }
  TH1D *hp[5][NEdgeScan], *hc[5][NEdgeScan];
  TFile *fp = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/fitEdgeScan_PF_pp.root");
  for(int k = 0; k < NEdgeScan; k++){ hp[0][k] = fp ? (TH1D*) fp->Get(Form("h_purity_edge%.1f", edgeScan[k])) : nullptr; hc[0][k] = fp ? (TH1D*) fp->Get(Form("h_chi2ndf_edge%.1f", edgeScan[k])) : nullptr; }
  edgeScanHeader();
  for(int c = 0; c < NCls; c++){
    for(int k = 0; k < NEdgeScan; k++){ hp[c+1][k] = new TH1D(Form("hp%d_%d", c, k), "", NPt, ptEdges); hc[c+1][k] = new TH1D(Form("hc%d_%d", c, k), "", NPt, ptEdges); hp[c+1][k]->SetDirectory(nullptr); hc[c+1][k]->SetDirectory(nullptr); }
    for(int i = 0; i < NPt; i++){ const double lo = ptEdges[i], hi = ptEdges[i+1]; if(lo < 80. - 1e-6) continue;
      TH1D *d = dataWin(fD, c, lo, hi); if(!d || !fittable(d)) continue;
      const double keep = fakeKeepFrac();
      Tpl t = buildTemplatesPbPb(ph, c, lo, hi); edgeScanRow(clsTag[c], lo, hi, d, t, bGSShiftNominal(), keep, hp[c+1], hc[c+1], i + 1); }
  }
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  gSystem->mkdir(Form("%s/figures/bPurity/PFJets_PbPb/fitEdgeScan", base), true);
  const char *lab[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const char *hx[NEdgeScan] = {okabeHex[6], okabeHex[1], okabeHex[3], okabeHex[5], hexData};
  const int mk[NEdgeScan] = {markFilledCircle, markOpenSquare, markFilledDiamond, markOpenCircle, markCross};
  for(int fig = 0; fig < 2; fig++){
    TCanvas *cv = new TCanvas(Form("ce%d", fig), "", 3*420, 2*380); cv->Divide(3, 2, 0.001, 0.001);
    for(int s = 0; s < 5; s++){ if(!hp[s][0]) continue;
      cv->cd(s + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.14);
      TH1F *fr = gPad->DrawFrame(80., 0., 300., fig == 0 ? 1.0 : 5.0); fr->GetXaxis()->SetTitle("jet #it{p}_{T} [GeV]"); fr->GetYaxis()->SetTitle(fig == 0 ? "b purity" : "fit #chi^{2}/ndf");
      fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055);
      if(fig == 1){ TLine *l = new TLine(80., 1., 300., 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw(); }
      TLegend *lg = s == 0 ? makeLegend(0.55, 0.62, 0.95, 0.90, 0.045) : nullptr;
      for(int k = 0; k < NEdgeScan; k++){ TH1D *h = (TH1D*) (fig == 0 ? hp[s][k] : hc[s][k])->Clone(Form("e%d%d%d", fig, s, k)); h->SetDirectory(nullptr);
        for(int i = 1; i <= h->GetNbinsX(); i++){ if(fig == 1) h->SetBinError(i, 0.); if(h->GetBinLowEdge(i) < 80. - 1e-6 || h->GetBinLowEdge(i) >= 300. - 1e-6 || h->GetBinContent(i) <= 0.){ h->SetBinContent(i, -9.); h->SetBinError(i, 0.); } }
        styleH(h, hx[k], mk[k], mk[k] == markFilledDiamond ? 1.6 : 1.1); h->Draw(fig == 0 ? "E1 X0 same" : "P same"); if(lg) lg->AddEntry(h, Form("edge %.1f GeV", edgeScan[k]), "p"); }
      if(lg) lg->Draw();
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.055); la.DrawLatex(0.18, 0.93, lab[s]);
    }
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/fitEdgeScan/%s_vsEdge.pdf", base, fig == 0 ? "bPurity" : "chi2ndf")); delete cv;
  }
  printf("wrote figures/bPurity/PFJets_PbPb/fitEdgeScan/{bPurity,chi2ndf}_vsEdge.pdf\n");
}
