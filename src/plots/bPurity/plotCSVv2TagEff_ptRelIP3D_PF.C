// ONE CSVv2 working point, the tagged / untagged b purities and the inferred b-tag efficiency COMBINED from the two
// fit methods (2026-10-27, user: "use the ip3d fits for the points above 150 GeV and combine into a single result"):
//   jet pT < switchPt   ptRel fits      (plotCSVv2TagUntag_oneWP_PF.C, 60-70 ... 120-150 GeV)
//   jet pT >= switchPt  ln|IP3D| fits   (plotCSVv2TagUntag_oneWP_IP3D_PF.C, 150-200, 200-300 GeV)
// eps_b^tag = f_b^tag N^tag / (f_b^tag N^tag + f_b^untag N^untag) from whichever pair of fits covers the window.
// Reads the two macros' outputs (run them first, same working point; IP3D with the given light/c prior). The windows
// above the switch are the same in both. MC reference: the ptRel macro's MC for every window (PYTHIA in pp,
// PYTHIA+HYDJET in PbPb), so the MC line is one sample across the switch; the efficiency does not depend on the fit
// observable. The IP3D PbPb fits use pp PYTHIA templates (no PYTHIA+HYDJET IP3D scan yet): provisional.
// A point is OPEN where its fits fail the quality cut (chi2 or deviance / ndf > 2.5, or the untagged purity at a limit),
// as flagged by the producing macro, in the PURITY figure; the EFFICIENCY figure draws every point solid (2026-10-29, user).
// Figures (figures/bPurity/PFJets_PbPb/csvV2/): tagUntagPurity_ptRelIP3D_wp<cut>.pdf, tagEff_ptRelIP3D_wp<cut>.pdf
// Output: rootFiles/bPurityResults/csvV2TagEff_ptRelIP3D_PF_wp<cut>.root (h_effB_{data,MC}_<sys>, h_purTag/Untag_data_<sys>,
//         h_purAll_data_<sys> = (f_b^tag N^tag + f_b^untag N^untag) / N, the purity of all muon-tagged jets, for the b-jet chain)
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotCSVv2TagEff_ptRelIP3D_PF.C(0.54, 150., 0.2)'
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TGraphErrors.h"
#include "TColor.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void plotCSVv2TagEff_ptRelIP3D_PF(double wp = 0.54, double switchPt = 150., double lcPrior = 0.2){
  initPlotStyle();
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString wpTag = TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data());
  TFile *fPt = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagUntag_PF_%s_fit5.root", repo, wpTag.Data()));
  TFile *fIP = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagUntagIP3D_PF_%s_lcPrior%.0f.root", repo, wpTag.Data(), 100.*lcPrior));
  if(!fPt || !fIP){ printf("ERROR: run plotCSVv2TagUntag_oneWP_PF.C and plotCSVv2TagUntag_oneWP_IP3D_PF.C at %.2f first\n", wp); return; }
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"}, *colTag[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
  // combined histograms on the ptRel binning; take IP3D content for windows at / above the switch
  struct Comb { TH1D *e, *em, *pT, *pU, *pTm, *pUm, *pA; std::vector<int> badE, badT, badU, ip; };
  Comb C[NCOL];
  auto get = [](TFile *f, const char *n){ TH1D *h = nullptr; f->GetObject(n, h); if(!h) printf("ERROR: %s missing in %s\n", n, f->GetName()); return h; };
  printf("CSVv2 %.2f, ptRel below %.0f GeV, ln|IP3D| (light/c prior %.0f%%) from %.0f GeV\n  window   method  f_tag  f_untag  eps_b data | MC | data/MC\n", wp, switchPt, 100.*lcPrior, switchPt);
  for(int col = 0; col < NCOL; col++){
    const char *t = colTag[col];
    TH1D *e = get(fPt, Form("h_effB_data_%s", t)), *em = get(fPt, Form("h_effB_MC_%s", t)), *pT = get(fPt, Form("h_purTag_data_%s", t)), *pU = get(fPt, Form("h_purUntag_data_%s", t));
    TH1D *pTm = get(fPt, Form("h_purTag_MC_%s", t)), *pUm = get(fPt, Form("h_purUntag_MC_%s", t)), *pA = get(fPt, Form("h_purAll_data_%s", t)), *ipA = get(fIP, Form("h_purAll_data_%s", t));
    TH1D *bE = get(fPt, Form("h_badE_%s", t)), *bT = get(fPt, Form("h_badPTag_%s", t)), *bU = get(fPt, Form("h_badPUntag_%s", t));
    TH1D *ie = get(fIP, Form("h_effB_data_%s", t)), *ipT = get(fIP, Form("h_purTag_data_%s", t)), *ipU = get(fIP, Form("h_purUntag_data_%s", t));
    TH1D *ibE = get(fIP, Form("h_badE_%s", t)), *ibT = get(fIP, Form("h_badPTag_%s", t)), *ibU = get(fIP, Form("h_badPUntag_%s", t));
    if(!pA || !ipA || !e || !em || !pT || !pU || !pTm || !pUm || !bE || !bT || !bU || !ie || !ipT || !ipU || !ibE || !ibT || !ibU) return;
    Comb &c = C[col];
    c.e = (TH1D*) e->Clone(Form("h_effB_data_%s", t)); c.em = (TH1D*) em->Clone(Form("h_effB_MC_%s", t));
    c.pT = (TH1D*) pT->Clone(Form("h_purTag_data_%s", t)); c.pU = (TH1D*) pU->Clone(Form("h_purUntag_data_%s", t));
    c.pTm = (TH1D*) pTm->Clone(Form("h_purTag_MC_%s", t)); c.pUm = (TH1D*) pUm->Clone(Form("h_purUntag_MC_%s", t)); c.pA = (TH1D*) pA->Clone(Form("h_purAll_data_%s", t));
    for(TH1D *h : {c.e, c.em, c.pT, c.pU, c.pTm, c.pUm, c.pA}) h->SetDirectory(nullptr);
    printf("  %s\n", colName[col]);
    for(int b = 1; b <= c.e->GetNbinsX(); b++){
      const double lo = c.e->GetXaxis()->GetBinLowEdge(b), hi = c.e->GetXaxis()->GetBinUpEdge(b);
      int bE_ = bE->GetBinContent(b) > 0.5, bT_ = bT->GetBinContent(b) > 0.5, bU_ = bU->GetBinContent(b) > 0.5, useIP = 0;
      if(lo >= switchPt - 1e-6){
        const int j = ie->FindBin(0.5*(lo + hi));
        if(fabs(ie->GetXaxis()->GetBinLowEdge(j) - lo) > 1e-6 || fabs(ie->GetXaxis()->GetBinUpEdge(j) - hi) > 1e-6){ printf("ERROR: IP3D window does not match %.0f-%.0f\n", lo, hi); return; }
        c.e->SetBinContent(b, ie->GetBinContent(j)); c.e->SetBinError(b, ie->GetBinError(j));
        c.pT->SetBinContent(b, ipT->GetBinContent(j)); c.pT->SetBinError(b, ipT->GetBinError(j));
        c.pU->SetBinContent(b, ipU->GetBinContent(j)); c.pU->SetBinError(b, ipU->GetBinError(j));
        c.pA->SetBinContent(b, ipA->GetBinContent(j)); c.pA->SetBinError(b, ipA->GetBinError(j));
        bE_ = ibE->GetBinContent(j) > 0.5; bT_ = ibT->GetBinContent(j) > 0.5; bU_ = ibU->GetBinContent(j) > 0.5; useIP = 1;
      }
      c.badE.push_back(bE_); c.badT.push_back(bT_); c.badU.push_back(bU_); c.ip.push_back(useIP);
      const double m = c.em->GetBinContent(b);
      printf("    %3.0f-%3.0f  %-6s  %.3f  %.3f  all %.3f   %.3f +- %.3f | %.3f | %.2f%s\n", lo, hi, useIP ? "IP3D" : "ptRel", c.pT->GetBinContent(b), c.pU->GetBinContent(b), c.pA->GetBinContent(b),
             c.e->GetBinContent(b), c.e->GetBinError(b), m, m > 0. ? c.e->GetBinContent(b)/m : 0., bE_ ? "  (OPEN)" : "");
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEff_ptRelIP3D_PF_%s.root", repo, wpTag.Data()), "RECREATE");
    for(int col = 0; col < NCOL; col++) for(TH1D *h : {C[col].e, C[col].em, C[col].pT, C[col].pU, C[col].pTm, C[col].pUm, C[col].pA}) h->Write();
    TNamed info("info", Form("CSVv2 %.2f: tagged / untagged purity and inferred eps_b from ptRel fits below %.0f GeV and ln|IP3D| fits (light/c prior %.0f%%, PbPb with pp PYTHIA templates) from %.0f GeV; MC = the ptRel macro's (PYTHIA pp, PYTHIA+HYDJET PbPb)", wp, switchPt, 100.*lcPrior, switchPt));
    info.Write(); fo->Close();
  }
  const double x0 = C[0].e->GetXaxis()->GetXmin(), x1 = C[0].e->GetXaxis()->GetXmax();
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/", repo);
  // filled = good fit, open = poor; the IP3D windows with a diamond, the ptRel windows with the given marker
  auto drawData = [&](TH1D *h, const std::vector<int> &bad, const std::vector<int> &ip, const char *hex, int mk, int mkO, TH1D *ref){
    TGraphErrors *g[4]; for(int q = 0; q < 4; q++) g[q] = new TGraphErrors();
    for(int b = 1; b <= h->GetNbinsX(); b++){
      double v = h->GetBinContent(b), ev = h->GetBinError(b);
      if(ref){ const double m = ref->GetBinContent(b); if(m <= 0.) continue; v /= m; ev /= m; }
      TGraphErrors *gg = g[2*ip[b - 1] + bad[b - 1]]; gg->SetPoint(gg->GetN(), h->GetBinCenter(b), v); gg->SetPointError(gg->GetN() - 1, 0., ev);
    }
    const int c = TColor::GetColor(hex), mks[4] = {mk, mkO, markFilledDiamond, 27};
    for(int q = 0; q < 4; q++){ g[q]->SetMarkerColor(c); g[q]->SetLineColor(c); g[q]->SetMarkerStyle(mks[q]); g[q]->SetMarkerSize(q >= 2 ? 3.0 : 2.4); g[q]->SetLineWidth(3); if(g[q]->GetN()) g[q]->Draw("PZ SAME"); }
  };
  auto switchLine = [&](double y0, double y1){ TLine *l = new TLine(switchPt, y0, switchPt, y1); l->SetLineStyle(3); l->SetLineWidth(3); l->SetLineColor(kGray + 2); l->Draw(); };
  const char *note = Form("#it{p}_{T}^{rel} fits below %.0f GeV, ln|IP_{3D}| fits above (PbPb: pp PYTHIA IP templates)", switchPt);

  // ---- figure 1: tagged / untagged purity
  {
    TCanvas *cv = new TCanvas("cvPurC", "", 2400, 800);
    const double lm = 0.06, rm = 0.01, bm = 0.27, tm = 0.11;
    GridPads g = makeGridPads(cv, NCOL, 1, lm, rm, bm, tm);
    const char *hexK[2] = {okabeHex[1], okabeHex[5]}; const int mkK[2] = {markFilledCircle, markFilledSquare}, opK[2] = {24, 25};
    for(int col = 0; col < NCOL; col++){
      g.at(col, 0)->cd();
      TH1F *fr = gPad->DrawFrame(x0, 0., x1, 1.35); g.styleFrame(fr, col, 0, 0.05);
      fr->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr->GetXaxis()->SetLabelSize(0.06);
      switchLine(0., 1.35);
      TH1D *pm[2] = {C[col].pTm, C[col].pUm}, *pd[2] = {C[col].pT, C[col].pU};
      for(int k = 0; k < 2; k++){ styleLine(pm[k], hexK[k], 4); pm[k]->SetLineStyle(2); pm[k]->Draw("HIST SAME");
        drawData(pd[k], k == 0 ? C[col].badT : C[col].badU, C[col].ip, hexK[k], mkK[k], opK[k], nullptr); }
      gPad->RedrawAxis(); g.text(col, 0, 0.08, colName[col], 0.065, 62);
    }
    cv->cd();
    TLegend *lg = makeLegend(0.06, 0.0, 0.99, 0.09, 0.032); lg->SetNColumns(3);
    for(int k = 0; k < 2; k++){
      TH1D *kd = new TH1D(Form("ckd%d", k), "", 1, 0, 1), *km = new TH1D(Form("ckm%d", k), "", 1, 0, 1);
      styleH(kd, hexK[k], mkK[k], 2.2); kd->SetLineWidth(3); styleLine(km, hexK[k], 4); km->SetLineStyle(2);
      lg->AddEntry(kd, k == 0 ? Form("data, tagged (CSVv2 > %.2f)", wp) : Form("data, untagged (CSVv2 < %.2f)", wp), "pe");
      lg->AddEntry(km, k == 0 ? "MC truth, tagged" : "MC truth, untagged", "l");
      if(k == 0){ TH1D *kp = new TH1D("ckp", "", 1, 0, 1); styleH(kp, hexData, markFilledDiamond, 2.8); kp->SetLineWidth(3); lg->AddEntry(kp, "diamond: ln|IP_{3D}| fit; open: poor fit", "pe"); }
      else { TH1D *kn = new TH1D("ckn", "", 1, 0, 1); kn->SetLineColor(0); lg->AddEntry(kn, "", ""); }
    }
    lg->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.05);
    a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.14, "#it{p}_{T}^{jet} (GeV)");
    a.SetTextAngle(90); a.SetTextAlign(33); a.DrawLatex(0.012, 1. - tm, "b purity");
    g.cmsLabel(cv, "Internal", note, 1.2);
    savePdfTight(cv, outDir + Form("tagUntagPurity_ptRelIP3D_%s.pdf", wpTag.Data()));
  }
  // ---- figure 2: inferred b-tag efficiency, data / MC below
  {
    TCanvas *cv = new TCanvas("cvEffC", "", 2400, 1150);
    const double lm = 0.06, rm = 0.01, bm = 0.21, tm = 0.08;
    GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
    const double inner = 1. - bm - tm, yS = bm + 0.38*inner;
    const char *hexW = okabeHex[5];
    for(int col = 0; col < NCOL; col++){
      TPad *pt = g.at(col, 0), *pb = g.at(col, 1);
      const double xa = pt->GetXlowNDC(), xb = xa + pt->GetWNDC();
      pt->SetPad(xa, yS, xb, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
      pb->SetPad(xa, 0., xb, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
      pt->cd();
      TH1F *fr = gPad->DrawFrame(x0, 0., x1, 1.15); g.styleFrame(fr, col, 0, 0.05);
      fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
      switchLine(0., 1.15);
      styleLine(C[col].em, hexW, 4); C[col].em->Draw("HIST SAME");
      drawData(C[col].e, std::vector<int>(C[col].badE.size(), 0), C[col].ip, hexW, markFilledSquare, markFilledSquare, nullptr);
      gPad->RedrawAxis(); g.text(col, 0, 0.09, colName[col], 0.070, 62);
      pb->cd();
      TH1F *fr2 = gPad->DrawFrame(x0, 0., x1, 1.5); g.styleFrame(fr2, col, 1, 0.05);
      fr2->GetYaxis()->SetLabelSize(col == 0 ? 0.075 : 0.); fr2->GetXaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetNdivisions(503); fr2->GetYaxis()->ChangeLabel(-1, -1, -1);
      TLine *u = new TLine(x0, 1., x1, 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
      switchLine(0., 1.5);
      drawData(C[col].e, std::vector<int>(C[col].badE.size(), 0), C[col].ip, hexW, markFilledSquare, markFilledSquare, C[col].em);
      gPad->RedrawAxis();
    }
    cv->cd();
    TLegend *lg = makeLegend(0.06, 0.0, 0.99, 0.10, 0.030); lg->SetNColumns(3);
    { TH1D *k1 = new TH1D("ctk1", "", 1, 0, 1), *k2 = new TH1D("ctk2", "", 1, 0, 1), *k3 = new TH1D("ctk3", "", 1, 0, 1), *k4 = new TH1D("ctk4", "", 1, 0, 1);
      styleH(k1, hexW, markFilledSquare, 2.2); k1->SetLineWidth(3); styleH(k2, hexW, markFilledDiamond, 2.8); k2->SetLineWidth(3); delete k3; styleLine(k4, hexW, 4);
      lg->AddEntry(k1, "data, #it{p}_{T}^{rel} fits", "pe"); lg->AddEntry(k2, "data, ln|IP_{3D}| fits", "pe"); lg->AddEntry(k4, "MC (templates)", "l"); }
    lg->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
    a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.115, "#it{p}_{T}^{jet} (GeV)");
    a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b-tag efficiency #varepsilon_{b}^{tag}"); a.DrawLatex(0.016, yS - 0.005, "data / MC");
    g.cmsLabel(cv, "Internal", Form("CSVv2 > %.2f,  %s", wp, note), 1.2);
    savePdfTight(cv, outDir + Form("tagEff_ptRelIP3D_%s.pdf", wpTag.Data()));
  }
}
