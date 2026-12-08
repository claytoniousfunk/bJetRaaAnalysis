// b purity implied by a CSVv2 cut at every working point, pp and the PbPb classes side by side
// (2026-10-26, user: "lets see the other working points"). Reads the outputs of
// fitPtRelCSVv2Cut_pp_PF.C(<fitMax>) and fitPtRelCSVv2Cut_PF_PbPb.C(<wp>, <fitMax>) for wp = 0.54 / 0.84 /
// 0.90 / 0.96; recomputes nothing.
//   top     P_all^corr = P_tag f_pass / eps_b(MC) per working point, the nominal ptRel purity with its
//           systematic, and the MC b fraction (PYTHIA in pp, PYTHIA+HYDJET DiJet in PbPb)
//   bottom  P_all^corr / nominal = the data / MC b-tag efficiency the two purities together imply
// Columns pp, 50-80, 30-50, 10-30, 0-10% (peripheral to central).
// Figure: figures/bPurity/PFJets_PbPb/csvV2/purity_allWPs_fit<max>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPtRelCSVv2Cut_WPs_PF.C(5.0)'
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void plotPtRelCSVv2Cut_WPs_PF(double fitMax = 5.0){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const int NWP = 4; const double wp[NWP] = {0.54, 0.84, 0.90, 0.96}; const char *wpName[NWP] = {"loose", "medium", "shapes", "tight"};
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *colTag[NCOL] = {"", "C4", "C3", "C2", "C1"};
  TFile *fPP = TFile::Open(repo + Form("/rootFiles/bPurityResults/ptRelCSVv2Cut_PF_pp_fit%g.root", fitMax));
  TFile *fPPnom = TFile::Open(repo + "/rootFiles/systematics/bPuritySys_total_PFJets_pp.root");
  TFile *fPb[NWP];
  for(int p = 0; p < NWP; p++) fPb[p] = TFile::Open(repo + Form("/rootFiles/bPurityResults/ptRelCSVv2Cut_PF_PbPb_wp%s_fit%g.root", TString::Format("%.2f", wp[p]).ReplaceAll(".", "p").Data(), fitMax));
  if(!fPP || !fPPnom){ printf("ERROR: pp inputs (run fitPtRelCSVv2Cut_pp_PF.C(%g))\n", fitMax); return; }
  for(int p = 0; p < NWP; p++) if(!fPb[p]){ printf("ERROR: PbPb wp %.2f (run fitPtRelCSVv2Cut_PF_PbPb.C(%.2f, %g))\n", wp[p], wp[p], fitMax); return; }

  // per column: corrected purity per WP, nominal (+ syst), MC truth, on the 80-300 GeV windows
  const double edges[6] = {80., 100., 120., 150., 200., 300.};
  TH1D *hC[NCOL][NWP], *hN[NCOL], *hNs[NCOL], *hMC[NCOL], *hR[NCOL][NWP], *hRs[NCOL];
  for(int c = 0; c < NCOL; c++){
    auto bk = [&](const char *n){ TH1D *h = new TH1D(Form("%s_%d", n, c), "", 5, edges); h->SetDirectory(nullptr); return h; };
    hN[c] = bk("nom"); hNs[c] = bk("nomSys"); hMC[c] = bk("mc"); hRs[c] = bk("ratioSys");
    TH1 *n = nullptr, *ns = nullptr, *mc = nullptr;
    if(c == 0){ n = (TH1*) fPPnom->Get("h_bPurity_nominal"); ns = (TH1*) fPPnom->Get("h_sysAbs_total"); mc = (TH1*) fPP->Get("h_purAllMC"); }
    else { n = (TH1*) fPb[1]->Get(Form("h_purNominal_%s", colTag[c])); ns = (TH1*) fPb[1]->Get(Form("h_purNominalSys_%s", colTag[c])); mc = (TH1*) fPb[1]->Get(Form("h_purAllMC_%s", colTag[c])); }
    for(int w = 0; w < 5; w++){
      const double x = 0.5*(edges[w] + edges[w+1]);
      const double v = n->GetBinContent(n->FindBin(x));
      // pp: h_sysAbs_total holds the systematic as CONTENT; PbPb h_purNominalSys holds it as the error
      const double s = c == 0 ? ns->GetBinContent(ns->FindBin(x)) : ns->GetBinError(ns->FindBin(x));
      hN[c]->SetBinContent(w + 1, v); hNs[c]->SetBinContent(w + 1, v); hNs[c]->SetBinError(w + 1, s);
      hMC[c]->SetBinContent(w + 1, mc->GetBinContent(mc->FindBin(x))); hMC[c]->SetBinError(w + 1, 0.);
      hRs[c]->SetBinContent(w + 1, 1.); hRs[c]->SetBinError(w + 1, v > 0. ? s/v : 0.);
    }
    for(int p = 0; p < NWP; p++){
      hC[c][p] = bk(Form("corr%d", p)); hR[c][p] = bk(Form("ratio%d", p));
      TH1 *h = c == 0 ? (TH1*) fPP->Get(Form("h_purCorr_%s", wpName[p])) : (TH1*) fPb[p]->Get(Form("h_purCorr_%s", colTag[c]));
      for(int w = 0; w < 5; w++){
        const double x = 0.5*(edges[w] + edges[w+1]); const int b = h->FindBin(x);
        hC[c][p]->SetBinContent(w + 1, h->GetBinContent(b)); hC[c][p]->SetBinError(w + 1, h->GetBinError(b));
        const double v = hN[c]->GetBinContent(w + 1);
        hR[c][p]->SetBinContent(w + 1, v > 0. ? h->GetBinContent(b)/v : 0.); hR[c][p]->SetBinError(w + 1, v > 0. ? h->GetBinError(b)/v : 0.);
      }
    }
  }
  printf("\nimplied data / MC b-tag efficiency (CSVv2-cut purity / nominal purity), 80-200 GeV windows\n  %-7s", "");
  for(int p = 0; p < NWP; p++) printf("   >%.2f                       ", wp[p]); printf("\n");
  for(int c = 0; c < NCOL; c++){ printf("  %-7s", colName[c]); for(int p = 0; p < NWP; p++){ printf("  "); for(int w = 0; w < 4; w++) printf(" %.2f", hR[c][p]->GetBinContent(w + 1)); printf("        "); } printf("\n"); }

  TCanvas *cv = new TCanvas("cv", "", 2300, 1100);
  const double lm = 0.06, rm = 0.01, bm = 0.20, tm = 0.08;
  GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
  const double inner = 1. - bm - tm, yS = bm + 0.40*inner;
  const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  const int markWP[NWP] = {markFilledSquare, markFilledDiamond, markFilledCircle, 34};
  TLegend *lg = nullptr;
  for(int c = 0; c < NCOL; c++){
    TPad *pt = g.at(c, 0), *pb = g.at(c, 1);
    const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
    pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
    pt->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., 1.0);   // the reported range g.styleFrame(fr, c, 0, 0.05);
    fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(c == 0 ? 0.065 : 0.); fr->GetYaxis()->SetNdivisions(505);
    hNs[c]->SetFillColorAlpha(kGray + 1, 0.45); hNs[c]->SetLineWidth(0); hNs[c]->SetMarkerSize(0); hNs[c]->Draw("E2 SAME");
    styleLine(hMC[c], "#8C8C8C", 4); hMC[c]->SetLineStyle(7); hMC[c]->Draw("HIST SAME");
    styleH(hN[c], hexData, markFilledCircle, 2.4); hN[c]->Draw("P X0 SAME");
    for(int p = 0; p < NWP; p++){ styleH(hC[c][p], hexWP[p], markWP[p], 2.2); hC[c][p]->SetLineWidth(3); hC[c][p]->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
    g.text(c, 0, 0.09, colName[c], 0.075, 62);
    if(c == 0){
      cv->cd(); lg = makeLegend(0.06, 0.005, 0.99, 0.09, 0.036); lg->SetNColumns(6);
      lg->AddEntry(hN[c], "nominal (syst.)", "p");
      for(int p = 0; p < NWP; p++) lg->AddEntry(hC[c][p], Form("CSVv2 > %.2f", wp[p]), "pe");
      lg->AddEntry(hMC[c], "MC b fraction", "l");
    }
    pb->cd();
    TH1F *fr2 = gPad->DrawFrame(80., 0.2, 200., 1.4); g.styleFrame(fr2, c, 1, 0.07);
    fr2->GetYaxis()->SetLabelSize(c == 0 ? 0.075 : 0.); fr2->GetXaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetNdivisions(504); fr2->GetXaxis()->SetTickLength(0.05);
    hRs[c]->SetFillColorAlpha(kGray + 1, 0.45); hRs[c]->SetLineWidth(0); hRs[c]->SetMarkerSize(0); hRs[c]->Draw("E2 SAME");
    TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    for(int p = 0; p < NWP; p++){ styleH(hR[c][p], hexWP[p], markWP[p], 2.0); hR[c][p]->SetLineWidth(3); hR[c][p]->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.105, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b purity"); a.DrawLatex(0.016, yS - 0.01, "CSVv2 / nominal");
  g.cmsLabel(cv, "Internal", Form("5.02 TeV,  CSVv2: #it{P}_{tag} #it{f}_{pass} / #varepsilon_{b}^{MC},  #it{p}_{T}^{rel} fit 0-%.0f GeV", fitMax), 1.2);
  const TString out = repo + Form("/figures/bPurity/PFJets_PbPb/csvV2/purity_allWPs_fit%g.pdf", fitMax);
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
