// CSVv2 b-tag efficiency of muon-tagged b jets measured in DATA, pp PF, two methods against PYTHIA, every working
// point (0.54 / 0.84 / 0.90 / 0.96), 60-300 GeV (2026-10-29, user: "summarize the csvv2 efficiency measured in data
// for System8 and ptrel ... and compare to MC on a plot").
//
// Draws stored results only, refits nothing:
//   System8  measureCSVv2TagEffSystem8_pp_PF.C(1.0) -> csvV2TagEffSystem8_PF_pp_ptRel1p0.root
//            muon jets WITH an away jet (n sample), away jet CSVv2 > 0.84, muon ptRel > 1 GeV, c + light factors pooled;
//            errors data + PYTHIA statistics (toys); every point solid (2026-10-29, user), incl. a fit at the eps_b = 1 bound
//   ptRel    plotCSVv2TagEffFromFits_PF.C(5.0) -> csvV2TagEffFromFits_PF_fit5.root
//            eps_b = f_b^tag N^tag / (f_b^tag N^tag + f_b^untag N^untag) from ptRel fits (0-5 GeV) to the tagged
//            and untagged jets, all muon-tagged jets
// Each method has its own PYTHIA line (the two samples differ: n sample vs all muon jets), and its data / MC uses it.
// The ptRel method drawn here is the earlier figure's open-circle series; the IP3D series of
// measureCSVv2TagEffSystem8_pp_PF.C's figure is left out.
// Figure: figures/bPurity/PFJets_pp/system8/tagEff_System8VsPtRel_pp.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q plotCSVv2TagEff_System8VsPtRel_pp_PF.C
#include "../../../headers/plotting/plotStyle.h"
#include "TGraphErrors.h"

void plotCSVv2TagEff_System8VsPtRel_pp_PF(){
  initPlotStyle();
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fS = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEffSystem8_PF_pp_ptRel1p0.root", repo));
  TFile *fP = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEffFromFits_PF_fit5.root", repo));
  if(!fS || !fP){ printf("ERROR: inputs\n"); return; }
  const TString figDir = Form("%s/figures/bPurity/PFJets_pp/system8/", repo); gSystem->mkdir(figDir, true);
  const int NWP = 4; const double cutV[NWP] = {0.54, 0.84, 0.90, 0.96}; const char *wpName[NWP] = {"loose", "medium", "shapes", "tight"};
  const double xLo = 60., xHi = 300.;
  const char *hexS8 = okabeHex[6], *hexPR = okabeHex[5];

  TCanvas *cv = new TCanvas("cvS8PR", "", 2400, 1150);
  const double lm = 0.07, rm = 0.01, bm = 0.15, tm = 0.08, yS = bm + 0.34*(1. - bm - tm), cw = (1. - lm - rm)/NWP;
  for(int p = 0; p < NWP; p++){
    TH1 *sD = (TH1*) fS->Get(Form("h_effB_data_%s_pp", wpName[p])), *sM = (TH1*) fS->Get(Form("h_effB_MC_%s_pp", wpName[p]));
    TH1 *pD = (TH1*) fP->Get(Form("h_effB_data_%s_pp", wpName[p])), *pM = (TH1*) fP->Get(Form("h_effB_MC_%s_pp", wpName[p]));
    if(!sD || !sM || !pD || !pM){ printf("ERROR: histograms for %s\n", wpName[p]); return; }
    const double x0 = p == 0 ? 0. : lm + p*cw, x1 = p == NWP - 1 ? 1. : lm + (p + 1)*cw;
    TPad *pt = new TPad(Form("pt%d", p), "", x0, yS, x1, 1.), *pb = new TPad(Form("pb%d", p), "", x0, 0., x1, yS);
    const double lmP = p == 0 ? lm/(x1 - x0) : 0., rmP = p == NWP - 1 ? rm/(x1 - x0) : 0.;
    for(TPad *q : {pt, pb}){ q->SetLeftMargin(lmP); q->SetRightMargin(rmP); q->SetTicks(1, 1); q->SetFillStyle(4000); cv->cd(); q->Draw(); }
    pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.); pb->SetTopMargin(0.); pb->SetBottomMargin(bm/yS);
    // pixel fonts (43): the pads differ in width, so NDC sizes would differ panel to panel
    pb->cd(); TH1F *f2 = gPad->DrawFrame(xLo, 0.45, xHi, 1.35);
    pt->cd(); TH1F *fr = gPad->DrawFrame(xLo, 0.2, xHi, 1.38);
    for(TH1F *f : {fr, f2}) for(TAxis *ax : {f->GetXaxis(), f->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(34); ax->SetTitleFont(43); ax->SetTitleSize(38); ax->SetNdivisions(505); }
    fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetNdivisions(506); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    if(p > 0){ fr->GetYaxis()->SetLabelSize(0); f2->GetYaxis()->SetLabelSize(0); }
    if(p < NWP - 1) f2->GetXaxis()->ChangeLabel(-1, -1, 0.);
    f2->GetYaxis()->ChangeLabel(-1, -1, 0.); f2->GetXaxis()->SetTickLength(0.07);
    if(p == 0){ fr->GetYaxis()->SetTitle("#varepsilon_{b}^{CSVv2}, muon-tagged b jets"); fr->GetYaxis()->SetTitleOffset(2.2);
                f2->GetYaxis()->SetTitle("data / PYTHIA"); f2->GetYaxis()->SetTitleOffset(2.2); }
    if(p == NWP - 1){ f2->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); f2->GetXaxis()->SetTitleOffset(2.4); }
    pb->cd(); TLine *u = new TLine(xLo, 1., xHi, 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();

    // PYTHIA lines, one per method's sample
    pt->cd();
    TH1D *lS = (TH1D*) sM->Clone(Form("lS_%d", p)), *lP = (TH1D*) pM->Clone(Form("lP_%d", p));
    styleLine(lS, hexS8, 4); styleLine(lP, hexPR, 4); lS->SetLineStyle(2);
    lP->Draw("HIST SAME"); lS->Draw("HIST SAME");

    // points; ratio to the method's own MC. atBound = System8 fit at eps_b = 1 (drawn open)
    auto graphs = [&](TH1 *e, TH1 *em, const char *hex, int mkFill, int mkOpen, double sz, bool flagBound){
      const int c = TColor::GetColor(hex);
      TGraphErrors *g[2] = {new TGraphErrors(), new TGraphErrors()}, *r[2] = {new TGraphErrors(), new TGraphErrors()};
      for(int b = 1; b <= e->GetNbinsX(); b++){
        const double x = e->GetBinCenter(b), v = e->GetBinContent(b); if(x < xLo || x > xHi || v <= 0.) continue;
        const int k = flagBound && v > 0.999 ? 1 : 0;
        g[k]->SetPoint(g[k]->GetN(), x, v); g[k]->SetPointError(g[k]->GetN() - 1, 0., e->GetBinError(b));
        const double mc = em->GetBinContent(em->FindBin(x));
        if(mc > 0.){ r[k]->SetPoint(r[k]->GetN(), x, v/mc); r[k]->SetPointError(r[k]->GetN() - 1, 0., e->GetBinError(b)/mc); }
      }
      for(int k = 0; k < 2; k++) for(TGraphErrors *q : {g[k], r[k]}){
        q->SetMarkerColor(c); q->SetLineColor(c); q->SetMarkerStyle(k ? mkOpen : mkFill); q->SetMarkerSize(sz); q->SetLineWidth(3); }
      for(int k = 0; k < 2; k++){ if(!g[k]->GetN()) continue; pt->cd(); g[k]->Draw("PZ SAME"); pb->cd(); r[k]->Draw("PZ SAME"); }
      return g[0]; };
    TGraphErrors *gP = graphs(pD, pM, hexPR, markFilledCircle, markOpenCircle, 2.4, false);
    TGraphErrors *gS = graphs(sD, sM, hexS8, markFilledSquare, markOpenSquare, 2.4, false);

    pt->cd(); TLatex t; t.SetNDC(); t.SetTextFont(63); t.SetTextSize(40); t.SetTextAlign(13);
    t.DrawLatex(lmP + 0.05, 1. - tm/(1. - yS) - 0.04, Form("CSVv2 > %.2f", cutV[p]));
    if(p == 0){
      TLegend *lg = makeLegend(lmP + 0.04, 0.03, 0.98, 0.36, 0.048); lg->SetTextFont(43); lg->SetTextSize(30);
      lg->AddEntry(gS, "System8", "pe");
      lg->AddEntry(lS, "PYTHIA, System8 sample", "l");
      lg->AddEntry(gP, "#it{p}_{T}^{rel} fits, tagged / untagged", "pe");
      lg->AddEntry(lP, "PYTHIA, all muon jets", "l");
      lg->Draw();
    }
    pt->cd(); gPad->RedrawAxis(); pb->cd(); gPad->RedrawAxis();

    printf("CSVv2 > %.2f\n", cutV[p]);
    for(int b = 1; b <= sD->GetNbinsX(); b++) printf("  System8 %3.0f-%3.0f  %.3f +- %.3f  PYTHIA %.3f  ratio %.2f\n", sD->GetBinLowEdge(b), sD->GetBinLowEdge(b + 1),
                                                     sD->GetBinContent(b), sD->GetBinError(b), sM->GetBinContent(b), sD->GetBinContent(b)/sM->GetBinContent(b));
    for(int b = 1; b <= pD->GetNbinsX(); b++) if(pD->GetBinCenter(b) > xLo && pD->GetBinCenter(b) < xHi)
      printf("  ptRel   %3.0f-%3.0f  %.3f +- %.3f  PYTHIA %.3f  ratio %.2f\n", pD->GetBinLowEdge(b), pD->GetBinLowEdge(b + 1),
             pD->GetBinContent(b), pD->GetBinError(b), pM->GetBinContent(b), pD->GetBinContent(b)/pM->GetBinContent(b));
  }
  cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(61); a.SetTextSize(0.040); a.DrawLatex(lm, 1. - tm + 0.02, "CMS");
  a.SetTextFont(52); a.SetTextSize(0.032); a.DrawLatex(lm + 0.06, 1. - tm + 0.02, "Internal");
  a.SetTextFont(42); a.SetTextAlign(31); a.DrawLatex(1. - rm, 1. - tm + 0.02, "pp 5.02 TeV, muon-tagged PF jets");
  savePdfTight(cv, figDir + "tagEff_System8VsPtRel_pp.pdf");
}
