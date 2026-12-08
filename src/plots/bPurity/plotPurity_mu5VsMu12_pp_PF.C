// pp PF b purity of all muon-tagged jets from the fits, mu12 against mu5 (2026-10-29, user: "how about just
// the purity from the fits instead of the full fraction"). Reads the outputs of fitPtRelCSVv2Cut_pp_PF.C(5.0)
// (mu12) and fitPtRelCSVv2Cut_pp_PF_mu5.C(5.0) (mu5: HLT_HIL3Mu5_NHitQ10, hybridSoft, muon pT 7-15 GeV,
// prescale-weighted pp data); nothing is refitted. Per jet-pT window, 80-300 GeV:
//   CSVv2 > 0.54   h_purCorr_loose = P_tag f_pass / eps_b(PYTHIA), the nominal method since 2026-10-28
//   ptRel only     h_purAll, the ptRel fit of all muon-tagged jets
//   PYTHIA truth   h_purAllMC, the b fraction of all muon-tagged PYTHIA jets (each sample's own)
// Errors: fit errors as stored (mu5: ~sqrt(2.8) too small, the prescale-weighted counts are fitted as
// Poisson). Bottom row: / PYTHIA truth.
// Figure: figures/bPurity/PFJets_pp/csvV2_2D/purity_mu5VsMu12_fit5.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q plotPurity_mu5VsMu12_pp_PF.C
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void plotPurity_mu5VsMu12_pp_PF(){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const int NS = 2; const char *sTag[NS] = {"", "_mu5"};
  const char *sLab[NS] = {"#mu p_{T} > 15 GeV (Mu12)", "#mu p_{T} 7-15 GeV (Mu5)"};
  TH1D *hC[NS], *hA[NS], *hT[NS];
  for(int s = 0; s < NS; s++){
    TFile *f = TFile::Open(repo + Form("/rootFiles/bPurityResults/ptRelCSVv2Cut_PF_pp_fit5%s.root", sTag[s]));
    if(!f){ printf("ERROR: run the fit%s first\n", sTag[s]); return; }
    hC[s] = (TH1D*) f->Get("h_purCorr_loose"); hA[s] = (TH1D*) f->Get("h_purAll"); hT[s] = (TH1D*) f->Get("h_purAllMC");
    if(!hC[s] || !hA[s] || !hT[s]){ printf("ERROR: histograms missing in fit%s\n", sTag[s]); return; }
    for(TH1D *h : {hC[s], hA[s], hT[s]}) h->SetDirectory(nullptr);
    for(int i = 0; i <= hT[s]->GetNbinsX() + 1; i++) hT[s]->SetBinError(i, 0.);   // ratios carry the data errors only
  }
  printf("\npp PF b purity of all muon-tagged jets, fit 0-5 GeV\n  window   |  mu12: CSVv2L  ptRel  PYTHIA  |  mu5: CSVv2L  ptRel  PYTHIA\n");
  for(int i = 1; i <= hC[0]->GetNbinsX(); i++){
    printf("  %3.0f-%3.0f  |", hC[0]->GetBinLowEdge(i), hC[0]->GetBinLowEdge(i + 1));
    for(int s = 0; s < NS; s++) printf("  %.3f +- %.3f  %.3f  %.3f  |", hC[s]->GetBinContent(i), hC[s]->GetBinError(i), hA[s]->GetBinContent(i), hT[s]->GetBinContent(i));
    printf("\n");
  }

  TCanvas *cv = new TCanvas("cv", "", 1800, 1050);
  GridPads g = makeGridPads(cv, NS, 2, 0.09, 0.02, 0.10, 0.06);
  const double split = 0.10 + 0.32*(1. - 0.10 - 0.06);
  const double xlo = 80., xhi = 300.;
  for(int s = 0; s < NS; s++){
    TPad *pt = g.at(s, 0), *pb = g.at(s, 1);
    double x1, y1, x2, y2; pt->GetPadPar(x1, y1, x2, y2);
    pt->SetPad(x1, split, x2, 1.); pt->SetTopMargin(0.06/(1. - split)); pt->SetBottomMargin(0.);
    pb->SetPad(x1, 0., x2, split); pb->SetBottomMargin(0.10/split); pb->SetTopMargin(0.);
    pt->cd();
    TH1F *fr = gPad->DrawFrame(xlo, 0., xhi, 1.15); fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(s == 0 ? 0.05 : 0.); fr->GetYaxis()->SetNdivisions(505);
    TH1D *t = (TH1D*) hT[s]->Clone(); styleLine(t, "#8C8C8C", 4); t->SetLineStyle(7); t->Draw("HIST SAME");
    TH1D *a = (TH1D*) hA[s]->Clone(); styleH(a, hexBkg2, markOpenDiamond, 3.0); a->SetLineWidth(3); a->Draw("E1 X0 SAME");
    TH1D *c = (TH1D*) hC[s]->Clone(); styleH(c, hexCorrected, markFilledSquare, 2.6); c->SetLineWidth(3); c->Draw("E1 X0 SAME");
    TLatex l; l.SetNDC(); l.SetTextFont(62); l.SetTextSize(0.068); l.SetTextAlign(31); l.DrawLatex(0.96, 0.855, sLab[s]);
    if(s == 0){
      TLegend *lg = makeLegend(0.13, 0.60, 0.80, 0.82, 0.045);
      lg->AddEntry(c, "CSVv2 > 0.54: P_{tag} f_{pass} / #varepsilon_{b}(PYTHIA)", "pe");
      lg->AddEntry(a, "#it{p}_{T}^{rel} fit, all jets", "pe");
      lg->AddEntry(t, "PYTHIA truth", "l"); lg->Draw();
    }
    gPad->RedrawAxis();
    pb->cd();
    TH1F *fr2 = gPad->DrawFrame(xlo, 0.5, xhi, 3.0); fr2->GetXaxis()->SetLabelSize(0.10); fr2->GetYaxis()->SetLabelSize(s == 0 ? 0.10 : 0.);
    fr2->GetYaxis()->SetNdivisions(505); fr2->GetXaxis()->SetTickLength(0.07);
    TLine *u = new TLine(xlo, 1., xhi, 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    TH1D *ra = (TH1D*) a->Clone(Form("ra%d", s)); ra->Divide(hT[s]); ra->Draw("E1 X0 SAME");
    TH1D *rc = (TH1D*) c->Clone(Form("rc%d", s)); rc->Divide(hT[s]); rc->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
  }
  cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.040);
  a.SetTextAlign(31); a.DrawLatex(0.98, 0.012, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.03, 0.94, "b purity, all muon-tagged jets"); a.DrawLatex(0.03, split - 0.01, "/ PYTHIA truth");
  g.cmsLabel(cv, "Internal", "pp (5.02 TeV)");
  const TString out = repo + "/figures/bPurity/PFJets_pp/csvV2_2D/purity_mu5VsMu12_fit5.pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
