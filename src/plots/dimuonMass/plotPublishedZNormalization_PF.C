// AN-23-055 Fig. zPublished (2026-11-09): the PUBLISHED Z yields that normalize
// every spectrum since 2026-11-09 (user), and our own Z->mumu count against them.
//
// Left:  the published T_AA-normalized Z yield Y = N_Z / (N_MB T_AA) of CMS,
//        PRL 127 (2021) 102002 (HEPData ins1915909 v3 Table 4; Z/gamma* -> l+l-,
//        mu and e combined, 60 < m < 120 GeV, |y_Z| < 2.1, corrected), stat. bars
//        and syst. boxes, with the edges of our four classes.
// Right: N_Z per system, our own trigger-weighted, efficiency-corrected OS count
//        (calculateJetsPerZ.cc, NZ / NZraw of jetsPerZSpectra_PFJets_coarseMuEff_
//        unfold1iter.root) over the published N_Z of headers/publishedData/
//        CMS_ZYield_5p02TeV.h. Ours has no acceptance correction and is one
//        channel, so the ratio is the dimuon acceptance of our selection, ~0.74;
//        what matters is that it is the same in every system. Error = our
//        statistical (+) the published uncertainty (pp: sigma and f_y).
//
// Usage: root -l -b -q plotPublishedZNormalization_PF.C      (from src/plots/dimuonMass/)
// Output: figures/dimuonMass/publishedZNormalization_PF.pdf
// (true): the left panel alone, no own count (2026-12-04, user: the AN drops our own Z count)
//         -> figures/dimuonMass/publishedZYield_PF.pdf
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/publishedData/CMS_ZYield_5p02TeV.h"
#include "TFile.h"
#include "TVectorD.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TH1F.h"
#include "TBox.h"
#include "TLine.h"
#include "TLatex.h"
#include "TGraphErrors.h"
#include "TColor.h"
#include "TSystem.h"

void plotPublishedZNormalization_PF(bool leftOnly = false){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fo = TFile::Open(Form("%s/src/calculateJetsPerZ/rootFiles/JetsPerZ/jetsPerZSpectra_PFJets_coarseMuEff_unfold1iter.root", repo));
  if(!fo && !leftOnly){ printf("ERROR: own N_Z file missing\n"); return; }
  TVectorD *nz = fo ? (TVectorD*)fo->Get("NZ") : nullptr, *nzr = fo ? (TVectorD*)fo->Get("NZraw") : nullptr;   // index 0 pp, 1..4 = C1 (0-10%) .. C4 (50-80%)
  if((!nz || !nzr) && !leftOnly){ printf("ERROR: NZ / NZraw missing\n"); return; }

  initPlotStyle();
  TCanvas *c = new TCanvas("cPubZ", "", leftOnly ? 780 : 1500, 650);
  const double xs = leftOnly ? 1. : 0.52;
  TPad *pL = new TPad("pL", "", 0., 0., xs, 1.), *pR = leftOnly ? nullptr : new TPad("pR", "", xs, 0., 1., 1.);
  pL->SetMargin(0.13, 0.03, 0.15, 0.09); pL->Draw();
  if(pR){ pR->SetMargin(0.20, 0.04, 0.15, 0.09); pR->Draw(); }

  // ---- left: published yield
  pL->cd(); pL->SetTicks(1, 1);
  TH1F *fl = pL->DrawFrame(0., 0.10, 90., 0.62);
  fl->GetXaxis()->SetTitle("Centrality (%)"); fl->GetYaxis()->SetTitle("#it{N}_{Z} / (#it{N}_{MB} #LT#it{T}_{AA}#GT)  (nb)");
  for(TAxis *a : {fl->GetXaxis(), fl->GetYaxis()}){ a->SetTitleSize(0.058); a->SetLabelSize(0.050); a->SetNdivisions(506); }
  fl->GetYaxis()->SetTitleOffset(1.05); fl->GetXaxis()->SetTitleOffset(1.05);
  const int cPub = TColor::GetColor(okabeHex[5]), cBox = TColor::GetColor("#9ECAE9");
  TGraphErrors *gY = new TGraphErrors();
  for(int b = 0; b < pubZ::NBin; b++){
    const double xc = 0.5*(pubZ::binLo[b] + pubZ::binHi[b]);
    TBox *bx = new TBox(pubZ::binLo[b] + 0.6, pubZ::Y[b] - pubZ::Ysyst[b], pubZ::binHi[b] - 0.6, pubZ::Y[b] + pubZ::Ysyst[b]);
    bx->SetFillColor(cBox); bx->SetLineColor(cPub); bx->SetLineWidth(1); bx->Draw("l");
    gY->SetPoint(b, xc, pubZ::Y[b]); gY->SetPointError(b, 0., pubZ::Ystat[b]);
  }
  gY->SetMarkerStyle(markFilledCircle); gY->SetMarkerSize(2.0); gY->SetMarkerColor(cPub); gY->SetLineColor(cPub); gY->SetLineWidth(3);
  gY->Draw("p same");
  const double edge[5] = {0., 10., 30., 50., 80.};
  const char *cl[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
  TLatex tc; tc.SetTextFont(42); tc.SetTextSize(0.040); tc.SetTextAlign(21); tc.SetTextColor(kGray+2);
  for(int i = 0; i < 5; i++){ TLine *l = new TLine(edge[i], 0.29, edge[i], 0.555); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->SetLineWidth(2); if(i > 0) l->Draw(); }
  for(int i = 0; i < 4; i++) tc.DrawLatex(i == 0 ? 6.5 : 0.5*(edge[i] + edge[i+1]), 0.567, cl[i]);
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.046); t.SetTextAlign(11);
  t.DrawLatex(0.17, 0.27, "CMS PRL 127 (2021) 102002, Z/#gamma* #rightarrow #it{l}^{+}#it{l}^{-}");
  t.DrawLatex(0.17, 0.21, "60 < #it{m}_{#it{ll}} < 120 GeV, |#it{y}_{Z}| < 2.1");
  TLatex tl; tl.SetNDC(); tl.SetTextAlign(11);
  tl.SetTextFont(61); tl.SetTextSize(0.064); tl.DrawLatex(0.13, 0.925, "CMS");
  tl.SetTextFont(52); tl.SetTextSize(0.050); tl.DrawLatex(0.235, 0.925, "Internal");
  tl.SetTextFont(42); tl.SetTextAlign(31); tl.DrawLatex(0.97, 0.925, "PbPb #sqrt{#it{s}_{NN}} = 5.02 TeV");

  gSystem->mkdir(Form("%s/figures/dimuonMass", repo), true);
  if(leftOnly){ savePdfTight(c, Form("%s/figures/dimuonMass/publishedZYield_PF.pdf", repo)); return; }

  // ---- right: own / published N_Z
  pR->cd(); pR->SetTicks(0, 1);
  const int N = 5;
  const char *lab[N] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const int iv[N] = {0, 4, 3, 2, 1};                    // index in NZ
  const int sLo[N] = {0, 11, 7, 3, 1}, sHi[N] = {0, 16, 10, 6, 2};
  TH1F *fr = new TH1F("frR", "", N, 0., N); fr->SetStats(0);
  for(int i = 0; i < N; i++) fr->GetXaxis()->SetBinLabel(i + 1, lab[i]);
  fr->GetXaxis()->SetLabelSize(0.066); fr->GetXaxis()->SetTickLength(0.); fr->GetXaxis()->SetLabelOffset(0.012);
  fr->GetYaxis()->SetTitle("#it{N}_{Z} (own #mu#mu count) / #it{N}_{Z} (published)");
  fr->GetYaxis()->SetTitleSize(0.058); fr->GetYaxis()->SetLabelSize(0.058); fr->GetYaxis()->SetTitleOffset(1.45); fr->GetYaxis()->SetNdivisions(505);
  fr->SetMinimum(0.60); fr->SetMaximum(0.90); fr->Draw("axis");
  TGraphErrors *gr = new TGraphErrors();
  double sw = 0., swx = 0.;
  printf("system   own N_Z   published N_Z   rel.unc(pub)   own/pub\n");
  for(int i = 0; i < N; i++){
    const double own = (*nz)[iv[i]], st = 1./sqrt((*nzr)[iv[i]]);
    const double pub = i == 0 ? pubZ::nzPP() : pubZ::nzSlices(sLo[i], sHi[i]);
    const double ru  = i == 0 ? sqrt(pow(pubZ::relUncPP(), 2) + pow(pubZ::relUncFy(), 2)) : pubZ::relUncSlices(sLo[i], sHi[i]);
    const double r = own/pub, e = r*sqrt(st*st + ru*ru);
    gr->SetPoint(i, i + 0.5, r); gr->SetPointError(i, 0., e);
    sw += 1./(e*e); swx += r/(e*e);
    printf("%-7s %9.0f %14.0f %12.2f%% %10.3f +- %.3f\n", lab[i], own, pub, 100.*ru, r, e);
  }
  const double mean = swx/sw;
  TLine *lm = new TLine(0., mean, N, mean); lm->SetLineStyle(7); lm->SetLineColor(kGray+2); lm->SetLineWidth(2); lm->Draw();
  gr->SetMarkerStyle(markFilledSquare); gr->SetMarkerSize(2.0); gr->SetMarkerColor(kBlack); gr->SetLineColor(kBlack); gr->SetLineWidth(3);
  gr->Draw("p same");
  TLatex tr; tr.SetNDC(); tr.SetTextFont(42); tr.SetTextSize(0.054); tr.SetTextAlign(11);
  tr.DrawLatex(0.24, 0.83, "#mu#mu, #it{p}_{T}^{#mu} > 15 GeV, |#eta^{#mu}| < 2.4,");
  tr.DrawLatex(0.24, 0.765, "no acceptance correction");
  tr.DrawLatex(0.24, 0.22, Form("dashed: weighted mean %.3f", mean));
  tl.SetTextFont(42); tl.SetTextSize(0.050); tl.SetTextAlign(31); tl.DrawLatex(0.96, 0.925, "pp and PbPb, 5.02 TeV");
  pR->RedrawAxis();

  gSystem->mkdir(Form("%s/figures/dimuonMass", repo), true);
  savePdfTight(c, Form("%s/figures/dimuonMass/publishedZNormalization_PF.pdf", repo));
}
