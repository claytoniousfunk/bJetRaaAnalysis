// b purity vs jet pT for talks: pp and PbPb 0-10% in one panel, 80-200 GeV,
// statistical bars and the total purity systematic as boxes.
//
// Inputs
//   pp    rootFiles/systematics/bPuritySys_total_caloJets_pp.root
//           h_bPurity_nominal (fit error), h_sysRel_total
//   PbPb  rootFiles/BJetPerZ_caloJets/bJetChain_caloJets_PbPb.root : bPurity_C1
//         (the chain's purity, as used downstream), with the relative total of
//         rootFiles/systematics/bPuritySys_caloJets_PbPb.root : h_sysRel_total_C1
//         (the dedicated fit's systematic, carried over as a relative number,
//         exactly as bJetsPerZSys_caloJets_PbPb.C does)
// Output  figures/bPurity/bPurity_ppVsCentral_caloJets.pdf
// Usage   root -l -b -q plotBPurity_ppVsCentral_caloJets.C   (from src/plots/bPurity/)

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TBox.h"
#include "TColor.h"
#include "../../../headers/plotting/plotStyle.h"

const char *ppPath    = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bPuritySys_total_caloJets_pp.root";
const char *chainPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/BJetPerZ_caloJets/bJetChain_caloJets_PbPb.root";
const char *aaSysPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bPuritySys_caloJets_PbPb.root";
const char *outPdf    = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity/bPurity_ppVsCentral_caloJets.pdf";
const double xLo = 80., xHi = 200.;

static void drawBoxes(TH1D *nom, TH1D *rel, int col)
{
  for(int b = 1; b <= nom->GetNbinsX(); b++){
    double y = nom->GetBinContent(b), lo = nom->GetBinLowEdge(b), hi = nom->GetXaxis()->GetBinUpEdge(b);
    if(y <= 0. || lo < xLo - 1e-6 || lo >= xHi - 1e-6) continue;
    TBox *bx = new TBox(lo, y*(1. - rel->GetBinContent(b)), hi, y*(1. + rel->GetBinContent(b)));
    bx->SetFillColorAlpha(col, 0.25); bx->SetLineColor(col); bx->Draw();
  }
}
static void blankOutside(TH1D *h)
{
  for(int b = 1; b <= h->GetNbinsX(); b++){
    double lo = h->GetBinLowEdge(b);
    if(h->GetBinContent(b) <= 0. || lo < xLo - 1e-6 || lo >= xHi - 1e-6){ h->SetBinContent(b, -9.); h->SetBinError(b, 0.); }
  }
}

void plotBPurity_ppVsCentral_caloJets()
{
  initPlotStyle();
  TFile *fP = TFile::Open(ppPath), *fC = TFile::Open(chainPath), *fS = TFile::Open(aaSysPath);
  for(TFile *f : {fP, fC, fS}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  TH1D *pp = nullptr, *ppRel = nullptr, *aa = nullptr, *aaRel = nullptr;
  fP->GetObject("h_bPurity_nominal", pp); fP->GetObject("h_sysRel_total", ppRel);
  fC->GetObject("bPurity_C1", aa);        fS->GetObject("h_sysRel_total_C1", aaRel);
  if(!pp || !ppRel || !aa || !aaRel){ printf("ERROR: a histogram is missing\n"); return; }
  if(pp->GetNbinsX() != aa->GetNbinsX() || aaRel->GetNbinsX() != aa->GetNbinsX()){ printf("ERROR: binnings differ\n"); return; }

  const int colPP = TColor::GetColor(okabeHex[7]), colAA = TColor::GetColor(okabeHex[6]);
  TCanvas *c = new TCanvas("cPur", "", 700, 650);
  c->SetLeftMargin(0.15); c->SetBottomMargin(0.14); c->SetRightMargin(0.04); c->SetTopMargin(0.05);
  TH1F *fr = c->DrawFrame(xLo, 0., xHi, 1.);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("#it{b}-jet purity");
  fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055);
  fr->GetXaxis()->SetLabelSize(0.048); fr->GetYaxis()->SetLabelSize(0.048);
  fr->GetXaxis()->SetTitleOffset(1.1); fr->GetYaxis()->SetTitleOffset(1.25); fr->GetYaxis()->SetNdivisions(505);

  drawBoxes(pp, ppRel, colPP); drawBoxes(aa, aaRel, colAA);
  TH1D *dP = (TH1D*) pp->Clone("dP"), *dA = (TH1D*) aa->Clone("dA");
  blankOutside(dP); blankOutside(dA);
  styleH(dP, okabeHex[7], markOpenSquare, 1.6);   dP->SetLineWidth(2); dP->Draw("E1 X0 same");
  styleH(dA, "#000000", markFilledCircle, 1.6);   dA->SetLineWidth(2); dA->Draw("E1 X0 same");

  TLegend *lg = makeLegend(0.55, 0.66, 0.93, 0.90, 0.050);
  lg->AddEntry(dP, "pp", "pe");
  lg->AddEntry(dA, "PbPb 0-10%", "pe");
  TBox *lb = new TBox(); lb->SetFillColorAlpha(colAA, 0.25); lb->SetLineColor(colAA);
  lg->AddEntry(lb, "total syst.", "f");
  lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
  la.DrawLatex(0.19, 0.88, "calo jets");

  savePdfTight(c, outPdf);
  delete c;
  printf("wrote %s\n", outPdf);
}
