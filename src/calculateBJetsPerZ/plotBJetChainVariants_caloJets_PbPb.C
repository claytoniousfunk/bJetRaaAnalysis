// Nominal PbPb calo b-jet chain against a variant of it, per ratio: the chain's
// stop-gap purity (shared class groups, borrowed light shape) against the
// dedicated purity (smeared-pp light, own-class b and c templates). Both from
// the chain's output files; statistical errors only. The purity itself is
// compared in a fifth figure.
//
// Inputs   rootFiles/BJetPerZ_caloJets/bJetChain_caloJets_PbPb.root
//          rootFiles/BJetPerZ_caloJets/bJetChain_caloJets_PbPb<tag>.root
// Output   figures/bJetsPerZ_caloJets/variant<tag>_{bJetsPerZ_PbPbOverPP,bJetsPerZ_CP,
//            bOverIncl_PbPbOverPP,bOverIncl_CP,bPurity}.pdf
// Usage    root -l -b -q 'plotBJetChainVariants_caloJets_PbPb.C("_dedicatedPurity")'
// Run from src/calculateBJetsPerZ/

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMath.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"

const char *dir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/BJetPerZ_caloJets/";
const char *figDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bJetsPerZ_caloJets/";
const double xLo = 80., xHi = 200.;

static void blank(TH1D *h){ for(int b = 1; b <= h->GetNbinsX(); b++) if(h->GetBinContent(b) <= 0. || h->GetBinLowEdge(b) < xLo - 1e-6 || h->GetBinLowEdge(b) >= xHi - 1e-6){ h->SetBinContent(b, -999.); h->SetBinError(b, 0.); } }

void plotBJetChainVariants_caloJets_PbPb(const char *tag = "_dedicatedPurity",
                                          const char *labNom = "shared templates",
                                          const char *labVar = "smeared-pp light, own-class #it{b} and #it{c}")
{
  initPlotStyle();
  TFile *fN = TFile::Open(Form("%sbJetChain_caloJets_PbPb.root", dir)), *fV = TFile::Open(Form("%sbJetChain_caloJets_PbPb%s.root", dir, tag));
  if(!fN || fN->IsZombie() || !fV || fV->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  struct Set { const char *base, *ytitle, *file; int n, nx, ny; double yHi; };
  const Set sets[5] = {
    {"r_b_PbPbOverPP_C%d",        "#it{b} jets per #it{N}_{Z}: PbPb / pp",     "bJetsPerZ_PbPbOverPP", 4, 2, 2, 1.0},
    {"r_b_CP_C%d",                "#it{b} jets per #it{N}_{Z}: class / 50-80%", "bJetsPerZ_CP",         3, 3, 1, 1.6},
    {"r_bOverIncl_PbPbOverPP_C%d","#it{b} / inclusive: PbPb / pp",             "bOverIncl_PbPbOverPP", 4, 2, 2, 1.6},
    {"r_bOverIncl_CP_C%d",        "#it{b} / inclusive: class / 50-80%",        "bOverIncl_CP",         3, 3, 1, 2.6},
    {"bPurity_C%d",               "#it{b}-jet purity",                          "bPurity",              4, 2, 2, 1.0},
  };
  for(const Set &S : sets){
    TCanvas *cv = new TCanvas(Form("cv_%s", S.file), "", 520*S.nx, 460*S.ny);
    cv->Divide(S.nx, S.ny, 0.001, 0.001);
    for(int p = 0; p < S.n; p++){
      cv->cd(p + 1);
      gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
      TH1D *hN = nullptr, *hV = nullptr;
      fN->GetObject(Form(S.base, p + 1), hN); fV->GetObject(Form(S.base, p + 1), hV);
      if(!hN || !hV){ printf("ERROR: %s missing\n", Form(S.base, p + 1)); return; }
      hN = (TH1D*) hN->Clone(Form("n_%s_%d", S.file, p)); hV = (TH1D*) hV->Clone(Form("v_%s_%d", S.file, p));
      blank(hN); blank(hV);
      TH1F *fr = gPad->DrawFrame(xLo, 0., xHi, S.yHi);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle(S.ytitle);
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.3);
      if(S.yHi > 1.){ TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw(); }
      styleH(hN, "#999999", markOpenCircle, 1.2); hN->Draw("E1 X0 same");
      styleH(hV, "#000000", markFilledCircle, 1.2); hV->Draw("E1 X0 same");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.17, 0.935, S.n == 4 ? Form("%s%s, calo jets", coarseLabel[p], TString(S.base).Contains("PbPbOverPP") ? " / pp" : "")
                                         : Form("%s / 50-80%%, calo jets", coarseLabel[p]));
      if(p == 0){
        TLegend *lg = makeLegend(0.17, 0.74, 0.92, 0.88, 0.042);
        lg->AddEntry(hN, labNom, "pe"); lg->AddEntry(hV, labVar, "pe"); lg->Draw();
      }
    }
    savePdfTight(cv, Form("%svariant%s_%s.pdf", figDir, tag, S.file));
    delete cv;
  }
  printf("figures variant%s_*.pdf in %s\n", tag, figDir);
}
