// Reco-level muon-tagged fraction of jets, PF MBcaloMatched chain (2026-10-09):
//   f_tag(pT) = (muon-tagged jets per N_Z) / (inclusive jets per N_Z), both MEASURED
// (no unfolding, no purity), per system, on the b-jet binning; and its PbPb / pp
// ratio per class. Written to localize the falling b-jet R_Z: if the tagged
// fraction already falls with pT in PbPb relative to pp at reco level, the chain's
// flat PbPb/pp tag-frequency assumption (f_pp x a constant muon-efficiency ratio)
// turns that into a falling R_Z.
//
// numerator    muTagJetPt_<cls> of bJetChain_PFJets_PbPb_dedicatedPurity.root (PbPb,
//              SingleMuon, muon-triggered, tagged jets, counts) and
//              h_muTagJetPt_counts of bJetSpectrum_PFJets_pp.root (pp), / N_Z
// denominator  jetsPerZ_fine_<sys> of jetsPerZSpectra_PFJets_MBcaloMatched_coarseMuEff.root,
//              calculateJetsPerZ.cc(false,0,-1.,false,true): the stitched,
//              fake-jet-subtracted inclusive spectrum WITHOUT unfolding, per Z,
//              counts per 5 GeV, summed into the b-jet bins
// N_Z          the NZ vector of that same file (the chain's N_Z)
// Not corrected: the PbPb mu12 trigger efficiency (a pT-flat factor 1.14 / 1.07 /
// 1.04 / 1.02 in the four classes, user's choice), so only the SHAPE of the PbPb/pp
// ratio is meaningful, not its level.
//
// Output: figures/muonTaggingFraction/taggedFraction_PF.pdf (fractions; PbPb/pp, normalised at 80-100 GeV)
// Usage, from src/plots/muonTaggingFraction/:  root -l -b -q plotTaggedFraction_PF.C
#include "TFile.h"
#include "TH1D.h"
#include "TVectorD.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "../../../headers/plotting/plotStyle.h"

namespace ptf {
const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const int NE = 10; const double edges[NE] = {50,60,70,80,100,120,150,200,300,500};
const char *sys[5] = {"pp", "C1", "C2", "C3", "C4"}, *lab[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
// fine (5 GeV, counts) -> b-jet bins by bin centre, errors in quadrature
TH1D* toEdges(TH1D *h, const char *name){
  TH1D *o = new TH1D(name, "", NE - 1, edges); o->SetDirectory(nullptr); o->Sumw2();
  for(int i = 1; i <= h->GetNbinsX(); i++){ int b = o->FindBin(h->GetBinCenter(i)); if(b < 1 || b > NE - 1) continue;
    o->SetBinContent(b, o->GetBinContent(b) + h->GetBinContent(i)); o->SetBinError(b, std::hypot(o->GetBinError(b), h->GetBinError(i))); }
  return o;
}
} // namespace ptf
using namespace ptf;

void plotTaggedFraction_PF(){
  initPlotStyle();
  TFile *fI = TFile::Open(Form("%s/src/calculateJetsPerZ/rootFiles/JetsPerZ/jetsPerZSpectra_PFJets_MBcaloMatched_coarseMuEff.root", base));
  TFile *fC = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity.root", base));
  TFile *fP = TFile::Open(Form("%s/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp.root", base));
  if(!fI || fI->IsZombie()){ printf("ERROR: the unfolding-off inclusive file is missing -- run calculateJetsPerZ.cc(false,0,-1.,false,true)\n"); return; }
  for(TFile *f : {fC, fP}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  TVectorD *NZ = (TVectorD*) fI->Get("NZ"); if(!NZ){ printf("ERROR: NZ missing\n"); return; }
  TH1D *frac[5];
  printf("reco-level muon-tagged fraction (tagged / inclusive, both per N_Z)\n  bin      ");
  for(int s = 0; s < 5; s++) printf("  %-16s", lab[s]); printf("\n");
  for(int s = 0; s < 5; s++){
    TH1D *tg = nullptr, *in = nullptr;
    if(s == 0) fP->GetObject("h_muTagJetPt_counts", tg); else fC->GetObject(Form("muTagJetPt_%s", sys[s]), tg);
    fI->GetObject(Form("jetsPerZ_fine_%s", sys[s]), in);
    if(!tg || !in){ printf("ERROR: %s inputs missing\n", sys[s]); return; }
    TH1D *inE = toEdges(in, Form("inE_%s", sys[s]));
    frac[s] = (TH1D*) tg->Clone(Form("tagFrac_%s", sys[s])); frac[s]->SetDirectory(nullptr);
    if(frac[s]->GetNbinsX() != NE - 1){ printf("ERROR: %s tagged spectrum not on the b-jet binning\n", sys[s]); return; }
    frac[s]->Scale(1./(*NZ)[s]);
    frac[s]->Divide(inE);
  }
  for(int b = 4; b < NE; b++){ printf("  %3.0f-%3.0f", edges[b-1], edges[b]);
    for(int s = 0; s < 5; s++) printf("  %.4f +- %.4f", frac[s]->GetBinContent(b), frac[s]->GetBinError(b)); printf("\n"); }
  printf("\nPbPb / pp of the tagged fraction, normalised at 80-100 GeV (the mu12 trigger efficiency is not corrected)\n");
  for(int s = 1; s < 5; s++){ printf("  %-7s", lab[s]); const double r0 = frac[s]->GetBinContent(4)/frac[0]->GetBinContent(4);
    for(int b = 4; b < NE - 1; b++) printf("  %3.0f-%3.0f %.2f", edges[b-1], edges[b], frac[s]->GetBinContent(b)/frac[0]->GetBinContent(b)/r0); printf("\n"); }

  // figure: left, the fractions; right, PbPb/pp normalised at 80-100 GeV
  gSystem->mkdir(Form("%s/figures/muonTaggingFraction", base), true);
  TCanvas *cv = new TCanvas("ctf", "", 1300, 600); cv->Divide(2, 1, 0.001, 0.001);
  const char *hx[5] = {hexData, okabeHex[6], okabeHex[5], okabeHex[3], okabeHex[1]};
  const int mk[5] = {markOpenCircle, markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
  cv->cd(1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.07); gPad->SetBottomMargin(0.13);
  double ymax = 0.; for(int s = 0; s < 5; s++) for(int b = 4; b < NE - 1; b++) ymax = std::max(ymax, frac[s]->GetBinContent(b) + frac[s]->GetBinError(b));
  TH1F *f1 = gPad->DrawFrame(80., 0., 300., 1.35*ymax); f1->GetXaxis()->SetTitle("reco #it{p}_{T}^{jet} [GeV]"); f1->GetYaxis()->SetTitle("muon-tagged / inclusive jets (reco)");
  f1->GetXaxis()->SetTitleSize(0.05); f1->GetYaxis()->SetTitleSize(0.05); f1->GetYaxis()->SetTitleOffset(1.4);
  TLegend *lg = makeLegend(0.18, 0.66, 0.50, 0.90, 0.040);
  for(int s = 0; s < 5; s++){ TH1D *h = (TH1D*) frac[s]->Clone(Form("fd%d", s)); h->SetDirectory(nullptr);
    for(int b = 1; b < NE; b++) if(edges[b-1] < 80. - 1e-6 || edges[b] > 300. + 1e-6){ h->SetBinContent(b, -999.); h->SetBinError(b, 0.); }
    styleH(h, hx[s], mk[s], mk[s] == markFilledDiamond ? 1.7 : 1.2); h->Draw("E1 X0 same"); lg->AddEntry(h, lab[s], "pe"); }
  lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040); la.DrawLatex(0.17, 0.95, "PF jets, |#it{#eta}| < 1.6, per #it{N}_{Z}; PbPb not mu12-efficiency corrected");
  cv->cd(2); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.07); gPad->SetBottomMargin(0.13);
  TH1F *f2 = gPad->DrawFrame(80., 0.3, 300., 1.5); f2->GetXaxis()->SetTitle("reco #it{p}_{T}^{jet} [GeV]"); f2->GetYaxis()->SetTitle("tagged fraction PbPb / pp (= 1 at 80-100 GeV)");
  f2->GetXaxis()->SetTitleSize(0.05); f2->GetYaxis()->SetTitleSize(0.05); f2->GetYaxis()->SetTitleOffset(1.4);
  TLine *l = new TLine(80., 1., 300., 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw();
  TLegend *lg2 = makeLegend(0.18, 0.15, 0.50, 0.36, 0.040);
  for(int s = 1; s < 5; s++){ TH1D *r = (TH1D*) frac[s]->Clone(Form("fr%d", s)); r->SetDirectory(nullptr); r->Divide(frac[0]);
    const double r0 = r->GetBinContent(4); r->Scale(1./r0);
    for(int b = 1; b < NE; b++) if(edges[b-1] < 80. - 1e-6 || edges[b] > 300. + 1e-6){ r->SetBinContent(b, -999.); r->SetBinError(b, 0.); }
    styleH(r, hx[s], mk[s], mk[s] == markFilledDiamond ? 1.7 : 1.2); r->Draw("E1 X0 same"); lg2->AddEntry(r, lab[s], "pe"); }
  lg2->Draw();
  savePdfTight(cv, Form("%s/figures/muonTaggingFraction/taggedFraction_PF.pdf", base));
  printf("\nwrote figures/muonTaggingFraction/taggedFraction_PF.pdf\n");
}
