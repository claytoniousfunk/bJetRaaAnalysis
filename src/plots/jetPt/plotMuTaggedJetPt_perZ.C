// Muon-tagged, muon-triggered jet spectra per Z, the input to the b-jet chain
// (h_inclRecoJetPt_inclRecoMuonTag_triggerOn), on the b-jet axis of
// calculateBJetsPerZ.cc. Two separate figures, never overlaid, because the
// two systems are not yet on the same jet collection:
//   muTaggedJetPt_perZ_caloJets_pp.pdf    pp calo SingleMuon (2026-09-29)
//   muTaggedJetPt_perZ_caloJets_PbPb.pdf  PbPb calo SingleMuon (2026-10-04,
//                                         ultraFine slices summed)
// N_Z as in calculateJetsPerZ.cc: opposite sign, 60-120 GeV, / eps_mu^2 with
// the coarse-class efficiencies. Per Z, per GeV; no purity, no corrections.
// Usage: root -l -b -q plotMuTaggedJetPt_perZ.C   (from src/plots/jetPt/)
#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/fitParameters/muonRecoEff_tagAndProbe.h"

static const int NE = 10; static double edges[NE] = {60,70,80,90,100,120,150,200,300,500};
// simulation values, as calculateJetsPerZ.cc applies them (useTagAndProbeMuonEff = false)
static const double muEffPP = 0.9708, muEffCoarse[4] = {0.8627, 0.9069, 0.9856, 0.9778};

static TH1D* perZ(TH1D *jets, TH1D *mass, double eff, const char *name){
  double nz = mass->Integral(mass->FindBin(60.), mass->FindBin(120.-1e-6))/(eff*eff);
  TH1D *h = (TH1D*) jets->Rebin(NE-1, name, edges); h->SetDirectory(nullptr);
  divideByBinwidth(h); h->Scale(1./nz);
  return h;
}
static void frame(TH1D *h, const char *ytitle){
  h->SetTitle(""); h->GetXaxis()->SetTitle("jet #it{p}_{T} [GeV]"); h->GetYaxis()->SetTitle(ytitle);
  h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045);
  h->GetYaxis()->SetTitleOffset(1.5); h->GetXaxis()->SetRangeUser(60., 500.);
}

void plotMuTaggedJetPt_perZ(){
  gStyle->SetOptStat(0);
  const char *yt = "#frac{1}{#it{N}_{Z}} #frac{d#it{N}_{jet}^{#mu-tag}}{d#it{p}_{T}} [GeV^{-1}]";

  // ---- pp calo
  TFile *fp = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_SingleMuon_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-9-29.root");
  TH1D *jp = nullptr, *mp = nullptr; fp->GetObject("h_inclRecoJetPt_inclRecoMuonTag_triggerOn", jp); fp->GetObject("h_dimuonMass", mp);
  if(!jp || !mp){ printf("ERROR: pp histograms missing\n"); return; }
  TH1D *hp = perZ(jp, mp, muEffPP, "muTag_pp");
  TCanvas *c1 = new TCanvas("cpp", "", 700, 650); c1->SetLeftMargin(0.17); c1->SetBottomMargin(0.13); c1->SetLogy();
  styleH(hp, hexData, markFilledCircle, 1.1); frame(hp, yt); hp->Draw("e1");
  TLine *l = new TLine(80., hp->GetMinimum(), 80., hp->GetMaximum()); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.045);
  t.DrawLatex(0.22, 0.86, "pp 5.02 TeV, calo jets"); t.SetTextSize(0.036);
  t.DrawLatex(0.22, 0.80, "SingleMuon, #mu-tagged (#it{p}_{T}^{#mu} > 15 GeV, #Delta#it{R} < 0.4), mu12 fired");
  t.DrawLatex(0.22, 0.75, "60-80 GeV: unfolding buffer, not reported");
  savePdfTight(c1, "../../../figures/jetPt/muTaggedJetPt_perZ_caloJets_pp.pdf");

  // ---- PbPb calo (2026-10-04 SingleMuon calo scan)
  TFile *fa = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_caloJets_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-4_ultraFineCentBins.root");
  TCanvas *c2 = new TCanvas("caa", "", 700, 650); c2->SetLeftMargin(0.17); c2->SetBottomMargin(0.13); c2->SetLogy();
  TLegend *leg = makeLegend(0.22, 0.18, 0.55, 0.42, 0.04);
  const int mk[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
  for(int ci = 0; ci < NCoarse; ci++){
    TH1D *j = coarseSum1(fa, "h_inclRecoJetPt_inclRecoMuonTag_triggerOn", ci, "mt");
    TH1D *m = coarseSum1(fa, "h_dimuonMass", ci, "mt");
    if(!j || !m){ printf("ERROR: PbPb class %d missing\n", ci); return; }
    TH1D *h = perZ(j, m, muEffCoarse[ci], Form("muTag_C%d", ci+1));
    styleH(h, okabeHex[ci], mk[ci], 1.1); frame(h, yt);
    if(ci == 0){ h->GetYaxis()->SetRangeUser(3e-7, 3.); h->Draw("e1"); } else h->Draw("e1 same");
    leg->AddEntry(h, Form("PbPb %s", coarseLabel[ci]), "pe");
  }
  leg->Draw();
  TLatex t2; t2.SetNDC(); t2.SetTextFont(42); t2.SetTextSize(0.045);
  t2.DrawLatex(0.22, 0.86, "PbPb 5.02 TeV, calo jets"); t2.SetTextSize(0.036);
  t2.DrawLatex(0.22, 0.80, "SingleMuon, #mu-tagged, mu12 fired; per #it{Z}");
  savePdfTight(c2, "../../../figures/jetPt/muTaggedJetPt_perZ_caloJets_PbPb.pdf");
  return;
}
