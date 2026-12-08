// Plot the independent muon reco+tight-ID efficiency (muonRecoEfficiency_crossCheck.C
// output) against the production numbers from the golden muonReco scans.
//
// Per sample (pp, PbPb all centralities), vs muon pT and vs muon eta (pT > 15):
//   production   h_tightRecoMuon* / h_inclGenMuon*, weighted  -- numerator on the
//                matched RECO muon's pT/eta, denominator on GEN (its definition)
//   cross-check  gen / gen, pThat-weighted
//   cross-check  gen / gen, unweighted
//
// Usage: root -l -b -q 'plotMuonRecoEfficiency_crossCheck.C("mrc_pp.root","mrc_PbPb.root")'

#include "TFile.h"
#include "TH1D.h"
#include "TGraphAsymmErrors.h"
#include "TEfficiency.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include <vector>
#include <cmath>
#include "../../headers/plotting/plotStyle.h"

namespace mrcp {

const char *goldenPP   = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIA/final/PYTHIA_scan_muonReco_mu12_tight.root";
const char *goldenPbPb = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/final/PYTHIAHYDJET_DiJet_scan_muonReco_mu12_tight.root";
const char *outDir     = "../../figures/muonReconstructionEfficiency/";

const std::vector<double> ptEdges  = {15, 20, 25, 30, 40, 50, 70, 100};
const std::vector<double> etaEdges = {-2.0, -1.2, -0.4, 0.4, 1.2, 2.0};

// ratio graph with Clopper-Pearson intervals on effective counts
TGraphAsymmErrors* ratio(TH1D *num, TH1D *den, double xshift)
{
  TGraphAsymmErrors *g = new TGraphAsymmErrors();
  for (int b = 1; b <= den->GetNbinsX(); b++) {
    double sw = den->GetBinContent(b), sw2 = std::pow(den->GetBinError(b), 2), k = num->GetBinContent(b);
    if (sw <= 0) continue;
    double e = std::min(k / sw, 1.0), s = sw2 > 0 ? sw / sw2 : 1.;
    double N = sw * s, K = std::min(k * s, N);
    double lo = TEfficiency::ClopperPearson(N, K, 0.682689, false);
    double hi = TEfficiency::ClopperPearson(N, K, 0.682689, true);
    double x = den->GetBinCenter(b), dx = 0.5 * den->GetBinWidth(b);
    int p = g->GetN();
    g->SetPoint(p, x + xshift * dx, e);
    g->SetPointError(p, dx * (1 + xshift), dx * (1 - xshift), std::max(e - lo, 0.), std::max(hi - e, 0.));
  }
  return g;
}

TH1D* rebinned(TH1D *h, const std::vector<double> &e, const char *name)
{
  TH1D *r = (TH1D*) h->Rebin(e.size() - 1, name, e.data());
  r->SetDirectory(nullptr);
  return r;
}

void panel(TGraphAsymmErrors *gProd, TGraphAsymmErrors *gW, TGraphAsymmErrors *gU,
           const char *xTitle, double xlo, double xhi, const char *title, const char *out)
{
  TCanvas c("c", "c", 700, 600);
  gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.06);
  TH1D frame("frame", "", 100, xlo, xhi);
  frame.SetStats(0); frame.SetMinimum(0.5); frame.SetMaximum(1.15);
  frame.GetXaxis()->SetTitle(xTitle);
  frame.GetYaxis()->SetTitle("Muon reco + tight-ID efficiency");
  frame.GetXaxis()->SetTitleSize(0.05); frame.GetYaxis()->SetTitleSize(0.05);
  frame.GetXaxis()->SetLabelSize(0.045); frame.GetYaxis()->SetLabelSize(0.045);
  frame.GetYaxis()->SetTitleOffset(1.25);
  frame.Draw("axis");
  TLine l; l.SetLineStyle(3); l.DrawLine(xlo, 1, xhi, 1);

  auto style = [](TGraphAsymmErrors *g, const char *hex, int mark) {
    int col = TColor::GetColor(hex);
    g->SetMarkerColor(col); g->SetLineColor(col); g->SetMarkerStyle(mark); g->SetMarkerSize(1.2); g->SetLineWidth(2); };
  style(gProd, hexData, markFilledCircle);
  style(gW, hexCorrected, markOpenDiamond);
  style(gU, hexMC, markOpenSquare);
  gW->Draw("P same"); gU->Draw("P same"); gProd->Draw("P same");

  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.042);
  t.DrawLatex(0.18, 0.87, title);
  t.SetTextSize(0.034);
  t.DrawLatex(0.18, 0.82, "tight ID, |#eta^{#mu}| < 2.0, #it{p}_{T}^{#mu} > 15 GeV");
  TLegend *leg = makeLegend(0.18, 0.17, 0.75, 0.35, 0.034);
  leg->AddEntry(gProd, "production (reco / gen variable, weighted)", "p");
  leg->AddEntry(gW, "cross-check (gen / gen, weighted)", "p");
  if (gU->GetN() > 0) leg->AddEntry(gU, "cross-check (gen / gen, unweighted)", "p");
  leg->Draw();
  c.SaveAs(out);
}

void doSample(const char *mineFile, const char *golden, const char *sfxGolden, const char *mineTag,
              const char *title, const char *outTag)
{
  TFile *fM = TFile::Open(mineFile), *fG = TFile::Open(golden);
  if (!fM || fM->IsZombie() || !fG || fG->IsZombie()) { printf("cannot open inputs for %s\n", outTag); return; }
  auto getM = [&](const char *n) { TH1D *h = (TH1D*) fM->Get(Form("%s_%s", n, mineTag)); return h; };
  auto getG = [&](const char *n) { TH1D *h = (TH1D*) fG->Get(Form("%s%s", n, sfxGolden)); return h; };

  // pT
  TH1D *gN = rebinned(getG("h_tightRecoMuonPt"), ptEdges, Form("gN_%s", outTag));
  TH1D *gD = rebinned(getG("h_inclGenMuonPt"),   ptEdges, Form("gD_%s", outTag));
  panel(ratio(gN, gD, 0.), ratio(getM("num_genPt"), getM("den_genPt"), 0.25),
        ratio(getM("num_genPt_uw"), getM("den_genPt_uw"), -0.25),
        "#it{p}_{T}^{#mu} [GeV]", 15, 100, title, Form("%smuonRecoEff_crossCheck_pt_%s.pdf", outDir, outTag));

  // eta (unweighted eta histograms are not stored: weighted only)
  TH1D *gNe = rebinned(getG("h_tightRecoMuonEta"), etaEdges, Form("gNe_%s", outTag));
  TH1D *gDe = rebinned(getG("h_inclGenMuonEta"),   etaEdges, Form("gDe_%s", outTag));
  TGraphAsymmErrors *empty = new TGraphAsymmErrors();
  panel(ratio(gNe, gDe, 0.), ratio(getM("num_genEta"), getM("den_genEta"), 0.25), empty,
        "#eta^{#mu}", -2.0, 2.0, title, Form("%smuonRecoEff_crossCheck_eta_%s.pdf", outDir, outTag));
}

} // namespace mrcp

void plotMuonRecoEfficiency_crossCheck(const char *minePP, const char *minePbPb)
{
  initPlotStyle();
  gSystem->mkdir(mrcp::outDir, true);
  mrcp::doSample(minePP,   mrcp::goldenPP,   "",    "C0", "PYTHIA (pp)",           "pp");
  mrcp::doSample(minePbPb, mrcp::goldenPbPb, "_C0", "C0", "PYTHIA+HYDJET, all centralities", "PbPb");
}
