// Muon reco + tight-ID efficiency per centrality class: Z -> mu mu tag and
// probe in data against the simulation values the analysis applies.
//
// Data values are the integrated "all" step (any muon object -> tight ID,
// pT > 15 GeV, |eta| < 2.0, same-sign background subtraction) printed by
// muonTagAndProbeEfficiency.C on
//   PbPb  rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_muonTagAndProbe.root
//         (2026-10-04), hiBin ranges 0-20 / 20-60 / 60-100 / 100-160
//   pp    rootFiles/scanningOuput/pp/pp_HighEGJet_tnp.root (2026-10-01)
// Error bars: statistical. Boxes: the background systematic, the shift under
// the sideband subtraction relative to the same-sign one, largest in central
// PbPb where the tag carries no isolation cut. The PbPb SingleMuon sample is
// muon triggered, so its values are biased up by at most ~0.005-0.015 (see the
// scan header); the pp sample is jet triggered and unbiased.
//
// Re-run muonTagAndProbeEfficiency.C and update the table if the inputs change.
// Output: figures/muonReconstructionEfficiency/muonRecoEff_tagAndProbe_vsCent.pdf
// Usage: root -l -b -q plotMuonRecoEff_tagAndProbe_vsCent.C  (from this directory)
#include "../../headers/plotting/plotStyle.h"

void plotMuonRecoEff_tagAndProbe_vsCent(){
  // x: class centre, half-width; order 0-10, 10-30, 30-50, 50-80, then pp drawn at 95 +- 4
  const int N = 5;
  const double x[N]   = {5., 20., 40., 65., 95.};
  const double ex[N]  = {5., 10., 10., 15., 4.};
  const double eff[N] = {0.9573, 0.9673, 0.9709, 0.9776, 0.9638};
  const double eUp[N] = {0.0026, 0.0017, 0.0025, 0.0042, 0.0010};
  const double eDn[N] = {0.0027, 0.0018, 0.0027, 0.0050, 0.0011};
  const double sys[N] = {0.0151, 0.0044, 0.0046, 0.0025, 0.0011};
  const char *lab[N]  = {"0-10%", "10-30%", "30-50%", "50-80%", "pp"};

  gStyle->SetOptStat(0);
  TCanvas *c = new TCanvas("cEff", "", 700, 650);
  c->SetLeftMargin(0.15); c->SetBottomMargin(0.14); c->SetTopMargin(0.06); c->SetRightMargin(0.04);
  TH1F *fr = new TH1F("fr", "", 1, 0., 100.);
  fr->GetYaxis()->SetRangeUser(0.90, 1.01);
  fr->GetXaxis()->SetTitle("centrality [%]"); fr->GetYaxis()->SetTitle("muon reco + tight ID efficiency");
  fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.048);
  fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042);
  fr->GetYaxis()->SetTitleOffset(1.45);
  fr->GetXaxis()->SetNdivisions(510);
  fr->Draw("axis");
  TLine *one = new TLine(0., 1., 100., 1.); one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();
  TLine *sep = new TLine(88., 0.90, 88., 1.01); sep->SetLineStyle(3); sep->SetLineColor(kGray+2); sep->Draw();

  // background-method spread as boxes
  for(int i = 0; i < N; i++){
    TBox *b = new TBox(x[i]-ex[i], eff[i]-sys[i], x[i]+ex[i], eff[i]+sys[i]);
    b->SetFillColorAlpha(TColor::GetColor(okabeHex[2]), 0.35); b->SetLineWidth(0); b->Draw();
  }
  // data
  TGraphAsymmErrors *g = new TGraphAsymmErrors(N, x, eff, ex, ex, eDn, eUp);
  g->SetMarkerStyle(markFilledCircle); g->SetMarkerSize(1.2); g->SetMarkerColor(kBlack); g->SetLineColor(kBlack); g->SetLineWidth(2);
  g->Draw("pz same");

  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034);
  for(int i = 0; i < N; i++){
    double xn = 0.15 + 0.81*x[i]/100.;
    t.SetTextAlign(21); t.DrawLatex(xn, 0.905, lab[i]);
  }
  t.SetTextAlign(11);
  TLegend *leg = makeLegend(0.18, 0.20, 0.70, 0.34, 0.034);
  leg->AddEntry(g, "Z #rightarrow #mu#mu tag & probe, data (stat)", "pe");
  TBox *bl = new TBox(); bl->SetFillColorAlpha(TColor::GetColor(okabeHex[2]), 0.35); bl->SetLineWidth(0);
  leg->AddEntry(bl, "background subtraction (syst)", "f");
  leg->Draw();
  t.SetTextSize(0.034); t.DrawLatex(0.18, 0.40, "any muon object #rightarrow tight ID, #it{p}_{T} > 15 GeV, |#eta| < 2.0");   // in the empty band above the legend
  t.SetTextFont(62); t.SetTextSize(0.040); t.DrawLatex(0.15, 0.955, "CMS Internal");
  savePdfTight(c, "../../figures/muonReconstructionEfficiency/muonRecoEff_tagAndProbe_vsCent.pdf");
}
