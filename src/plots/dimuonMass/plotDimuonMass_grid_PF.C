// Opposite- and same-sign dimuon mass spectra of the Z count, pp and the four
// PbPb classes in one 3x2 shared-border grid (pp, 50-80 ... 0-10%), log y, each
// system normalized to its own opposite-sign count in 60-120 GeV, CMS style (AN
// figure for the Z-counting section, 2026-11-05). Replaces the separate pp and
// coarse-class figures of plotDimuonMass_coarseCent.C in the AN.
//
// Copy of the mass grid of src/systematics/plotNZSys_PF.C (included: same
// Z-count files, histograms, 3 GeV bins, normalization, markers and layout),
// without the 70-110 GeV mass-window shading, which belongs to the systematic;
// each panel lists N_OS and N_SS in the counting window 60-120 GeV instead of
// the systematics values. The counting window is the whole axis.
//
// Usage: root -l -b -q plotDimuonMass_grid_PF.C   (from src/plots/dimuonMass/)
// Writes figures/dimuonMass/dimuonMass_grid_PF.pdf

#include "../../systematics/plotNZSys_PF.C"

void plotDimuonMass_grid_PF(){
  using namespace nzs;
  // plotNZSys_PF.C's paths are relative to src/systematics/
  const TString sysDir = "../../systematics/";
  TFile *fp = TFile::Open(fPP), *fa = TFile::Open(sysDir + fPbPb);
  if(!fp || !fa || fp->IsZombie() || fa->IsZombie()){ printf("ERROR: input missing\n"); return; }

  TH1D *os[5], *ss[5];
  fp->GetObject("h_dimuonMass", os[0]); fp->GetObject("h_dimuonMass_sameSign", ss[0]);
  for(int ci = 0; ci < NCoarse; ci++){
    os[ci+1] = coarseSum1(fa, "h_dimuonMass", ci, "os");
    ss[ci+1] = coarseSum1(fa, "h_dimuonMass_sameSign", ci, "ss");
  }
  const char *lab[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  for(int i = 0; i < 5; i++) if(!os[i] || !ss[i]){ printf("ERROR: dimuon histograms missing for %s\n", lab[i]); return; }

  double nOS[5], nSS[5];
  for(int i = 0; i < 5; i++){
    nOS[i] = cnt(os[i], zLo, zHi); nSS[i] = cnt(ss[i], zLo, zHi);
    printf("%-12s N_OS %9.1f  N_SS %7.1f  (%.2f%%)\n", lab[i], nOS[i], nSS[i], 100.*nSS[i]/nOS[i]);
  }

  initPlotStyle();
  gSystem->mkdir("../../../figures/dimuonMass", true);

  TCanvas *c = new TCanvas("cZmass", "", 1500, 1000);
  GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
  const double yLo = 3e-6, yHi = 1500.;
  TH1D *legO = nullptr, *legS = nullptr;
  const int order[5] = {0, 4, 3, 2, 1};   // pp, 50-80, 30-50, 10-30, 0-10
  for(int p = 0; p < 6; p++){
    const int ix = p % 3, iy = p / 3, i = p < 5 ? order[p] : 5;
    g.at(ix, iy)->cd(); gPad->SetLogy();
    TH1F *fr = gPad->DrawFrame(zLo, yLo, zHi, yHi); g.styleFrame(fr, ix, iy, 0.060);
    fr->GetXaxis()->SetNdivisions(506); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);   // "60" at the seam
    if(i == 5){   // legend panel, same frame so the bottom row keeps its axis
      TLegend *leg = makeLegend(g.frameLeft(ix) + 0.05, 0.66, 0.97, 0.86, 0.060*g.sizeScale());
      leg->AddEntry(legO, "opposite sign (OS)", "pe");
      leg->AddEntry(legS, "same sign (SS)", "pe");
      leg->Draw();
      g.text(ix, iy, 0.52, "tight #mu, #it{p}_{T}^{#mu} > 15 GeV, |#it{#eta}^{#mu}| < 2.4", 0.050);
      g.text(ix, iy, 0.61, "trigger-weighted pairs", 0.050);
      g.text(ix, iy, 0.70, "#it{N}: pairs in 60-120 GeV", 0.050);
      gPad->RedrawAxis();
      continue;
    }
    TH1D *o = (TH1D*) os[i]->Rebin(rebinBy, Form("o_%d", i)); o->SetDirectory(nullptr);
    TH1D *s = (TH1D*) ss[i]->Rebin(rebinBy, Form("s_%d", i)); s->SetDirectory(nullptr);
    o->Scale(1./(rebinBy*nOS[i])); s->Scale(1./(rebinBy*nOS[i]));
    styleH(o, hexData, markFilledCircle, 1.3);
    styleH(s, okabeHex[5], markOpenSquare, 1.2);
    s->Draw("pe1 same"); o->Draw("pe1 same");
    gPad->RedrawAxis();
    if(i == 0){ legO = o; legS = s; }
    g.text(ix, iy, 0.10, lab[i], 0.066);
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextAlign(31); t.SetTextSize(0.050*g.sizeScale());
    const double xr = 1. - gPad->GetRightMargin() - 0.04, y0 = g.frameTop(iy);
    t.DrawLatex(xr, y0 - 0.09, Form("#it{N}_{OS} = %.0f", nOS[i]));
    t.DrawLatex(xr, y0 - 0.16, Form("#it{N}_{SS} = %.0f", nSS[i]));
  }
  g.titles(c, "#it{m}_{#mu#mu} (GeV)", "1/#it{N}_{OS} d#it{N}/d#it{m}_{#mu#mu} (GeV^{-1})", 0.036, 0.022, 0.025);
  g.cmsLabel(c, "Internal", "PbPb and pp, #sqrt{#it{s}_{NN}} = 5.02 TeV");
  savePdfTight(c, "../../../figures/dimuonMass/dimuonMass_grid_PF.pdf");
}
