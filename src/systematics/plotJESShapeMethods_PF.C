// Jet energy scale of the b jets: the spectrum shape the shift is evaluated on (2026-11-16, user: shift a smooth
// fit of the measured spectrum instead of the measured spectrum itself, so its bin-to-bin fluctuations do not enter).
//   Figure 1 (fits): per system, the measured b-jet density (counts / GeV) with the global fourth-order log-polynomial fit of jeuShift.h,
//     and the inclusive one (the JEUdata spectrum, 5 GeV bins) with its LOCAL quadratic fits (half-width 0.3 in ln pT,
//     one per bin, drawn at the bin centres), and data / fit.
//   Figure 2 (assigned): the JES of the b jets per Z (pp and the four classes), of R_Z(b) and of the double ratio from
//     the shift of the fit: bin by bin (line) and as assigned, after the smoothing over pT (gray band, _smoothSys file).
//     (2026-12-07, user: only the curve used; the measured- and simulated-shape comparisons were dropped.)
// inputs  the 7-bin nominal b-jet systematics file and its _smoothSys version, the inclusive systematics file
// Usage, from src/systematics/:  root -l -b -q plotJESShapeMethods_PF.C
// Output: figures/systematics/JEU/bJetJESShape_fits_PF<sfx>.pdf, bJetJESShape_methods_PF<sfx>.pdf
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TF1.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TSystem.h"
#include <vector>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/functions/jeuShift.h"

void plotJESShapeMethods_PF(TString bTag = "_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch",
                            TString inclTag = "_noFlatJEU_fakeGeoOnly_pt7bins", TString ppVar = "_csvV2_2D7bins_nIterOpt",
                            TString sfx = "_7bins")
{
  initPlotStyle();
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString D = Form("%s/rootFiles/systematics/", repo);
  TFile *fB = TFile::Open(D + "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + bTag + ".root");
  TFile *fSm = TFile::Open(D + "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + bTag + "_smoothSys.root");
  TFile *fI = TFile::Open(D + "inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + inclTag + ".root");
  TFile *fS = TFile::Open(Form("%s/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp%s.root", repo, ppVar.Data()));
  if(!fB || !fSm || !fI || !fS){ printf("ERROR: an input did not open\n"); return; }
  const char *sys[5] = {"pp", "C4", "C3", "C2", "C1"}, *name[5] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const double xLo = 80., xHi = 300.;   // reported range (2026-12-07)
  const TString outDir = Form("%s/figures/systematics/JEU/", repo); gSystem->mkdir(outDir, true);
  auto get = [&](TFile *f, TString n) -> TH1D* { TH1D *h = nullptr; f->GetObject(n, h); if(!h) printf("ERROR: %s missing in %s\n", n.Data(), f->GetName()); return h; };

  // ---- figure 1: the fits
  {
    TCanvas *cv = new TCanvas("cvFits", "", 2200, 1500);
    GridPads g = makeGridPads(cv, 5, 4, 0.07, 0.012, 0.075, 0.05);
    const char *rowLab[4] = {"#it{b} jets, d#it{N}/d#it{p}_{T} (GeV^{-1})", "data / fit", "inclusive, d#it{N}/d#it{p}_{T} (GeV^{-1})", "data / fit"};
    printf("fit chi2 / ndf (b jets, order %d):\n",jeuBOrder()); printf(" system | b jets | inclusive\n");
    double c2[2][5]; int nd[2][5];
    for(int s = 0; s < 5; s++){
      TH1D *m[2];
      if(s == 0){ m[0] = (TH1D*) get(fS, "h_bJetPt")->Clone("ppMeasC"); m[0]->SetDirectory(nullptr);
        for(int j = 1; j <= m[0]->GetNbinsX(); j++){ m[0]->SetBinContent(j, m[0]->GetBinContent(j)*m[0]->GetBinWidth(j)); m[0]->SetBinError(j, m[0]->GetBinError(j)*m[0]->GetBinWidth(j)); } }
      else m[0] = get(fB, Form("h_bJEU_measNom_%s", sys[s]));
      m[1] = get(fI, Form("h_jeuDataMeas_%s", sys[s]));
      if(!m[0] || !m[1]) return;
      for(int t = 0; t < 2; t++){
        // b jets: the global log-polynomial fit (order 4); inclusive: the local quadratic (half-width 0.3 in ln pT), one per bin
        const std::vector<double> p = t == 0 ? jeuFitSpectrum(m[t]) : std::vector<double>(); const JeuFitInfo I = jeuLastFit();
        c2[t][s] = t == 0 ? I.chi2 : 0.; nd[t][s] = t == 0 ? I.ndf : 0;
        auto binFit = [&](int j){ const double a = m[t]->GetBinLowEdge(j), b = m[t]->GetBinLowEdge(j+1);
          return t == 0 ? jeuFitInt(p, a, b) : jeuFitInt(jeuLocalQuad(m[t], j, 0.3, 0.01), a, b); };
        TH1D *dens = (TH1D*) m[t]->Clone(Form("dens_%d_%d", t, s)), *rat = (TH1D*) m[t]->Clone(Form("rat_%d_%d", t, s));
        dens->SetDirectory(nullptr); rat->SetDirectory(nullptr);
        double ymin = 1e30, ymax = 0.;
        for(int j = 1; j <= dens->GetNbinsX(); j++){ const double a = dens->GetBinLowEdge(j), b = dens->GetBinLowEdge(j+1), w = b - a, c = m[t]->GetBinContent(j);
          dens->SetBinContent(j, c/w); dens->SetBinError(j, m[t]->GetBinError(j)/w);
          const double fit = c > 0. ? binFit(j) : 0.; rat->SetBinContent(j, c > 0. && fit > 0. ? c/fit : 0.); rat->SetBinError(j, c > 0. && fit > 0. ? m[t]->GetBinError(j)/fit : 0.);
          if(c > 0. && a >= 50. - 1e-6 && b <= 300. + 1e-6){ ymin = std::min(ymin, c/w); ymax = std::max(ymax, c/w); } }
        TGraph *gf = new TGraph();
        if(t == 0){ for(int k = 0; k <= 200; k++){ const double x = 50.*pow(6., k/200.); gf->SetPoint(k, x, jeuFitDens(p, x)); } }
        else { for(int j = 1; j <= m[t]->GetNbinsX(); j++){ const double x = m[t]->GetBinCenter(j); if(x < 50. || x > 300. || m[t]->GetBinContent(j) <= 0.) continue;
          gf->SetPoint(gf->GetN(), x, jeuFitDens(jeuLocalQuad(m[t], j, 0.3, 0.01), x)); } }
        // spectrum
        g.at(s, 2*t)->cd(); gPad->SetLogy(); gPad->SetLogx();
        TH1F *fr = gPad->DrawFrame(50., 0.3*ymin, 300., 4.*ymax); g.styleFrame(fr, s, 2*t, 0.075); fr->GetXaxis()->SetLabelSize(0.);
        styleLine((TH1*) gf->GetHistogram(), okabeHex[6], 4); gf->SetLineColor(TColor::GetColor(okabeHex[6])); gf->SetLineWidth(4); gf->Draw("L SAME");
        styleH(dens, "#000000", markFilledCircle, 1.6); dens->SetLineWidth(2); dens->Draw("E1 X0 SAME");
        gPad->RedrawAxis();
        if(t == 0){ TLatex nm; nm.SetNDC(); nm.SetTextFont(62); nm.SetTextSize(0.11*g.sizeScale()); nm.SetTextAlign(33); nm.DrawLatex(0.95, g.frameTop(0) - 0.05, name[s]); }   // top right: a falling spectrum leaves it empty
        // data / fit
        g.at(s, 2*t + 1)->cd(); gPad->SetLogx();
        const double rLo = t == 0 ? 0.4 : 0.7, rHi = t == 0 ? 2.3 : 1.3;   // b jets: the central 200-300 GeV points sit near 1.9
        TH1F *fr2 = gPad->DrawFrame(50., rLo, 300., rHi); g.styleFrame(fr2, s, 2*t + 1, 0.075);
        fr2->GetXaxis()->SetLabelSize(t == 1 ? 0.075 : 0.); fr2->GetXaxis()->SetMoreLogLabels(); fr2->GetXaxis()->SetNoExponent();
        TLine l; l.SetLineColor(kGray + 2); l.SetLineWidth(2); l.DrawLine(50., 1., 300., 1.);
        { TLine e; e.SetLineColor(kGray + 1); e.SetLineStyle(3); e.SetLineWidth(2); e.DrawLine(80., rLo, 80., rHi); e.DrawLine(299., rLo, 299., rHi); }   // reported range
        styleH(rat, "#000000", markFilledCircle, 1.6); rat->SetLineWidth(2); rat->Draw("E1 X0 SAME");
        TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.11*g.sizeScale()); if(t == 0) la.DrawLatex(g.frameLeft(s) + 0.06, 0.80, Form("#chi^{2}/ndf = %.0f/%d", I.chi2, I.ndf));
        gPad->RedrawAxis();
      }
      printf("  %-7s | %6.1f / %d | %6.1f / %d\n", name[s], c2[0][s], nd[0][s], c2[1][s], nd[1][s]);
    }
    g.at(0, 0)->cd();
    { TLegend *lg = makeLegend(g.frameLeft(0) + 0.05, 0.08, 0.98, 0.42, 0.105*g.sizeScale());
      TH1D *pd = new TH1D("lgD", "", 1, 0, 1); styleH(pd, "#000000", markFilledCircle, 1.6); TH1D *pf = new TH1D("lgF", "", 1, 0, 1); styleLine(pf, okabeHex[6], 4);
      lg->AddEntry(pd, "measured", "pe"); lg->AddEntry(pf, "smooth fit", "l"); lg->Draw(); }
    cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.028); t.SetTextAngle(90); t.SetTextAlign(21);
    const double ih = (1. - g.bm - g.tm)/4.; for(int r = 0; r < 4; r++) t.DrawLatex(0.022, 1. - g.tm - (r + 0.5)*ih, rowLab[r]);
    g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "", 0.032, 0.012, 0.016);
    g.cmsLabel(cv, "Internal", "measured spectra and their smooth fits,   #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.0);
    savePdfTight(cv, outDir + "bJetJESShape_fits_PF" + sfx + ".pdf");
  }

  // ---- figure 2: the JES from the shift of the fit, bin by bin and as assigned
  {
    auto toPct = [&](TH1D *h, const TString &n) -> TH1D* { TH1D *o = (TH1D*) h->Clone(n); o->SetDirectory(nullptr);
      for(int j = 0; j <= o->GetNbinsX() + 1; j++){ o->SetBinContent(j, 100.*fabs(h->GetBinContent(j))); o->SetBinError(j, 0.); } o->GetXaxis()->SetRangeUser(xLo + 1e-3, xHi - 1e-3); return o; };
    auto inRep = [&](TH1D *h, int j){ return h->GetBinLowEdge(j) >= xLo - 1e-6 && h->GetBinLowEdge(j) < xHi - 1e-6; };
    TCanvas *cv = new TCanvas("cvMeth", "", 2200, 1500);
    GridPads g = makeGridPads(cv, 5, 3, 0.07, 0.012, 0.075, 0.05);
    const char *rowLab[3] = {"JES on #it{b} jets per #it{N}_{Z} (%)", "JES on #it{R}_{Z}(#it{b}) (%)", "JES on #it{R}_{Z}(#it{b}) / #it{R}_{Z}(incl) (%)"};
    printf("\nJES (%%), bin by bin / assigned, at 85 / 105 / 175 / 250 GeV\n");
    // every row first, then ONE y range for the figure
    TH1D *H[3][5] = {{nullptr}}, *A[3][5] = {{nullptr}}; double yMax = 0.;
    for(int r = 0; r < 3; r++) for(int s = 0; s < 5; s++){
      if(r > 0 && s == 0) continue;
      const TString q = r == 0 ? Form("b_%s", sys[s]) : r == 1 ? Form("b_PbPbOverPP_%s", sys[s]) : Form("bOverIncl_PbPbOverPP_%s", sys[s]);
      TH1D *raw = get(fB, "h_sysRel_JEU_" + q), *sm = get(fSm, "h_sysRel_JEU_" + q); if(!raw || !sm) return;
      H[r][s] = toPct(raw, Form("hf_%d_%d", r, s)); A[r][s] = toPct(sm, Form("ha_%d_%d", r, s));
      for(TH1D *h : {H[r][s], A[r][s]}) for(int j = 1; j <= h->GetNbinsX(); j++) if(inRep(h, j)) yMax = std::max(yMax, h->GetBinContent(j));
      printf("  %-38s", (TString(rowLab[r]) + " " + name[s]).Data());
      for(double x : {85., 105., 175., 250.}) printf("  %5.1f / %5.1f", H[r][s]->GetBinContent(H[r][s]->FindBin(x)), A[r][s]->GetBinContent(A[r][s]->FindBin(x)));
      printf("\n");
    }
    yMax = 5.*ceil(1.35*yMax/5.);
    printf("common y range of the three rows: 0 - %g %%\n", yMax);
    // in-panel text in PIXELS (font 43 / 63): the same printed size in every pad (2026-11-17, user)
    const double k = cv->GetWw()/1800., pxText = 34.*k, pxLeg = 30.*k;
    auto hpx = [](){ return gPad->GetWh()*gPad->GetAbsHNDC(); }; auto wpx = [](){ return gPad->GetWw()*gPad->GetAbsWNDC(); };
    auto ptext = [&](double x, double y, const char *str, int font, int align, Color_t col){ TLatex t; t.SetNDC(); t.SetTextFont(font); t.SetTextSize(pxText); t.SetTextAlign(align); t.SetTextColor(col); t.DrawLatex(x, y, str); };
    const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
    for(int r = 0; r < 3; r++) for(int s = 0; s < 5; s++){
      g.at(s, r)->cd();
      // every row shares 0-yMax; styled as row 0 so that each row prints the SAME y labels (2026-12-08, user)
      TH1F *fr = gPad->DrawFrame(xLo, 0., xHi, yMax); g.styleFrame(fr, s, 0, 0.075);
      fr->GetXaxis()->SetLabelSize(r == 2 ? 0.075*g.padW(0)/g.padW(s) : 0.);
      if(r == 2 && s < 4) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);   // "300" against the next pad's "100"
      if(s == 0) fr->GetYaxis()->ChangeLabel(1, -1, 0.);   // no "0" in any row
      if(r > 0 && s == 0){   // pp is the reference of the ratios
        ptext(0.5*(g.frameLeft(0) + 1.), 0.5*(g.frameTop(r) + g.frameBottom(r)), "reference", 43, 22, kGray + 2); gPad->RedrawAxis(); continue; }
      for(int j = 1; j <= A[r][s]->GetNbinsX(); j++){ if(!inRep(A[r][s], j)) continue;
        TBox *bx = new TBox(A[r][s]->GetBinLowEdge(j), 0., A[r][s]->GetXaxis()->GetBinUpEdge(j), A[r][s]->GetBinContent(j)); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw(); }
      styleLine(H[r][s], "#000000", 5); H[r][s]->Draw("HIST SAME");
      gPad->RedrawAxis();
      if(r == 0) ptext(g.frameLeft(s) + 20./wpx(), g.frameTop(r) - 14./hpx(), name[s], 63, 13, kBlack);
      if(r == 1) ptext(g.frameLeft(s) + 20./wpx(), g.frameTop(r) - 14./hpx(), Form("%s / pp", name[s]), 63, 13, kBlack);
    }
    // legend in the pp panel of the first row
    g.at(0, 0)->cd();
    { const double top = g.frameTop(0) - (14. + 1.6*pxText)/hpx(), rowH = 1.4*pxLeg/hpx();
      TLegend *lg = makeLegend(g.frameLeft(0) + 20./wpx(), top - 2*rowH, 0.98, top); lg->SetTextFont(43); lg->SetTextSize(0.9*pxLeg); lg->SetMargin(0.16);
      TH1D *a = new TH1D("lA", "", 1, 0, 1); styleLine(a, "#000000", 5);
      TBox *bk = new TBox(0, 0, 1, 1); bk->SetFillColorAlpha(colBand, aBand); bk->SetLineWidth(0);
      lg->AddEntry(a, "bin by bin", "l"); lg->AddEntry(bk, "assigned uncertainty", "f"); lg->Draw(); }
    cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.026); t.SetTextAngle(90); t.SetTextAlign(21);
    const double ih = (1. - g.bm - g.tm)/3.; for(int r = 0; r < 3; r++) t.DrawLatex(0.022, 1. - g.tm - (r + 0.5)*ih, rowLab[r]);
    g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "", 0.032, 0.012, 0.016);
    g.cmsLabel(cv, "Internal", "jet energy scale of the #it{b} jets,   #sqrt{#it{s}_{NN}} = 5.02 TeV", 0.95);
    savePdfTight(cv, outDir + "bJetJESShape_methods_PF" + sfx + ".pdf");
  }
}
