// ptRel binning study for the PbPb CALO-jet b purity, all four centrality
// classes: the fit refitted with the native 0.1 GeV bins merged to 0.2 and to
// 0.5 GeV, over the SAME range [0, hiFit] (hiFit = light+c 0.98 quantile,
// lightTailEdge). The last merged bin is cut short to end exactly at hiFit, and
// merged into its neighbour if narrower than half a step, so the variation is
// binning only, never fit range. The fit is a binned likelihood, so only the
// bin contents matter: merged histograms are fitted on an index axis. Purity is
// converted to 0-5 GeV with the native templates' in-range share, as
// purityFull() does; at 0.1 GeV the result equals doFit + purityFull exactly.
//
// Templates, data and configurations as plotBPurity_caloJets_PbPb.C
// (caloJetBPurityFit_PbPb.h).
//
// Outputs, figures/bPurity/caloJets_PbPb/binningSys/:
//   bPurity_vsJetPt_<config>.pdf     purity at the three binnings, 4 classes
//   relDev_vsJetPt_<config>.pdf      (variation / nominal - 1), grey = +/- stat/nominal
//   fits_C2_jetPt150-200.pdf         10-30%, 150-200 GeV fit at each binning
//   fitRangeScan_C2_jetPt150-200.pdf purity vs upper fit edge (lower edge 0), 0.1 GeV bins
// <config> = 2tpl_GSplus0p175 (nominal) and 3tpl_freeGS.
//
// Usage: root -l -b -q plotBPurity_binningSys_caloJets_PbPb.C
// Run from: src/plots/bPurity/

#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TSystem.h"
#include "TColor.h"
#include "TStyle.h"
#include "TGraphErrors.h"
#include "RooMsgService.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

const char *outDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity/caloJets_PbPb/binningSys";
const double gsShiftNominal = 0.175;

const int NBinning = 3;
const double binStep[NBinning]   = {0.1, 0.2, 0.5};
const char *binLabel[NBinning]   = {"0.1 GeV bins (nominal)", "0.2 GeV bins", "0.5 GeV bins"};
const char *binHex[NBinning]     = {"#000000", "#0072B2", "#D55E00"};
const int   binMark[NBinning]    = {markFilledCircle, markOpenSquare, markOpenDiamond};

const int NConf = 2;
const char *confKey[NConf]   = {"2tpl_GSplus0p175", "3tpl_freeGS"};
const char *confLabel[NConf] = {"2 templates, g#rightarrowb#bar{b} share + 0.175", "3 templates, g#rightarrowb#bar{b} share free"};

// detail windows: 10-30%, 150-200 GeV
const int detCls = 1; const double detLo = 150., detHi = 200.;

// groups of native 0.1 GeV bins (1-based, inclusive) for step over [0, hi]
std::vector<std::pair<int,int>> binGroups(double step, double hi)
{
  const int nIn = (int) std::lround(hi/0.1), k = (int) std::lround(step/0.1);
  std::vector<std::pair<int,int>> g;
  for(int a = 1; a <= nIn; a += k) g.push_back({a, TMath::Min(a + k - 1, nIn)});
  if(g.size() > 1 && (g.back().second - g.back().first + 1) < 0.5*k){ g[g.size()-2].second = g.back().second; g.pop_back(); }
  return g;
}

// merged copy; on the index axis [0, K] for the fit, or on the real ptRel edges
TH1D* mergeBins(TH1D *h, const std::vector<std::pair<int,int>> &g, bool realAxis)
{
  std::vector<double> e; for(auto &p : g) e.push_back(0.1*(p.first - 1)); e.push_back(0.1*g.back().second);
  TH1D *o = realAxis ? new TH1D(Form("mr%d", uidP++), "", g.size(), e.data())
                     : new TH1D(Form("mi%d", uidP++), "", g.size(), 0., g.size());
  o->SetDirectory(nullptr); o->Sumw2();
  for(size_t j = 0; j < g.size(); j++){ double err; double v = h->IntegralAndError(g[j].first, g[j].second, err); o->SetBinContent(j+1, v); o->SetBinError(j+1, err); }
  return o;
}

struct BinFit { double pur, epur, chi2; int ndf; TH1D *data, *comp[3], *total; };   // drawn on real ptRel edges

// fit on step-merged bins over [0, hi]; nB = number of b templates (first in tpl)
BinFit fitBinned(TH1D *d05, std::vector<TH1D*> tpl, int nB, double hi, double step)
{
  BinFit r{}; auto g = binGroups(step, hi);
  const int K = g.size(), N = tpl.size();
  TH1D *dm = mergeBins(d05, g, false); std::vector<TH1D*> tm; for(auto t : tpl) tm.push_back(mergeBins(t, g, false));
  RooRealVar x(Form("x%d", uidP), "", 0., K); x.setBins(K);
  RooDataHist dh(Form("dh%d", uidP), "", x, RooFit::Import(*dm));
  std::vector<RooDataHist*> th; std::vector<RooHistPdf*> tp;
  for(int i = 0; i < N; i++){
    th.push_back(new RooDataHist(Form("th%d_%d", uidP, i), "", x, RooFit::Import(*tm[i])));
    tp.push_back(new RooHistPdf(Form("tp%d_%d", uidP, i), "", x, *th.back(), 0));
  }
  RooRealVar f1(Form("f1_%d", uidP), "", 0.5, 0., 1.), f2(Form("f2_%d", uidP), "", 0.1, 0., 1.);
  RooArgList pdfs, coefs; for(auto p : tp) pdfs.add(*p);
  coefs.add(f1); if(N == 3) coefs.add(f2);
  RooAddPdf model(Form("model%d", uidP++), "", pdfs, coefs);
  model.fitTo(dh, RooFit::SumW2Error(true), RooFit::PrintLevel(-1));

  const double f[2] = {f1.getVal(), f2.getVal()}, ef[2] = {f1.getError(), f2.getError()};
  const int nIn = (int) std::lround(hi/0.1);
  const double nInD = d05->Integral(1, nIn), nAll = d05->Integral(1, 50);
  double e2 = 0.;
  for(int k = 0; k < nB; k++){
    const double sh = tpl[k]->Integral(1, nIn)/tpl[k]->Integral(1, 50);
    r.pur += f[k]*nInD/sh/nAll; e2 += pow(ef[k]*nInD/sh/nAll, 2);
  }
  r.epur = sqrt(e2);

  // components on the data's normalisation, real ptRel edges; chi2 with template stat errors
  double w[3] = {f[0], N == 3 ? f[1] : 0., 0.}; w[N-1] = 1. - f[0] - (N == 3 ? f[1] : 0.);
  r.data = mergeBins(d05, g, true);
  const double nD = r.data->Integral();
  for(int k = 0; k < N; k++){ r.comp[k] = mergeBins(tpl[k], g, true); r.comp[k]->Scale(w[k]*nD/r.comp[k]->Integral()); }
  r.total = (TH1D*) r.comp[0]->Clone(Form("tot%d", uidP++)); r.total->SetDirectory(nullptr);
  for(int k = 1; k < N; k++) r.total->Add(r.comp[k]);
  r.chi2 = 0.; r.ndf = 0;
  for(int i = 1; i <= K; i++){
    double d = r.data->GetBinContent(i), ed = r.data->GetBinError(i), m = r.total->GetBinContent(i);
    double v = (d > 0. || ed > 0.) ? ed*ed : TMath::Max(m, 0.);
    for(int k = 0; k < N; k++) v += pow(r.comp[k]->GetBinError(i), 2);
    if(v > 0.){ r.chi2 += (d - m)*(d - m)/v; r.ndf++; }
  }
  r.ndf -= (N - 1);
  for(auto p : tp) delete p;
  for(auto h : th) delete h;
  delete dm; for(auto h : tm) delete h;
  return r;
}

TH1D* bookPt(const char *name){ TH1D *h = new TH1D(name, "", NPt, ptEdges); h->SetDirectory(nullptr); return h; }

void drawDetailFits(BinFit fr[NBinning], int conf, double hiFit)
{
  TCanvas *cv = new TCanvas(Form("cFits%d", conf), "", 2000, 820);
  cv->Divide(NBinning, 1, 0.001, 0.001);
  const bool three = (conf == 1);
  for(int s = 0; s < NBinning; s++){
    cv->cd(s+1);
    TPad *pTop, *pBot; splitPads(pTop, pBot, 0.34, 0.19);
    pTop->SetName(Form("top%d", s)); pBot->SetName(Form("bot%d", s));
    TH1D *hD = divideByBinwidth((TH1D*) fr[s].data->Clone(Form("fD%d", uidP++)));
    TH1D *hT = divideByBinwidth((TH1D*) fr[s].total->Clone(Form("fT%d", uidP++)));
    TH1D *hB = divideByBinwidth((TH1D*) fr[s].comp[0]->Clone(Form("fB%d", uidP++)));
    TH1D *hG = three ? divideByBinwidth((TH1D*) fr[s].comp[1]->Clone(Form("fG%d", uidP++))) : nullptr;
    TH1D *hL = divideByBinwidth((TH1D*) fr[s].comp[three ? 2 : 1]->Clone(Form("fL%d", uidP++)));
    TH1D *hR = makeRatio(hD, hT, Form("fR%d", uidP++), RatioErr::kNumerator);
    styleH(hD, hexData, markFilledCircle, 1.0); styleH(hR, hexData, markFilledCircle, 1.0);
    styleLine(hT, "#009E73", 3); styleLine(hB, "#D55E00", 3); styleLine(hL, "#0072B2", 3);
    hB->SetLineStyle(2); hL->SetLineStyle(2);
    if(hG){ styleLine(hG, "#E69F00", 3); hG->SetLineStyle(3); }

    pTop->cd();
    double ymax = 1.75*TMath::Max(hD->GetMaximum(), hT->GetMaximum());
    TH1F *frm = pTop->DrawFrame(0., 0., 5., ymax);
    frm->GetXaxis()->SetLabelSize(0);
    frm->GetYaxis()->SetTitle("d#it{N}/d#it{p}_{T}^{rel} [GeV^{-1}]");
    frm->GetYaxis()->SetTitleSize(0.058); frm->GetYaxis()->SetTitleOffset(1.45); frm->GetYaxis()->SetLabelSize(0.048);
    hL->Draw("HIST same"); hB->Draw("HIST same"); if(hG) hG->Draw("HIST same");
    hT->Draw("HIST same"); hD->Draw("E same");
    TLine *lf = new TLine(hiFit, 0., hiFit, ymax); lf->SetLineStyle(2); lf->SetLineColor(kGray+2); lf->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
    la.DrawLatex(0.46, 0.85, binLabel[s]);
    la.SetTextSize(0.044);
    la.DrawLatex(0.46, 0.79, Form("b purity (0-5 GeV) = %.3f #pm %.3f", fr[s].pur, fr[s].epur));
    la.DrawLatex(0.46, 0.73, Form("#chi^{2}/ndf = %.1f/%d", fr[s].chi2, fr[s].ndf));
    if(s == 0){
      la.DrawLatex(0.46, 0.64, Form("PbPb %s, calo jets", clsName[detCls]));
      la.DrawLatex(0.46, 0.58, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", detLo, detHi));
      la.DrawLatex(0.46, 0.52, three ? "3 templates, g#rightarrowb#bar{b} free" : "2 templates, g#rightarrowb#bar{b} + 0.175");
    }
    if(s == NBinning-1){
      TLegend *leg = makeLegend(0.60, three ? 0.36 : 0.42, 0.95, 0.68, 0.046);
      leg->AddEntry(hD, "data", "lp"); leg->AddEntry(hT, "fit", "l");
      leg->AddEntry(hB, three ? "b, flavor creation" : "b", "l");
      if(hG) leg->AddEntry(hG, "b, gluon splitting", "l");
      leg->AddEntry(hL, "light + c", "l");
      leg->Draw();
    }
    pBot->cd();
    TH1F *fb = pBot->DrawFrame(0., 0.3, 5., 1.7);
    fb->GetXaxis()->SetTitle("#it{p}_{T}^{rel} [GeV]"); fb->GetYaxis()->SetTitle("data / fit");
    fb->GetXaxis()->SetTitleSize(0.105); fb->GetXaxis()->SetTitleOffset(1.25); fb->GetXaxis()->SetLabelSize(0.090);
    fb->GetYaxis()->SetTitleSize(0.085); fb->GetYaxis()->SetTitleOffset(0.95); fb->GetYaxis()->SetLabelSize(0.085); fb->GetYaxis()->SetNdivisions(505);
    unityLine(0., 5.)->Draw();
    hR->Draw("E same");
  }
  savePdfTight(cv, Form("%s/fits_%s_C%d_jetPt%.0f-%.0f.pdf", outDir, confKey[conf], detCls+1, detLo, detHi));
}

void plotBPurity_binningSys_caloJets_PbPb()
{
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  gSystem->mkdir(outDir, kTRUE);
  TFile *fD = TFile::Open(dataPathPbPb); PHFiles ph;
  if(!fD || fD->IsZombie() || !openPH(ph)){ printf("ERROR: cannot open inputs\n"); return; }

  TH1D *hP[NConf][NCls][NBinning];
  for(int k = 0; k < NConf; k++) for(int c = 0; c < NCls; c++) for(int s = 0; s < NBinning; s++)
    hP[k][c][s] = bookPt(Form("hP_%d_%d_%d", k, c, s));

  TH1D *dDet = nullptr; Tpl tDet{}; double hiDet = fitHi;
  for(int c = 0; c < NCls; c++){
    printf("\n=== %s ===\n", clsName[c]);
    for(int i = 0; i < NPt; i++){
      const double lo = ptEdges[i], hi = ptEdges[i+1];
      if(lo < ptReportMin - 1e-6) continue;
      TH1D *d = dataWin(fD, c, lo, hi);
      if(!d) return;
      if(!fittable(d)){ printf("%3.0f-%-4.0f not fitted (%.0f entries)\n", lo, hi, d->Integral()); continue; }
      Tpl t = buildTemplatesPbPb(ph, c, lo, hi);
      const double hiFit = lightTailEdge(t);
      TH1D *bU = bWithGS(t, TMath::Min(1., t.fGSnat + gsShiftNominal));
      const bool isDet = (c == detCls && fabs(lo - detLo) < 1e-6);
      BinFit fr[NConf][NBinning];
      for(int s = 0; s < NBinning; s++){
        fr[0][s] = fitBinned(d, {bU, t.lc}, 1, hiFit, binStep[s]);
        fr[1][s] = fitBinned(d, {t.bFC, t.bGS, t.lc}, 2, hiFit, binStep[s]);
        for(int k = 0; k < NConf; k++){ hP[k][c][s]->SetBinContent(i+1, fr[k][s].pur); hP[k][c][s]->SetBinError(i+1, fr[k][s].epur); }
      }
      printf("%3.0f-%-4.0f fit 0-%.1f | 2tpl %.3f %.3f %.3f | 3tpl %.3f %.3f %.3f\n", lo, hi, hiFit,
             fr[0][0].pur, fr[0][1].pur, fr[0][2].pur, fr[1][0].pur, fr[1][1].pur, fr[1][2].pur);
      if(isDet){
        for(int k = 0; k < NConf; k++) drawDetailFits(fr[k], k, hiFit);
        dDet = d; tDet = t; hiDet = hiFit;
      }
    }
  }

  // ---- purity and relative deviation vs jet pT, 2x2 class panels --------------
  const double xLo = ptReportMin, xHi = 300.;
  for(int k = 0; k < NConf; k++) for(int mode = 0; mode < 2; mode++){   // 0 purity, 1 relative deviation
    TCanvas *cv = new TCanvas(Form("cS%d%d", k, mode), "", 1200, 1000);
    cv->Divide(2, 2, 0.001, 0.001);
    const double yLo = mode == 0 ? 0. : (k == 0 ? -0.6 : -1.0), yHi = mode == 0 ? 1.2 : (k == 0 ? 0.6 : 1.0);
    for(int c = 0; c < NCls; c++){
      cv->cd(c+1); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
      TH1F *frm = gPad->DrawFrame(xLo, yLo, xHi, yHi);
      frm->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]");
      frm->GetYaxis()->SetTitle(mode == 0 ? "b-jet purity" : "purity / nominal #minus 1");
      frm->GetXaxis()->SetTitleSize(0.050); frm->GetYaxis()->SetTitleSize(0.050);
      frm->GetXaxis()->SetLabelSize(0.042); frm->GetYaxis()->SetLabelSize(0.042); frm->GetYaxis()->SetTitleOffset(1.35);
      TH1D *nom = hP[k][c][0];
      if(mode == 1){
        for(int i = 1; i <= NPt; i++){
          const double p = nom->GetBinContent(i);
          if(p <= 0. || nom->GetBinLowEdge(i) < xLo - 1e-6 || nom->GetBinLowEdge(i) >= xHi - 1e-6) continue;
          const double e = TMath::Min(nom->GetBinError(i)/p, yHi);
          TBox *b = new TBox(nom->GetBinLowEdge(i), -e, nom->GetXaxis()->GetBinUpEdge(i), e);
          b->SetFillColorAlpha(kGray, 0.5); b->SetLineWidth(0); b->Draw();
        }
        TLine *z = new TLine(xLo, 0., xHi, 0.); z->SetLineStyle(2); z->SetLineColor(kGray+2); z->Draw();
      }
      for(int s = (mode == 0 ? 0 : 1); s < NBinning; s++){
        TH1D *h = (TH1D*) hP[k][c][s]->Clone(Form("dr%d", uidP++)); h->SetDirectory(nullptr);
        for(int i = 1; i <= NPt; i++){
          const double p = nom->GetBinContent(i);
          if(p <= 0.){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); continue; }
          if(mode == 1){ h->SetBinContent(i, h->GetBinContent(i)/p - 1.); h->SetBinError(i, 0.); }
          else if(s > 0) h->SetBinError(i, 0.);   // stat error drawn on the nominal only
        }
        styleH(h, binHex[s], binMark[s], s == 2 ? 1.8 : 1.4);
        h->Draw(mode == 0 && s == 0 ? "E1 same" : "P same");
        if(c == 0 && s == NBinning-1){
          TLegend *leg = makeLegend(0.40, mode == 0 ? 0.66 : 0.70, 0.97, 0.86, 0.042);
          for(int q = (mode == 0 ? 0 : 1); q < NBinning; q++){
            TH1D *dummy = new TH1D(Form("lg%d", uidP++), "", 1, 0, 1); styleH(dummy, binHex[q], binMark[q], q == 2 ? 1.8 : 1.4);
            leg->AddEntry(dummy, binLabel[q], "p");
          }
          if(mode == 1){ TH1D *bx = new TH1D(Form("lg%d", uidP++), "", 1, 0, 1); bx->SetFillColorAlpha(kGray, 0.5); bx->SetLineWidth(0);
                         leg->AddEntry(bx, "#pm nominal stat / nominal", "f"); }
          leg->Draw();
        }
      }
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.20, 0.88, Form("PbPb %s, calo jets", clsName[c]));
      if(c == 1){ la.SetTextSize(0.040); la.DrawLatex(0.20, 0.82, confLabel[k]); }
    }
    savePdfTight(cv, Form("%s/%s_vsJetPt_%s.pdf", outDir, mode == 0 ? "bPurity" : "relDev", confKey[k]));
  }

  // ---- fit-range scan, detail window, native binning --------------------------
  if(dDet){
    TH1D *bNat = bWithGS(tDet, tDet.fGSnat), *bU = bWithGS(tDet, TMath::Min(1., tDet.fGSnat + gsShiftNominal));
    TGraphErrors *gU = new TGraphErrors(), *gN = new TGraphErrors(), *g3 = new TGraphErrors();
    for(double h = 1.5; h <= 5.0001; h += 0.1){
      double e; int n = gU->GetN();
      FitRes rU = doFit(dDet, {bU, tDet.lc}, 0., h);   gU->SetPoint(n, h, purityFull(rU, {bU, tDet.lc}, 1, dDet, 0., h, &e)); gU->SetPointError(n, 0., e);
      FitRes rN = doFit(dDet, {bNat, tDet.lc}, 0., h); gN->SetPoint(n, h, purityFull(rN, {bNat, tDet.lc}, 1, dDet, 0., h));
      FitRes r3 = doFit(dDet, {tDet.bFC, tDet.bGS, tDet.lc}, 0., h); g3->SetPoint(n, h, purityFull(r3, {tDet.bFC, tDet.bGS, tDet.lc}, 2, dDet, 0., h));
    }
    TCanvas *cv = new TCanvas("cScan", "", 900, 700);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.05);
    TH1F *frm = gPad->DrawFrame(1.4, 0., 5.1, 1.2);
    frm->GetXaxis()->SetTitle("upper edge of the #it{p}_{T}^{rel} fit range [GeV]");
    frm->GetYaxis()->SetTitle("b-jet purity (0-5 GeV)");
    frm->GetXaxis()->SetTitleSize(0.048); frm->GetYaxis()->SetTitleSize(0.048); frm->GetYaxis()->SetTitleOffset(1.3);
    gU->SetFillColorAlpha(TColor::GetColor("#0072B2"), 0.25); gU->SetLineColor(TColor::GetColor("#0072B2")); gU->SetLineWidth(3);
    TGraph *gUl = new TGraph(gU->GetN(), gU->GetX(), gU->GetY());
    gUl->SetLineColor(TColor::GetColor("#0072B2")); gUl->SetLineWidth(3);
    gU->Draw("3 same"); gUl->Draw("L same");
    gN->SetLineColor(TColor::GetColor("#D55E00")); gN->SetLineWidth(3); gN->SetLineStyle(2); gN->Draw("L same");
    g3->SetLineColor(TColor::GetColor("#009E73")); g3->SetLineWidth(3); g3->SetLineStyle(9); g3->Draw("L same");
    TLine *lt = new TLine(1.4, tDet.truthB, 5.1, tDet.truthB); lt->SetLineStyle(3); lt->SetLineColor(kBlack); lt->SetLineWidth(2); lt->Draw();
    TLine *lh = new TLine(hiDet, 0., hiDet, 1.2); lh->SetLineStyle(2); lh->SetLineColor(kGray+2); lh->Draw();
    TLegend *leg = makeLegend(0.42, 0.52, 0.95, 0.78, 0.034);
    leg->AddEntry(gU, "2 tpl, g#rightarrowb#bar{b} + 0.175 (nominal), stat", "lf");
    leg->AddEntry(gN, "2 tpl, natural g#rightarrowb#bar{b}", "l");
    leg->AddEntry(g3, "3 tpl, g#rightarrowb#bar{b} free", "l");
    leg->AddEntry(lt, "PYTHIA+HYDJET truth", "l");
    leg->AddEntry(lh, "nominal edge (light+c 0.98 quantile)", "l");
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040);
    la.DrawLatex(0.18, 0.89, Form("PbPb %s, %.0f < #it{p}_{T}^{jet} < %.0f GeV, calo jets", clsName[detCls], detLo, detHi));
    la.DrawLatex(0.18, 0.84, "fit range 0 to upper edge, 0.1 GeV bins");
    savePdfTight(cv, Form("%s/fitRangeScan_C%d_jetPt%.0f-%.0f.pdf", outDir, detCls+1, detLo, detHi));
  }
  printf("\nfigures written to %s\n", outDir);
}
