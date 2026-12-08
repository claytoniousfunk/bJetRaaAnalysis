// Centrality dependence of the PbPb b-jet ptRel TEMPLATE shape, at fixed reco
// jet-pT window.
//
// The b template is built exactly as the b-purity fit builds it
// (caloJetBPurityFit_PbPb.h): flavor creation and gluon splitting each from
// DiJet + BJet + MuJet (unit-area shapes weighted by effective entries), mixed
// at DiJet's natural bGS share fGSnat, pThat-15 or -30 scan by window. So any
// centrality dependence seen here is what the fit actually uses.
//
// Per window and class: <ptRel> over 0-5 GeV, and chi2/ndf of the shape
// against 50-80% (independent events, both errors). <ptRel> of the bFC part
// alone and fGSnat are also printed, to separate a genuine shape change from a
// change in the gluon-splitting mix. pp PYTHIA b+bGS without axis smearing
// (axisSmear0 of the pp calo template scan, natural mix) is the reference
// line in the summary.
//
// Outputs (figures/bPurity/):
//   bTemplateShape_vsCent_<coll><sel>_PbPb.pdf      shapes per window, ratio to the reference class
//   bTemplateMeanPtRel_vsCent_<coll><sel>_PbPb.pdf  <ptRel> vs jet pT per class
// <sel> is empty for the default (all four classes, reference 50-80%), else
// the tags of the classes shown, reference last (e.g. _C1C2 for 0-10 vs 10-30).
//
// Usage: root -l -b -q plotBTemplateShape_vsCent_PbPb.C
//        root -l -b -q 'plotBTemplateShape_vsCent_PbPb.C("", "01", 1)'   0-10% vs 10-30%
//        classes: indices into clsName (0 = 0-10 ... 3 = 50-80); ref: one of them
// Run from: src/plots/bPurity/

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TLine.h"
#include "TGraphErrors.h"
#include "TSystem.h"
#include "RooMsgService.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

const char *figDirBT = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity";
int refCls = 3;   // reference class of the chi2 and ratios (default 50-80%)
bool showCls[NCls] = {true, true, true, true};
const char *clsHex[NCls] = {"#D55E00", "#E69F00", "#009E73", "#0072B2"};
const int clsMark[NCls]  = {markFilledCircle, markOpenSquare, markOpenDiamond, markFilledSquare};

// <ptRel> of a 0-5 GeV histogram (fine 0.1 GeV bins) and its statistical error
void meanPtRel(TH1D *h, double &m, double &e)
{
  double S = 0., SX = 0.;
  for(int i = 1; i <= h->GetNbinsX(); i++){ S += h->GetBinContent(i); SX += h->GetBinContent(i)*h->GetBinCenter(i); }
  m = S > 0. ? SX/S : 0.;
  double v = 0.;
  for(int i = 1; i <= h->GetNbinsX(); i++) v += pow((h->GetBinCenter(i) - m)*h->GetBinError(i), 2);
  e = S > 0. ? sqrt(v)/S : 0.;
}

// the fit's b template for class c, window [lo, hi]: bFC and bGS at DiJet's
// natural share. bFCout (if given) returns the bFC shape alone.
TH1D* bTemplate(const PHFiles &p, int c, double lo, double hi, double &fGS, TH1D **bFCout = nullptr)
{
  TFile *fDJ = phFile(p, kDiJet, lo);
  TH1D *b = tplOneSample(fDJ, {"b"}, c, lo, hi, 0), *g = tplOneSample(fDJ, {"bGS"}, c, lo, hi, 0);
  double nb = b->Integral(), ng = g->Integral();
  fGS = (nb + ng) > 0. ? ng/(nb + ng) : 0.;
  delete b; delete g;
  Tpl t{};
  t.bFC = combinedShape(p, {kDiJet, kBJet, kMuJet}, {"b"},   c, lo, hi, 0);
  t.bGS = combinedShape(p, {kDiJet, kBJet, kMuJet}, {"bGS"}, c, lo, hi, 0);
  if(!t.bFC || !t.bGS) return nullptr;
  TH1D *r = bWithGS(t, fGS);
  if(bFCout) *bFCout = t.bFC; else delete t.bFC;
  delete t.bGS;
  return r;
}

// Display and chi2 binning: coarser than edge_ptRel_0to5 so the per-class
// shapes are not dominated by bin-to-bin fluctuations. Edges on the 0.1 GeV
// input bins.
const double edgeWide[] = {0.0, 0.4, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 3.6, 5.0};
const int nEdgeWide = (int)(sizeof(edgeWide)/sizeof(double)) - 1;

// display copy: wide ptRel binning, unit area, density
TH1D* displayShape(TH1D *h)
{
  TH1D *r = rebinTo(h, nEdgeWide, edgeWide, Form("disp%d", uidP++));
  r->Scale(1./r->Integral(), "width");
  return r;
}

void plotBTemplateShape_vsCent_PbPb(const char *coll = "", TString classes = "0123", int ref = 3)
{
  for(int c = 0; c < NCls; c++) showCls[c] = classes.Contains(Form("%d", c));
  if(ref < 0 || ref >= NCls || !showCls[ref]){ printf("ERROR: reference class %d is not among \"%s\"\n", ref, classes.Data()); return; }
  refCls = ref;
  TString sel = "";
  if(classes != "0123" || ref != 3){
    for(int c = 0; c < NCls; c++) if(showCls[c] && c != ref) sel += clsTag[c];
    sel = "_" + sel + clsTag[ref];
  }
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  setJetCollection(coll);
  gSystem->mkdir(figDirBT, kTRUE);
  PHFiles ph;
  if(!openPH(ph)){ printf("ERROR: cannot open the PYTHIA+HYDJET scans\n"); return; }
  const bool havePP = ppSmearPath[0] && ppSmearFile();

  double mean[NPt][NCls], meanE[NPt][NCls], meanFC[NPt][NCls], fGS[NPt][NCls], chi2[NPt][NCls]; int ndf[NPt][NCls];
  double meanPP[NPt], meanPPE[NPt];
  TH1D *disp[NPt][NCls];

  printf("\nb template (bFC + bGS at natural share), %s, 0 < ptRel < 5 GeV; chi2 vs %s\n", collLabel(), clsName[refCls]);
  printf("%-9s %-7s %15s %9s %7s %10s\n", "jet pT", "class", "<ptRel> [GeV]", "<bFC>", "fGS", "chi2/ndf");
  for(int w = 0; w < NPt; w++){
    const double lo = ptEdges[w], hi = ptEdges[w+1];
    TH1D *fine[NCls];
    for(int c = 0; c < NCls; c++){
      fine[c] = disp[w][c] = nullptr;
      if(!showCls[c]) continue;
      TH1D *bFC = nullptr;
      fine[c] = bTemplate(ph, c, lo, hi, fGS[w][c], &bFC);
      if(!fine[c]){ printf("ERROR: no b template, class %s, %.0f-%.0f GeV\n", clsName[c], lo, hi); return; }
      meanPtRel(fine[c], mean[w][c], meanE[w][c]);
      double dum; meanPtRel(bFC, meanFC[w][c], dum); delete bFC;
      disp[w][c] = displayShape(fine[c]);
    }
    for(int c = 0; c < NCls; c++){
      if(!showCls[c]) continue;
      // chi2 on the (wide) display binning; ndf = bins - 1 (both unit area)
      double s = 0.; int n = 0;
      for(int i = 1; i <= disp[w][c]->GetNbinsX(); i++){
        double e2 = pow(disp[w][c]->GetBinError(i), 2) + pow(disp[w][refCls]->GetBinError(i), 2);
        if(e2 <= 0.) continue;
        s += pow(disp[w][c]->GetBinContent(i) - disp[w][refCls]->GetBinContent(i), 2)/e2; n++;
      }
      chi2[w][c] = s; ndf[w][c] = n - 1;
      printf("%3.0f-%-5.0f %-7s %8.3f+-%.3f %9.3f %7.3f %10s\n", lo, hi, clsName[c], mean[w][c], meanE[w][c],
             meanFC[w][c], fGS[w][c], c == refCls ? "ref" : Form("%.1f/%d", chi2[w][c], ndf[w][c]));
    }
    meanPP[w] = meanPPE[w] = 0.;
    if(havePP){
      TH1D *pp = ppSmearShape({"b", "bGS"}, 0, lo, hi);
      if(pp){ meanPtRel(pp, meanPP[w], meanPPE[w]); delete pp; }
      printf("%3.0f-%-5.0f %-7s %8.3f+-%.3f\n", lo, hi, "pp", meanPP[w], meanPPE[w]);
    }
    for(int c = 0; c < NCls; c++) if(fine[c]) delete fine[c];
  }

  // ---- shapes: one column per reported window, ratio to 50-80% underneath ----
  int w0 = 0; while(ptEdges[w0] < ptReportMin - 1e-6) w0++;
  const int nW = NPt - w0;
  TCanvas *cv = new TCanvas("cvBT", "", 360*nW, 900);
  for(int j = 0; j < nW; j++){
    const int w = w0 + j;
    const double x0 = 0.02 + j*(0.97/nW), x1 = x0 + 0.97/nW;
    TPad *pu = new TPad(Form("pu%d", j), "", x0, 0.33, x1, 1.0), *pl = new TPad(Form("pl%d", j), "", x0, 0.0, x1, 0.33);
    for(TPad *p : {pu, pl}){ p->SetLeftMargin(j == 0 ? 0.22 : 0.05); p->SetRightMargin(0.02); }
    pu->SetTopMargin(0.08); pu->SetBottomMargin(0.015); pl->SetTopMargin(0.03); pl->SetBottomMargin(0.30);
    cv->cd(); pu->Draw(); pl->Draw();

    pu->cd();
    double ymax = 0.; for(int c = 0; c < NCls; c++) if(showCls[c]) ymax = TMath::Max(ymax, disp[w][c]->GetMaximum());
    TH1D *fr = (TH1D*) disp[w][refCls]->Clone(Form("fr%d", j)); fr->Reset(); fr->SetTitle("");
    fr->SetMinimum(0.); fr->SetMaximum(1.5*ymax);
    fr->GetXaxis()->SetLabelSize(0);
    fr->GetYaxis()->SetTitle(j == 0 ? "1/N dN/dp_{T}^{rel} [GeV^{-1}]" : "");
    fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetLabelSize(j == 0 ? 0.050 : 0.); fr->GetYaxis()->SetTitleOffset(1.8);
    fr->Draw("axis");
    for(int c = NCls - 1; c >= 0; c--) if(showCls[c]){ styleH(disp[w][c], clsHex[c], clsMark[c], 1.0); disp[w][c]->Draw("E1 X0 same"); }
    TLatex t; t.SetNDC(); t.SetTextFont(42);
    const double tx = j == 0 ? 0.27 : 0.10;
    t.SetTextSize(0.058); t.DrawLatex(tx, 0.85, Form("%.0f < p_{T}^{jet} < %.0f GeV", ptEdges[w], ptEdges[w+1]));
    t.SetTextSize(0.042);
    for(int c = 0, k = 0; c < NCls; c++){
      if(!showCls[c]) continue;
      t.SetTextColor(TColor::GetColor(clsHex[c]));
      t.DrawLatex(tx, 0.78 - 0.055*(k++), c == refCls ? Form("#LTp_{T}^{rel}#GT %.2f", mean[w][c])
                                               : Form("#LTp_{T}^{rel}#GT %.2f  #chi^{2} %.0f/%d", mean[w][c], chi2[w][c], ndf[w][c]));
    }
    if(j == nW - 1){
      TLegend *leg = makeLegend(0.62, 0.40, 0.97, 0.62, 0.045);
      for(int c = 0; c < NCls; c++) if(showCls[c]) leg->AddEntry(disp[w][c], clsName[c], "pe");
      leg->Draw();
    }

    pl->cd();
    TH1D *fl = (TH1D*) disp[w][refCls]->Clone(Form("fl%d", j)); fl->Reset(); fl->SetTitle("");
    fl->SetMinimum(0.5); fl->SetMaximum(1.5);
    fl->GetXaxis()->SetTitle("p_{T}^{rel} [GeV]"); int nShow = 0, other = -1; for(int c = 0; c < NCls; c++) if(showCls[c]){ nShow++; if(c != refCls) other = c; }
    fl->GetYaxis()->SetTitle(j == 0 ? (nShow == 2 ? Form("%s / %s", clsName[other], clsName[refCls]) : Form("class / %s", clsName[refCls])) : "");
    fl->GetXaxis()->SetTitleSize(0.11); fl->GetXaxis()->SetLabelSize(0.10); fl->GetXaxis()->SetTitleOffset(1.1);
    fl->GetYaxis()->SetTitleSize(0.10); fl->GetYaxis()->SetLabelSize(j == 0 ? 0.095 : 0.); fl->GetYaxis()->SetTitleOffset(1.0);
    fl->GetYaxis()->SetNdivisions(505);
    fl->Draw("axis");
    (new TLine(0., 1., 5., 1.))->Draw();
    for(int c = 0; c < NCls; c++){
      if(c == refCls || !showCls[c]) continue;
      TH1D *r = (TH1D*) disp[w][c]->Clone(Form("rat%d_%d", j, c)); r->SetDirectory(nullptr);
      r->Divide(disp[w][refCls]);   // independent events: both errors
      r->Draw("E1 X0 same");
    }
  }
  cv->cd();
  TLatex hd; hd.SetNDC(); hd.SetTextFont(42); hd.SetTextSize(0.030);
  hd.DrawLatex(0.03, 0.965, Form("PYTHIA+HYDJET b-jet template (b + g#rightarrowb#bar{b} at natural share), %s, muon-tagged", collLabel()));
  savePdfTight(cv, Form("%s/bTemplateShape_vsCent_%s%s_PbPb.pdf", figDirBT, collTag(), sel.Data()));

  // ---- <ptRel> vs jet pT ----
  TCanvas *cm = new TCanvas("cmBT", "", 800, 650);
  cm->SetLeftMargin(0.14); cm->SetRightMargin(0.04); cm->SetTopMargin(0.07);
  TH1D *fm = new TH1D("fm", "", 1, ptEdges[0], ptEdges[NPt]); fm->SetStats(0);
  double ylo = 1e9, yhi = -1e9;
  for(int w = 0; w < NPt; w++) for(int c = 0; c < NCls; c++) if(showCls[c]){ ylo = TMath::Min(ylo, mean[w][c]); yhi = TMath::Max(yhi, mean[w][c]); }
  if(havePP) for(int w = 0; w < NPt; w++){ ylo = TMath::Min(ylo, meanPP[w]); yhi = TMath::Max(yhi, meanPP[w]); }
  fm->SetMinimum(ylo - 0.15); fm->SetMaximum(yhi + 0.25);
  fm->GetXaxis()->SetTitle("reco jet p_{T} [GeV]"); fm->GetYaxis()->SetTitle("b template #LTp_{T}^{rel}#GT, 0-5 GeV [GeV]");
  fm->GetYaxis()->SetTitleOffset(1.3);
  fm->Draw("axis");
  drawUnderflowBand(fm->GetMinimum(), fm->GetMaximum(), fm->GetMinimum() + 0.05);
  TLegend *lm = makeLegend(0.50, 0.70, 0.94, 0.91, 0.036);
  if(havePP){
    TH1D *hpp = new TH1D("hpp", "", NPt, ptEdges);
    for(int w = 0; w < NPt; w++){ hpp->SetBinContent(w+1, meanPP[w]); hpp->SetBinError(w+1, meanPPE[w]); }
    styleH(hpp, "#000000", markOpenCircle, 1.0); hpp->SetLineStyle(7);
    hpp->Draw("E1 X0 same");
    lm->AddEntry(hpp, "pp PYTHIA, unsmeared axis", "pe");
  }
  for(int c = 0; c < NCls; c++){
    if(!showCls[c]) continue;
    TGraphErrors *g = new TGraphErrors();
    for(int w = 0; w < NPt; w++){
      const double x = 0.5*(ptEdges[w] + ptEdges[w+1]);   // true bin centre, no offsets
      g->SetPoint(w, x, mean[w][c]); g->SetPointError(w, 0., meanE[w][c]);
    }
    int col = TColor::GetColor(clsHex[c]);
    g->SetMarkerColor(col); g->SetLineColor(col); g->SetMarkerStyle(clsMark[c]); g->SetMarkerSize(1.2); g->SetLineWidth(2);
    g->Draw("P same");
    lm->AddEntry(g, Form("PbPb %s", clsName[c]), "pe");
  }
  lm->Draw();
  TLatex tm; tm.SetNDC(); tm.SetTextFont(42); tm.SetTextSize(0.034);
  tm.DrawLatex(0.17, 0.955, Form("PYTHIA+HYDJET b-jet template, %s", collLabel()));
  savePdfTight(cm, Form("%s/bTemplateMeanPtRel_vsCent_%s%s_PbPb.pdf", figDirBT, collTag(), sel.Data()));
}
