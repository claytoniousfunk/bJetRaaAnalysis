// Axis-smeared pp templates as a model of the PbPb (PYTHIA+HYDJET) ptRel
// templates: the calibration behind the smeared-pp light template of
// headers/functions/caloJetBPurityFit_PbPb.h.
//
// Figures (figures/bPurity/caloJets_PbPb/axisSmear/):
//   sigmaVsJetPt.pdf      fitted sigma vs jet pT, four classes
//   chi2VsSigma.pdf       shape chi2 (smeared pp vs PYTHIA+HYDJET) vs sigma for
//                         b, c and light, in four (class, window) cells; light
//                         only where PYTHIA+HYDJET has >= 150 effective entries
//   templates_<C>_jetPt<lo>-<hi>.pdf   b, c and light shapes: PYTHIA+HYDJET,
//                         pp at sigma = 0, pp at the fitted sigma
//   bPurity_lightSource.pdf  nominal purity with the PYTHIA+HYDJET light
//                         template vs the smeared-pp one, and MC truth
//
// The purity comparison reads the two outputs of plotBPurity_caloJets_PbPb.C:
// the current one (smeared-pp light) and a copy made with lightSource =
// kLightPH, passed as phLightFile.
//
// Usage: root -l -b -q 'plotAxisSmearCalibration_PbPb.C("<PH-light purity file>")'
// Run from: src/plots/bPurity/

#include "TFile.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TColor.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

const char *figDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity/caloJets_PbPb/axisSmear";
const char *curPurity = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bPurity_caloJets_PbPb.root";
const double phLightNeffMin = 150.;

TH1D* display(TH1D *h05, const char *name)
{
  TH1D *r = rebinTo(h05, nEdge_ptRel_0to5, edge_ptRel_0to5, name);
  r->Scale(1./r->Integral());
  divideByBinwidth(r);
  return r;
}

void plotAxisSmearCalibration_PbPb(TString phLightFile = "")
{
  initPlotStyle();
  gSystem->mkdir(figDir, kTRUE);
  PHFiles ph;
  if(!openPH(ph) || !ppSmearFile()){ printf("ERROR: cannot open inputs\n"); return; }
  std::vector<TObject*> keep;

  // ---- 1. sigma vs jet pT ------------------------------------------------------
  {
    TCanvas *cv = new TCanvas("cSig", "", 800, 700);
    cv->SetLeftMargin(0.14); cv->SetBottomMargin(0.13); cv->SetRightMargin(0.04); cv->SetTopMargin(0.06);
    TH1F *fr = cv->DrawFrame(ptEdges[0], 0., ptEdges[NPt], 0.095);   // headroom for header + legend
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("jet-axis smearing #sigma (#eta and #phi)");
    fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.048); fr->GetXaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetLabelSize(0.040);
    fr->GetYaxis()->SetTitleOffset(1.35);
    const char *hex[NCls] = {"#D55E00", "#E69F00", "#009E73", "#0072B2"};
    const int mk[NCls] = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
    TLegend *leg = makeLegend(0.62, 0.50, 0.94, 0.72, 0.038);
    for(int c = 0; c < NCls; c++){
      TH1D *h = new TH1D(Form("hsig%d", c), "", NPt, ptEdges); h->SetDirectory(nullptr);
      for(int i = 0; i < NPt; i++) h->SetBinContent(i+1, fitAxisSigma(ph, c, ptEdges[i], ptEdges[i+1]));
      styleH(h, hex[c], mk[c], c == 2 ? 1.6 : 1.2);
      h->Draw("P HIST same"); leg->AddEntry(h, Form("PbPb %s", clsName[c]), "p"); keep.push_back(h);
    }
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040);
    la.DrawLatex(0.18, 0.87, "PYTHIA+HYDJET vs axis-smeared PYTHIA, calo jets");
    la.SetTextSize(0.032);
    la.DrawLatex(0.18, 0.82, "#sigma from the summed b and c template-shape #chi^{2}");
    savePdfTight(cv, Form("%s/sigmaVsJetPt.pdf", figDir));
  }

  // ---- 2. chi2 vs sigma, four cells -------------------------------------------
  {
    struct Cell { int c; double lo, hi; };
    std::vector<Cell> cells = {{0, 60, 70}, {0, 100, 120}, {1, 150, 200}, {3, 80, 100}};
    TCanvas *cv = new TCanvas("cChi", "", 1200, 1000); cv->Divide(2, 2, 0.001, 0.001);
    const char *fl[3] = {"b", "c", "light"}; const char *hex[3] = {"#D55E00", "#56B4E9", "#000000"};
    const int mk[3] = {markFilledCircle, markFilledSquare, markOpenDiamond};
    for(size_t q = 0; q < cells.size(); q++){
      cv->cd(q+1); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
      const Cell &e = cells[q];
      TH1D *phS[3]; double ne;
      phS[0] = combinedShape(ph, {kDiJet, kBJet, kMuJet}, {"b"}, e.c, e.lo, e.hi, 0);
      phS[1] = combinedShape(ph, {kDiJet, kMuJet}, {"c"}, e.c, e.lo, e.hi, 0);
      phS[2] = lightShape(ph, e.c, e.lo, e.hi, 0, ne);
      TGraph *g[3]; double ymax = 0.;
      for(int f = 0; f < 3; f++){
        g[f] = new TGraph();
        if(f == 2 && ne < phLightNeffMin) continue;
        for(int k = 0; k < NAxisSmearPP; k++){
          std::vector<const char*> fls = f == 0 ? std::vector<const char*>{"b"} : f == 1 ? std::vector<const char*>{"c"} : std::vector<const char*>{"u", "d", "s", "g"};
          TH1D *p = ppSmearShape(fls, k, e.lo, e.hi);
          double x2 = shapeChi2(p, phS[f]); delete p;
          g[f]->SetPoint(g[f]->GetN(), axisSmearSigmaPP[k], x2); ymax = TMath::Max(ymax, x2);
        }
      }
      TH1F *fr = gPad->DrawFrame(0., 0., 0.105, 1.35*ymax);
      fr->GetXaxis()->SetTitle("axis smearing #sigma"); fr->GetYaxis()->SetTitle("shape #chi^{2} (15 bins)");
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050); fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042);
      fr->GetYaxis()->SetTitleOffset(1.4);
      double sfit = fitAxisSigma(ph, e.c, e.lo, e.hi);
      TLine *l = new TLine(sfit, 0., sfit, 1.35*ymax); l->SetLineStyle(2); l->SetLineColor(kGray+2); l->Draw(); keep.push_back(l);
      TLegend *leg = makeLegend(0.55, 0.62, 0.95, 0.80, 0.042);
      for(int f = 0; f < 3; f++){
        if(g[f]->GetN() == 0) continue;
        int col = TColor::GetColor(hex[f]); g[f]->SetLineColor(col); g[f]->SetMarkerColor(col); g[f]->SetMarkerStyle(mk[f]); g[f]->SetMarkerSize(1.3); g[f]->SetLineWidth(2);
        g[f]->Draw("LP same"); leg->AddEntry(g[f], fl[f], "lp"); keep.push_back(g[f]);
      }
      leg->AddEntry(l, Form("fitted #sigma = %.3f (b + c)", sfit), "l");
      leg->Draw(); keep.push_back(leg);
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.048);
      la.DrawLatex(0.20, 0.88, Form("PbPb %s, %.0f < #it{p}_{T}^{jet} < %.0f GeV", clsName[e.c], e.lo, e.hi));
      if(ne < phLightNeffMin){ la.SetTextSize(0.036); la.DrawLatex(0.20, 0.83, Form("light: PYTHIA+HYDJET has %.0f eff. entries, not compared", ne)); }
    }
    savePdfTight(cv, Form("%s/chi2VsSigma.pdf", figDir));
  }

  // ---- 3. template shapes ----------------------------------------------------------
  {
    struct Cell { int c; double lo, hi; };
    for(Cell e : std::vector<Cell>{{0, 100, 120}, {0, 150, 200}, {3, 80, 100}}){
      TCanvas *cv = new TCanvas(Form("cTpl%d%.0f", e.c, e.lo), "", 1500, 550); cv->Divide(3, 1, 0.001, 0.001);
      double sfit = fitAxisSigma(ph, e.c, e.lo, e.hi);
      // interpolated pp shapes at sfit for b and c, as for light
      auto ppAt = [&](std::vector<const char*> fls, double sg){
        int k = 0; while(k < NAxisSmearPP-2 && sg > axisSmearSigmaPP[k+1]) k++;
        double fr = (sg - axisSmearSigmaPP[k])/(axisSmearSigmaPP[k+1] - axisSmearSigmaPP[k]);
        TH1D *a = ppSmearShape(fls, k, e.lo, e.hi), *b = ppSmearShape(fls, k+1, e.lo, e.hi);
        a->Scale((1. - fr)/a->Integral()); b->Scale(fr/b->Integral()); a->Add(b); delete b; return a; };
      const char *nm[3] = {"b (flavor creation)", "c", "light (u, d, s, g)"};
      std::vector<std::vector<const char*>> fls = {{"b"}, {"c"}, {"u", "d", "s", "g"}};
      for(int f = 0; f < 3; f++){
        cv->cd(f+1); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
        double ne = 1e9; TH1D *p05;
        if(f == 0) p05 = combinedShape(ph, {kDiJet, kBJet, kMuJet}, {"b"}, e.c, e.lo, e.hi, 0);
        else if(f == 1) p05 = combinedShape(ph, {kDiJet, kMuJet}, {"c"}, e.c, e.lo, e.hi, 0);
        else p05 = lightShape(ph, e.c, e.lo, e.hi, 0, ne);
        TH1D *hP = display(p05, Form("dP%d%d", e.c, f));
        TH1D *h0 = display(ppSmearShape(fls[f], 0, e.lo, e.hi), Form("d0%d%d", e.c, f));
        TH1D *hS = display(ppAt(fls[f], sfit), Form("dS%d%d", e.c, f));
        styleH(hP, "#000000", markFilledCircle, 1.0);
        styleLine(h0, "#0072B2", 3); h0->SetLineStyle(2);
        styleLine(hS, "#D55E00", 3);
        double ymax = TMath::Max(hP->GetMaximum(), TMath::Max(h0->GetMaximum(), hS->GetMaximum()));
        TH1D *fr = (TH1D*) hP->Clone(Form("fr%d%d", e.c, f)); fr->Reset(); fr->SetTitle("");
        fr->SetMinimum(0.); fr->SetMaximum(1.5*ymax);
        fr->GetXaxis()->SetTitle("#it{p}_{T}^{rel} [GeV]"); fr->GetYaxis()->SetTitle("normalized, 1/N dN/d#it{p}_{T}^{rel} [GeV^{-1}]");
        fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050); fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042);
        fr->GetYaxis()->SetTitleOffset(1.45);
        fr->Draw("axis"); h0->Draw("HIST same"); hS->Draw("HIST same"); hP->Draw("E1 X0 same");
        TLegend *leg = makeLegend(0.45, 0.58, 0.97, 0.76, 0.042);
        leg->AddEntry(hP, ne < 1e8 ? Form("PYTHIA+HYDJET (%.0f eff.)", ne) : "PYTHIA+HYDJET", "pe");
        leg->AddEntry(h0, "PYTHIA, #sigma = 0", "l");
        leg->AddEntry(hS, Form("PYTHIA, #sigma = %.3f", sfit), "l");
        leg->Draw(); keep.push_back(leg);
        TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
        la.DrawLatex(0.19, 0.88, Form("%s, PbPb %s", nm[f], clsName[e.c]));
        la.SetTextSize(0.042); la.DrawLatex(0.19, 0.84, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", e.lo, e.hi));
        for(TObject *o : {(TObject*)hP, (TObject*)h0, (TObject*)hS, (TObject*)fr}) keep.push_back(o);
      }
      savePdfTight(cv, Form("%s/templates_%s_jetPt%.0f-%.0f.pdf", figDir, clsTag[e.c], e.lo, e.hi));
    }
  }

  // ---- 4. purity: PYTHIA+HYDJET light vs smeared-pp light ---------------------------
  if(phLightFile != ""){
    TFile *fA = TFile::Open(phLightFile), *fB = TFile::Open(curPurity);
    if(!fA || fA->IsZombie() || !fB || fB->IsZombie()){ printf("ERROR: cannot open the purity files\n"); return; }
    TCanvas *cv = new TCanvas("cPur", "", 1200, 1000); cv->Divide(2, 2, 0.001, 0.001);
    for(int c = 0; c < NCls; c++){
      cv->cd(c+1); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
      TH1F *fr = gPad->DrawFrame(ptEdges[0], 0., ptEdges[NPt], 1.0);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("b-jet purity");
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050); fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042);
      drawUnderflowBand(0., 1.0, 0.05);
      TH1D *a = nullptr, *b = nullptr, *t = nullptr;
      fA->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", clsTag[c]), a);
      fB->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", clsTag[c]), b);
      fB->GetObject(Form("h_bPurity_truth_%s", clsTag[c]), t);
      a = (TH1D*) a->Clone(); b = (TH1D*) b->Clone(); t = (TH1D*) t->Clone();
      blankUnfitted(a, a); blankUnfitted(b, b);
      for(int i = 0; i <= NPt+1; i++) t->SetBinError(i, 0.);
      styleH(a, "#0072B2", markOpenSquare, 1.3); styleH(b, "#D55E00", markFilledCircle, 1.2); styleH(t, "#000000", markOpenCircle, 1.2);
      t->Draw("P same"); a->Draw("E1 X0 same"); b->Draw("E1 X0 same");
      for(TObject *o : {(TObject*)a, (TObject*)b, (TObject*)t}) keep.push_back(o);
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.19, 0.88, Form("PbPb %s, calo jets", clsName[c]));
      if(c == 0){
        TLegend *leg = makeLegend(0.45, 0.66, 0.97, 0.84, 0.040);
        leg->AddEntry(b, "smeared-PYTHIA light", "lp");
        leg->AddEntry(a, "PYTHIA+HYDJET light", "lp");
        leg->AddEntry(t, "MC truth", "p");
        leg->Draw(); keep.push_back(leg);
      }
    }
    savePdfTight(cv, Form("%s/bPurity_lightSource.pdf", figDir));
  }
  printf("figures written to %s\n", figDir);
}
