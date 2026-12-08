// Systematics on the PbPb CALO-jet b purity, all sources and all four
// centrality classes in one pass, and their quadrature total.
//
// Nominal: 2-template fit (b vs light+c), bGS share = PYTHIA+HYDJET natural
// + 0.175, c-multiplier 1.0, fit range 0 to the light+c 0.98 quantile with the
// purity converted to 0-5 GeV (purityFull), nominal MC jet pT, light
// template widened to lightNeffMin = 200 effective entries
// (headers/functions/caloJetBPurityFit_PbPb.h). Sources -- the pp ones on the
// pp grids (src/systematics/systematics_*_caloJets_pp.C), plus one PbPb-only:
//   bGS           bGS share +0.150 .. +0.200 (calo); PFJets: natural x (1 -/+ 0.25, 0.50)   max |rel. dev.|
//   cMult         c weight in light+c x 0.8 .. 1.2             max |rel. dev.|
//   fitRangeHigh  ptRel UPPER edge -/+ 0.5 GeV (capped at 5)    max |rel. dev.|
//                 (since 2026-10-08, user; the lower-edge variation 0 .. 0.3 GeV,
//                 PF 0 vs 0.25, is no longer a source)
//   JEU           MC jet pT x (1 +/- JEU)    (templates _T2/_T3)  max(|up|,|down|)
//   JER           MC jet pT smeared          (templates _T1)      |dev.|
//   lightTpl      light template: with the smeared-pp light, the axis-smearing
//                 sigma +/- its fit uncertainty; with the PYTHIA+HYDJET light
//                 widened to N effective entries, N = 100 / 400; with the
//                 PYTHIA+HYDJET light in its own window (nominal), none -- its MC
//                 statistics are NOT covered by any source  max |rel. dev.|
//   tplStat       template MC statistics (2026-10-08, user): 200 toys with every
//                 template bin fluctuated within its MC error, refit; RMS / nominal
//                 (templateStatRel, caloJetBPurityFitCore.h). This covers the MC
//                 statistics the lightTpl note above says no source did
// The nominal upper fit edge is where light+c dies out (lightTailEdge, nominal
// templates), in pp too; fitRangeHigh moves it by -/+ 0.5 GeV (nominal edges sit
// on 0.5 GeV steps, so the variants stay on bin edges).
// Total: quadrature sum. NOT included yet: the fake-ptRel subtraction
// (doFakePtRelSub is off until its input exists) and its uncertainty, whose
// definition is still open.
//
// CAVEATS. JEU and JER use the PF-jet uncertainty / resolution parametrisation
// for calo jets, as in pp. In sparse windows (PbPb peripheral above ~150 GeV,
// tens of data jets) a variation can move the fit across a boundary, so the
// systematic there partly measures fit instability, not the source.
//
// Output: rootFiles/systematics/bPuritySys_caloJets_PbPb.root, per class C1..C4
// (0-10, 10-30, 30-50, 50-80%):
//   h_bPurity_nominal_<C>            nominal purity, fit (stat) error
//   h_sysRel_<source>_<C>            relative systematic per source
//   h_sysRel_total_<C>, h_sysAbs_total_<C>, h_bPurity_sysAbs_<C>
//   h_bPurity_<source>_<variation>_<C>   every varied purity, for reference
// and figures/systematics/caloJets_PbPb/{breakdown,bPurity}.pdf
//
// Usage: root -l -b -q systematics_caloJets_PbPb.C
// cent "ATLAS" (2026-10-15): the ATLAS classes C1..C4 = 0-20 / 20-50 / 50-80 / 0-80%
// (caloJetBPurityFit_PbPb.h kCentATLAS: data exact, nominal-class PFJets templates
// mixed from the overlapping nominal classes, coarseCent.h); output and figures
// carry _ATLASCent. root -l -b -q 'systematics_caloJets_PbPb.C("PFJets","ATLAS")'
// Run from: src/systematics/

#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TSystem.h"
#include "TColor.h"
#include "TStyle.h"
#include "RooMsgService.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/caloJetBPurityFit_PbPb.h"

double gsNominal = 0.175;   // bGSShiftNominal() (0 for PFJets), set in the macro
// bGS variations. Calo: ABSOLUTE shifts of the share around the nominal. PFJets (2026-10-21, user):
// RELATIVE, share = natural x (1 + v), v = -50 .. +50% (the 0.12-0.36 natural share made the old
// +-0.025 absolute only 7-20% of it); gsRelative switches fit2 to the multiplicative form.
std::vector<double> gsRel = {-0.025, -0.020, -0.010, 0.010, 0.020, 0.025};
const std::vector<double> gsRelPF = {-0.50, -0.25, 0.25, 0.50};
std::vector<double> gsShifts   = {0.150, 0.155, 0.165, 0.185, 0.195, 0.200};
bool gsRelative = false;
const std::vector<double> cMults     = {0.8, 0.9, 1.1, 1.2};
const std::vector<double> fitHiShifts = {-0.5, +0.5};   // upper-edge variation, GeV
const std::vector<double> lightNeffs = {100., 400.};

const char *outRoot = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bPuritySys_caloJets_PbPb.root";
const char *figDir  = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/systematics/caloJets_PbPb";

const int NSrc = 7;
const char *srcKey[NSrc]   = {"bGS", "cMult", "fitRangeHigh", "JEU", "JER", "lightTpl", "tplStat"};
const char *srcLabel[NSrc] = {"g#rightarrowb#bar{b} share", "c fraction", "fit range, upper edge (#pm0.5 GeV)",
                              "jet energy scale", "jet energy resolution", "light template (axis #sigma)", "template MC statistics"};
const char *srcHex[NSrc]   = {"#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7", "#999999", "#0072B2"};
const int   srcStyle[NSrc] = {1, 2, 1, 2, 1, 7, 9};

TH1D* bookPt(const char *name, const char *title){ TH1D *h = new TH1D(name, title, NPt, ptEdges); h->SetDirectory(nullptr); return h; }

// nominal-model purity (over 0-5 GeV, purityFull) at the given bGS shift and fit range
double fit2(TH1D *d05, const Tpl &t, double gsShift, double lo, double hi, double *err = nullptr)
{
  TH1D *b = bWithGS(t, TMath::Min(1., gsRelative ? t.fGSnat*(1. + gsShift) : t.fGSnat + gsShift));
  double p = purityNominal(d05, b, t, lo, hi, err);   // b / light+c, or b / c / light (fitCLSeparate)
  p *= fakeKeepFrac(); if(err) *err *= fakeKeepFrac();   // b / all tagged jets (fake-ptRel subtraction, dataWin)
  delete b;
  return p;
}

// coll: jet collection (jetCollectionInputs.h; "" = BJET_JETCOLL env or caloJets);
// outputs carry collTag() in place of caloJets
void systematics_caloJets_PbPb(const char *coll = "", TString cent = "")
{
  initPlotStyle();
  setJetCollection(coll);
  gsNominal = bGSShiftNominal();
  gsRelative = bGSRelative();   // false in the purity variant (absolute +0.175, calo-style scan)
  if(gsRelative) gsRel = gsRelPF;
  gsShifts.assign(gsRel.size(), 0.);
  for(size_t k = 0; k < gsRel.size(); k++) gsShifts[k] = gsNominal + gsRel[k];
  static const TString outRoot0 = outRoot, figDir0 = figDir;
  static TString outRootC, figDirC;
  outRootC = outRoot0; outRootC.ReplaceAll("caloJets", collTag()); outRootC.ReplaceAll(".root", TString(purVar()) + ".root"); outRoot = outRootC.Data();
  figDirC  = figDir0;  figDirC.ReplaceAll("caloJets", collTag()); figDirC += purVar();  figDir  = figDirC.Data();
  if(cent != "" && cent != "ATLAS"){ printf("ERROR: cent is \"\" or ATLAS\n"); return; }
  if(cent == "ATLAS"){ outRootC.ReplaceAll(".root", "_ATLASCent.root"); outRoot = outRootC.Data(); figDirC += "_ATLASCent"; figDir = figDirC.Data(); }
  RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  gSystem->mkdir(gSystem->DirName(outRoot), kTRUE); gSystem->mkdir(figDir, kTRUE);

  TFile *fD = TFile::Open(dataPathPbPb);
  PHFiles ph;
  if(!fD || fD->IsZombie() || !openPH(ph)){ printf("ERROR: cannot open inputs\n"); return; }
  if(cent == "ATLAS"){ if(!setCoarseSchemeATLAS(fD)) return; setCentScheme(kCentATLAS); if(!tplMixATLAS) return; }

  TH1D *hNom[NCls], *hSys[NCls][NSrc], *hTot[NCls], *hTotAbs[NCls], *hPsys[NCls];
  std::vector<TH1D*> hVar;   // every varied purity, written for reference
  const char *pt = ";#it{p}_{T}^{jet} [GeV]";

  for(int c = 0; c < NCls; c++){
    hNom[c] = bookPt(Form("h_bPurity_nominal_%s", clsTag[c]), Form("b purity, nominal, %s%s;b purity", clsName[c], pt));
    for(int s = 0; s < NSrc; s++)
      hSys[c][s] = bookPt(Form("h_sysRel_%s_%s", srcKey[s], clsTag[c]), Form("%s systematic, %s%s;relative uncertainty", srcKey[s], clsName[c], pt));
    hTot[c]    = bookPt(Form("h_sysRel_total_%s", clsTag[c]), Form("total systematic (quadrature), %s%s;relative uncertainty", clsName[c], pt));
    hTotAbs[c] = bookPt(Form("h_sysAbs_total_%s", clsTag[c]), Form("total systematic (absolute), %s%s;absolute uncertainty", clsName[c], pt));
    hPsys[c]   = bookPt(Form("h_bPurity_sysAbs_%s", clsTag[c]), Form("b purity, error = total systematic, %s%s;b purity", clsName[c], pt));

    // varied-purity holders, one per variation
    auto bookVar = [&](const char *key){ TH1D *h = bookPt(Form("h_bPurity_%s_%s", key, clsTag[c]), Form("b purity, %s, %s%s;b purity", key, clsName[c], pt)); hVar.push_back(h); return h; };
    std::vector<TH1D*> vGS, vC, vLo, vLt;
    for(double g : gsShifts)   vGS.push_back(bookVar(Form("bGS%s", bGSTag(g).Data())));
    for(double m : cMults)     vC .push_back(bookVar(Form("cMult%.1f", m)));
    for(double h : fitHiShifts) vLo.push_back(bookVar(h < 0. ? "fitHiDown" : "fitHiUp"));
    if(lightSource == kLightSmearedPP){ vLt.push_back(bookVar("axisSigmaDown")); vLt.push_back(bookVar("axisSigmaUp")); }
    else if(lightNeffMinNominal > 0.) for(double n : lightNeffs) vLt.push_back(bookVar(Form("lightNeff%.0f", n)));
    TH1D *vJEUu = bookVar("JEUup"), *vJEUd = bookVar("JEUdown"), *vJER = bookVar("JERsmear");

    printf("\n=== %s ===\n%-9s %8s | %7s %7s %7s %7s %7s %7s %7s | %7s\n", clsName[c], "jet pT", "nominal",
           "bGS", "cMult", "fitHi", "JEU", "JER", "lightTpl", "tplStat", "TOTAL");
    for(int i = 0; i < NPt; i++){
      double lo = ptEdges[i], hi = ptEdges[i+1];
      TH1D *d05 = dataWin(fD, c, lo, hi);
      if(!d05) return;
      if(!fittable(d05)){ printf("%3.0f-%-5.0f not fitted: %.0f data entries\n", lo, hi, d05->Integral()); delete d05; continue; }

      Tpl t0 = buildTemplatesPbPb(ph, c, lo, hi);
      // upper fit edge where light+c dies out (nominal templates), kept fixed for
      // every source
      const double hiN = lightTailEdge(t0);
      double eNom, nom = fit2(d05, t0, gsNominal, fitLo, hiN, &eNom);
      hNom[c]->SetBinContent(i+1, nom); hNom[c]->SetBinError(i+1, eNom);
      if(nom <= 0.){ delete d05; continue; }
      double dev[NSrc] = {0};
      auto upd = [&](int s, TH1D *store, double v){ store->SetBinContent(i+1, v); dev[s] = TMath::Max(dev[s], fabs(v - nom)/nom); };

      for(size_t k = 0; k < gsShifts.size(); k++) upd(0, vGS[k], fit2(d05, t0, gsShifts[k], fitLo, hiN));
      for(size_t k = 0; k < cMults.size(); k++){ Tpl t = buildTemplatesPbPb(ph, c, lo, hi, cMults[k]); upd(1, vC[k], fit2(d05, t, gsNominal, fitLo, hiN)); }
      for(size_t k = 0; k < fitHiShifts.size(); k++) upd(2, vLo[k], fit2(d05, t0, gsNominal, fitLo, TMath::Min(fitHi, hiN + fitHiShifts[k])));
      { Tpl tu = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 2), td = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 3);
        upd(3, vJEUu, fit2(d05, tu, gsNominal, fitLo, hiN)); upd(3, vJEUd, fit2(d05, td, gsNominal, fitLo, hiN)); }
      { Tpl tr = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 1); upd(4, vJER, fit2(d05, tr, gsNominal, fitLo, hiN)); }
      if(lightSource == kLightSmearedPP){
        double es; lightSigmaFor(ph, c, lo, hi, es);   // b + c fit error, or the closure toy RMS (lightSigStar)
        const double sh[2] = {-es, +es};
        for(int k = 0; k < 2; k++){ Tpl t = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 0, lightNeffMinNominal, nullptr, nullptr, sh[k]); upd(5, vLt[k], fit2(d05, t, gsNominal, fitLo, hiN)); }
      } else if(lightNeffMinNominal > 0.)
        for(size_t k = 0; k < lightNeffs.size(); k++){ Tpl t = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 0, lightNeffs[k]); upd(5, vLt[k], fit2(d05, t, gsNominal, fitLo, hiN)); }
      // PH light in its own window (no widening): no light-template source
      dev[6] = templateStatRel(d05, t0, gsNominal, fitLo, hiN, tplStatSeed(c, lo));

      double q = 0.; for(int s = 0; s < NSrc; s++){ hSys[c][s]->SetBinContent(i+1, dev[s]); q += dev[s]*dev[s]; }
      double tot = sqrt(q);
      hTot[c]->SetBinContent(i+1, tot); hTotAbs[c]->SetBinContent(i+1, tot*nom);
      hPsys[c]->SetBinContent(i+1, nom); hPsys[c]->SetBinError(i+1, tot*nom);
      printf("%3.0f-%-5.0f %8.3f |", lo, hi, nom);
      for(int s = 0; s < NSrc; s++) printf(" %6.1f%%", 100*dev[s]);
      printf(" | %6.1f%%  (stat %.1f%%)%s\n", 100*tot, 100*eNom/nom, lo < ptReportMin - 1e-6 ? "  (underflow)" : "");
      delete d05;
    }
  }

  TFile *fo = TFile::Open(outRoot, "recreate");
  for(int c = 0; c < NCls; c++){
    hNom[c]->Write(); for(int s = 0; s < NSrc; s++) hSys[c][s]->Write();
    hTot[c]->Write(); hTotAbs[c]->Write(); hPsys[c]->Write();
  }
  for(TH1D *h : hVar) h->Write();
  TNamed info("info", Form("PbPb calo jets, 2-template ptRel fit %.0f GeV to the light+c 0.98 quantile (purity over 0-%.0f GeV), bGS share + %.3f, per class (C1..C4 = 0-10, "
                            "10-30, 30-50, 50-80%%). Sources bGS, cMult, fitRangeHigh (upper edge -/+ 0.5 GeV), JEU, JER (PF parametrisation), "
                            "lightTpl (smeared-pp light: axis sigma +/- its fit uncertainty; PH light: window 100/400 vs 200 eff. entries), tplStat (template MC statistics, toys); total in quadrature. Lower fit edge fixed at 0. NO fake-ptRel "
                            "subtraction or its uncertainty. data: %s", fitLo, fitHi, gsNominal, gSystem->BaseName(dataPathPbPb)));
  info.Write(); fo->Close();
  printf("\nwritten %s\n", outRoot);

  // ---- figures: 2x2 class panels ----------------------------------------------
  std::vector<TObject*> keep;
  auto frame = [&](int c, double ymax, const char *ytitle){
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
    TH1F *fr = gPad->DrawFrame(ptEdges[0], 0., ptEdges[NPt], ymax);
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle(ytitle);
    fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
    fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetTitleOffset(1.3);
    drawUnderflowBand(0., ymax, 0.05*ymax);
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
    la.DrawLatex(0.19, 0.88, Form("PbPb %s, %s", clsName[c], collLabel()));
  };

  // breakdown: relative uncertainty per source, % ; y range from the reported bins
  {
    TCanvas *cv = new TCanvas("cBrk", "", 1200, 1000); cv->Divide(2, 2, 0.001, 0.001);
    for(int c = 0; c < NCls; c++){
      cv->cd(c+1);
      double m = 0.;
      for(int i = 1; i <= NPt; i++) if(hNom[c]->GetBinContent(i) > 0.) m = TMath::Max(m, 100*hTot[c]->GetBinContent(i));
      double ymax = TMath::Min(1.7*m, 120.);   // a boundary-hitting sparse window can reach 100%
      frame(c, ymax, "relative systematic uncertainty [%]");
      TH1D *lt = (TH1D*) hTot[c]->Clone(); lt->Scale(100.); styleLine(lt, "#000000", 3);
      for(int i = 0; i <= NPt+1; i++) lt->SetBinError(i, 0.);
      blankUnfitted(lt, hNom[c]);
      lt->Draw("HIST same"); keep.push_back(lt);
      TLegend *leg = (c == 0) ? makeLegend(0.42, 0.50, 0.97, 0.85, 0.036) : nullptr;
      if(leg) leg->AddEntry(lt, "total", "l");
      for(int s = 0; s < NSrc; s++){
        TH1D *l = (TH1D*) hSys[c][s]->Clone(); l->Scale(100.); styleLine(l, srcHex[s], 2); l->SetLineStyle(srcStyle[s]);
        for(int i = 0; i <= NPt+1; i++) l->SetBinError(i, 0.);
        blankUnfitted(l, hNom[c]);
        l->Draw("HIST same"); keep.push_back(l);
        if(leg) leg->AddEntry(l, srcLabel[s], "l");
      }
      if(leg){ leg->Draw(); keep.push_back(leg); }
    }
    savePdfTight(cv, Form("%s/breakdown.pdf", figDir));
  }
  // purity with stat error and total systematic box
  {
    TCanvas *cv = new TCanvas("cPur", "", 1200, 1000); cv->Divide(2, 2, 0.001, 0.001);
    int colB = TColor::GetColor("#D55E00");
    for(int c = 0; c < NCls; c++){
      cv->cd(c+1);
      frame(c, 1.0, "b-jet purity");
      for(int i = 1; i <= NPt; i++){
        double v = hNom[c]->GetBinContent(i); if(v <= 0.) continue;
        double e = hTotAbs[c]->GetBinContent(i);
        TBox *b = new TBox(ptEdges[i-1], TMath::Max(0., v - e), ptEdges[i], TMath::Min(1., v + e));
        b->SetFillColorAlpha(colB, 0.30); b->SetLineColor(colB); b->Draw("l"); b->Draw(); keep.push_back(b);
      }
      TH1D *p = (TH1D*) hNom[c]->Clone(); blankUnfitted(p, hNom[c]);
      styleH(p, "#000000", markFilledCircle, 1.2); p->Draw("E1 X0 same"); keep.push_back(p);
      if(c == 0){
        TLegend *leg = makeLegend(0.42, 0.70, 0.97, 0.84, 0.040);
        TH1D *bx = (TH1D*) p->Clone(); bx->SetFillColorAlpha(colB, 0.30); bx->SetLineColor(colB);
        leg->AddEntry(p, "nominal (stat.)", "pe"); leg->AddEntry(bx, "total syst. (no fake-#it{p}_{T}^{rel} sub.)", "f");
        leg->Draw(); keep.push_back(leg); keep.push_back(bx);
      }
    }
    savePdfTight(cv, Form("%s/bPurity.pdf", figDir));
  }
  printf("figures written to %s\n", figDir);
}
