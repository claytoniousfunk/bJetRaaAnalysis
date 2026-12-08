// Extraction of the b-purity systematics, PF, pp and the four PbPb classes (2026-10-21,
// systematics walkthrough, section C). Reads what the systematics macros stored -- every varied
// purity and the assigned relative uncertainty per source -- and shows, per source, the varied /
// nominal purity of every variation with the assigned value as a band, and the breakdown per system.
//
//   pp    systematics_{bGS,cMult,fitRange,JEUJER,tplStat}_caloJets_pp.C("PFJets") ->
//         bPuritySys_<src>_PFJets_pp.root, total in bPuritySys_total_PFJets_pp.root
//   PbPb  systematics_caloJets_PbPb.C("PFJets") -> bPuritySys_PFJets_PbPb.root (C1..C4)
// Sources: bGS (g->bb share of the b template = PYTHIA's natural share x 0.5-1.5, since 2026-10-21;
// max |dev|), cMult (charm weight in light+c x 0.8-1.2), fitRange (upper ptRel fit edge
// -/+ 0.5 GeV), JEU / JER (templates from MC jet pT shifted / smeared), lightTpl (PbPb: the axis
// smearing sigma of the smeared-pp light template +- its fit uncertainty), tplStat (template MC
// statistics, toys; no variation to draw, only its value).
//
// Figures (figures/systematics/bPurity/, CMS Internal):
//   bPuritySys_<src>_PF.pdf     varied / nominal per system, assigned band, 3x2 shared borders
//   bPuritySys_breakdown_PF.pdf every source and the total per system, 3x2
// Usage: root -l -b -q plotBPuritySys_PF.C      (from src/systematics/)
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include <functional>

namespace bps {
const char *dir = "../../rootFiles/systematics";
const char *figDir = "../../figures/systematics/bPurity";
const int N = 5;
const char *lab[N] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const int   cls[N] = {0, 4, 3, 2, 1};
const double ptLo = 80., ptHi = 300.;
struct Src {
  const char *key, *label, *ppFile, *ppAssigned, *aaAssigned;
  std::vector<const char*> ppVar, aaVar, varLab;
};
std::vector<Src> srcs = {
  {"bGS", "g #rightarrow b#bar{b} share of the b template", "bPuritySys_bGS_PFJets_pp.root", "h_sysRel_bGS", "bGS",
   {"bGSm0p500", "bGSm0p250", "bGS0p250", "bGS0p500"}, {"bGSm0p500", "bGSm0p250", "bGS0p250", "bGS0p500"},
   {"natural #times 0.50", "natural #times 0.75", "natural #times 1.25", "natural #times 1.50"}},
  {"cMult", "charm weight in the light+c template", "bPuritySys_cMult_PFJets_pp.root", "h_sysRel_cMult", "cMult",
   {"cMult0p8", "cMult0p9", "cMult1p1", "cMult1p2"}, {"cMult0.8", "cMult0.9", "cMult1.1", "cMult1.2"}, {"#times0.8", "#times0.9", "#times1.1", "#times1.2"}},
  {"fitRange", "upper edge of the #it{p}_{T}^{rel} fit range", "bPuritySys_fitRange_PFJets_pp.root", "h_sysRel_fitRange", "fitRangeHigh",
   {"fitHiDown", "fitHiUp"}, {"fitHiDown", "fitHiUp"}, {"#minus0.5 GeV", "+0.5 GeV"}},
  {"JEU", "jet energy scale of the templates", "bPuritySys_JEU_PFJets_pp.root", "h_sysRel_JEU", "JEU",
   {"JEUShiftUp", "JEUShiftDown"}, {"JEUup", "JEUdown"}, {"+JEU", "#minusJEU"}},
  {"JER", "jet energy resolution of the templates", "bPuritySys_JER_PFJets_pp.root", "h_sysRel_JER", "JER",
   {"JERSmear"}, {"JERsmear"}, {"smeared"}},
  {"lightTpl", "light template: axis smearing #sigma #pm its error (PbPb)", "", "", "lightTpl",
   {}, {"axisSigmaUp", "axisSigmaDown"}, {"#sigma + 1 s.d.", "#sigma #minus 1 s.d."}},
  {"tplStat", "template MC statistics (toys)", "bPuritySys_tplStat_PFJets_pp.root", "h_sysRel_tplStat", "tplStat",
   {}, {}, {}},
};
TH1* get(TFile *f, const char *n){ return f ? (TH1*) f->Get(n) : nullptr; }
// step graph of y(bin) over the bins inside [ptLo, ptHi] with a valid nominal
TGraph* stepGraph(TH1 *nom, std::function<double(int)> y){
  TGraph *g = new TGraph();
  for(int b = 1; b <= nom->GetNbinsX(); b++){
    const double lo = nom->GetBinLowEdge(b), hi = lo + nom->GetBinWidth(b);
    if(lo < ptLo - 1e-6 || hi > ptHi + 1e-6 || nom->GetBinContent(b) <= 0.) continue;
    g->SetPoint(g->GetN(), lo, y(b)); g->SetPoint(g->GetN(), hi, y(b));
  }
  return g;
}
} // namespace bps

void plotBPuritySys_PF(){
  using namespace bps;
  TFile *fAA = TFile::Open(Form("%s/bPuritySys_PFJets_PbPb.root", dir)), *fPT = TFile::Open(Form("%s/bPuritySys_total_PFJets_pp.root", dir));
  if(!fAA || !fPT){ printf("ERROR: purity systematics files missing\n"); return; }
  initPlotStyle();
  gSystem->mkdir(figDir, true);
  const char *vcol[6] = {"#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00", "#CC79A7"};
  const int   vls[6]  = {1, 7, 3, 1, 7, 3};

  // ---- one figure per source -------------------------------------------------------
  for(auto &S : srcs){
    TFile *fP = S.ppFile[0] ? TFile::Open(Form("%s/%s", dir, S.ppFile)) : nullptr;
    double mx = 0.;
    for(int i = 0; i < N; i++){
      const int cc = cls[i];
      TH1 *nom = cc == 0 ? get(fP ? fP : fPT, "h_bPurity_nominal") : get(fAA, Form("h_bPurity_nominal_C%d", cc));
      TH1 *as  = cc == 0 ? (fP ? get(fP, S.ppAssigned) : nullptr) : get(fAA, Form("h_sysRel_%s_C%d", S.aaAssigned, cc));
      if(!nom) continue;
      for(int b = 1; b <= nom->GetNbinsX(); b++){
        const double lo = nom->GetBinLowEdge(b), hi = lo + nom->GetBinWidth(b);
        if(lo < ptLo - 1e-6 || hi > ptHi + 1e-6 || nom->GetBinContent(b) <= 0.) continue;
        if(as) mx = TMath::Max(mx, as->GetBinContent(b));
      }
    }
    const double half = TMath::Min(0.40, TMath::Max(0.06, 1.25*mx));
    TCanvas *c = new TCanvas(Form("cBP_%s", S.key), "", 1500, 1000);
    GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
    const double yLo = 1. - half, yHi = 1. + half;
    std::vector<TObject*> legV; TObject *legB = nullptr;
    printf("\n  %s: assigned (%%) per system, 80-300 GeV windows\n", S.key);
    for(int p = 0; p < 6; p++){
      const int ix = p % 3, iy = p / 3;
      g.at(ix, iy)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, ix, iy, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      if(p == 5){
        auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
        g.text(ix, iy, 0.08, S.label, 0.046);
        g.text(ix, iy, 0.16, "varied / nominal b purity", 0.046);
        TLegend *lg = makeLegend(g.frameLeft(ix) + 0.05, 0.74 - 0.075*(legV.size() + 1), 0.95, 0.74, padSize(26.));
        if(legB) lg->AddEntry(legB, "assigned (#pm)", "f");
        for(size_t k = 0; k < legV.size(); k++) lg->AddEntry(legV[k], S.varLab[k], "l");
        lg->Draw();
        continue;
      }
      const int i = p, cc = cls[i];
      TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(3); one->SetLineColor(kGray+2); one->Draw();
      TH1 *nom = cc == 0 ? get(fP ? fP : fPT, "h_bPurity_nominal") : get(fAA, Form("h_bPurity_nominal_C%d", cc));
      TH1 *as  = cc == 0 ? (fP ? get(fP, S.ppAssigned) : nullptr) : get(fAA, Form("h_sysRel_%s_C%d", S.aaAssigned, cc));
      if(!nom){ printf("ERROR: nominal missing for %s\n", lab[i]); return; }
      // assigned band
      printf("    %-12s", lab[i]);
      if(as){
        for(int b = 1; b <= nom->GetNbinsX(); b++){
          const double lo = nom->GetBinLowEdge(b), hi = lo + nom->GetBinWidth(b), u = as->GetBinContent(b);
          if(lo < ptLo - 1e-6 || hi > ptHi + 1e-6 || nom->GetBinContent(b) <= 0.) continue;
          TBox *bx = new TBox(lo, 1. - u, hi, 1. + u); bx->SetFillColorAlpha(kGray, 0.45); bx->SetLineWidth(0); bx->Draw();
          if(!legB) legB = bx;
          printf("  %3.0f-%-3.0f %5.1f", lo, hi, 100.*u);
        }
      }
      printf("\n");
      const std::vector<const char*> &vars = cc == 0 ? S.ppVar : S.aaVar;
      for(size_t k = 0; k < vars.size(); k++){
        TH1 *v = cc == 0 ? get(fP, Form("h_bPurity_%s", vars[k])) : get(fAA, Form("h_bPurity_%s_C%d", vars[k], cc));
        if(!v) continue;
        TGraph *r = stepGraph(nom, [&](int bb){ return v->GetBinContent(bb)/nom->GetBinContent(bb); });
        r->SetLineColor(TColor::GetColor(vcol[k])); r->SetLineStyle(vls[k]); r->SetLineWidth(4);
        r->Draw("l same");
        if(legV.size() < vars.size() && (int) legV.size() == (int) k) legV.push_back(r);
      }
      g.text(ix, iy, 0.10, lab[i], 0.066);
      gPad->RedrawAxis();
    }
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Varied / nominal b purity", 0.036, 0.022, 0.025);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, Form("%s/bPuritySys_%s_PF.pdf", figDir, S.key));
  }

  // ---- breakdown per system ----------------------------------------------------------
  {
    TCanvas *c = new TCanvas("cBPbd", "", 1500, 1000);
    GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
    const char *scol[8] = {"#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00", "#CC79A7", "#F0E442", "#000000"};
    const int sls[8] = {1, 7, 1, 7, 1, 7, 3, 1};
    std::vector<TObject*> legS; std::vector<TString> legL;
    for(int p = 0; p < 6; p++){
      const int ix = p % 3, iy = p / 3;
      g.at(ix, iy)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, 36.); g.styleFrame(fr, ix, iy, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      if(p == 5){
        auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
        TLegend *lg = makeLegend(g.frameLeft(ix) + 0.05, 0.20, 0.95, 0.88, padSize(26.));
        for(size_t k = 0; k < legS.size(); k++) lg->AddEntry(legS[k], legL[k], "l");
        lg->Draw();
        continue;
      }
      const int i = p, cc = cls[i];
      int ks = 0;
      for(int k = 0; k <= (int) srcs.size(); k++){
        const bool tot = k == (int) srcs.size();
        TH1 *h = nullptr;
        if(cc == 0) h = tot ? get(fPT, "h_sysRel_total") : get(fPT, Form("h_sysRel_%s", srcs[k].key == TString("fitRange") ? "fitRangeHigh" : srcs[k].key));
        else        h = get(fAA, Form("h_sysRel_%s_C%d", tot ? "total" : srcs[k].aaAssigned, cc));
        if(!h){ ks++; continue; }
        TH1 *nomB = cc == 0 ? get(fPT, "h_bPurity_nominal") : get(fAA, Form("h_bPurity_nominal_C%d", cc));
        TGraph *r = stepGraph(nomB, [&](int bb){ return 100.*h->GetBinContent(bb); });
        r->SetLineColor(TColor::GetColor(scol[tot ? 7 : k])); r->SetLineStyle(sls[tot ? 7 : k]); r->SetLineWidth(tot ? 5 : 3);
        r->Draw("l same");
        if(p == 1 && (int) legS.size() <= k){ legS.push_back(r); legL.push_back(tot ? "total" : srcs[k].key); }
        ks++;
      }
      g.text(ix, iy, 0.10, lab[i], 0.066);
      gPad->RedrawAxis();
    }
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Relative uncertainty of the b purity (%)", 0.036, 0.022, 0.025);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, Form("%s/bPuritySys_breakdown_PF.pdf", figDir));
  }
}
