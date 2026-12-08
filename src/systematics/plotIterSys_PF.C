// Extraction of the unfolding-iterations systematic of the inclusive jets per Z, PF
// MBcaloMatched deck chain (2026-10-21, systematics walkthrough, item B3).
//
// The systematic (inclusiveJetsPerZSys_PF.C): the measured spectrum of each system is unfolded
// with N - 1 and N + 1 iterations, N the closure optimum (MSE minimum, tilt 0.3: pp 2, 50-80% 2,
// 30-50% 4, 10-30% 6, 0-10% 11); the larger |variation / nominal - 1| is the uncertainty. Uncorrelated
// between systems (quadrature in the ratios).
//
// Figures (figures/systematics/iterations/, CMS Internal), style of the JEU / JER figures (2026-12-07):
//   iterSys_shifts_PF.pdf  (N-1)/N and (N+1)/N per system, 3x2 shared borders; shaded: 1 +- the assigned
//                          (smoothed) value from 80 GeV (_smoothSys file)
//   iterSys_RZ_PF.pdf      on R_Z per class: quadrature sum, PbPb and pp alone; shaded: assigned (smoothed)
//
// Inputs: rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root
//           (saveVariations: h_nominal_<sys>, h_var_iterations_{0,1}_<sys> = N-1, N+1)
//         the deck-chain inclusive systematics file (assigned values, reporting axis)
// Usage: root -l -b -q plotIterSys_PF.C      (from src/systematics/)
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

namespace its {
const char *fVar = "../../rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root";
const char *fSys = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
const char *fSmooth = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys.root";
const char *figDir = "../../figures/systematics/iterations";
const int N = 5;
const char *sysT[N] = {"pp", "C4", "C3", "C2", "C1"};
const char *lab[N]  = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const int   nIt[N]  = {2, 2, 4, 6, 11};   // the N derived by inclusiveJetsPerZSys_PF.C, this order
const double ptLo = 60., ptHi = 500.;

TH1D* toAxis(TH1D *h, TH1 *ref, const char *name){
  TH1D *o = (TH1D*) ref->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const int j = o->FindBin(h->GetBinCenter(i)); if(j < 1 || j > o->GetNbinsX()) continue;
    o->SetBinContent(j, o->GetBinContent(j) + h->GetBinContent(i));
  }
  return o;
}
TH1D* ratioH(TH1D *a, TH1D *b, const char *name){
  TH1D *r = (TH1D*) a->Clone(name); r->SetDirectory(nullptr);
  for(int i = 1; i <= r->GetNbinsX(); i++){ const double d = b->GetBinContent(i); r->SetBinContent(i, d > 0. ? a->GetBinContent(i)/d : 0.); r->SetBinError(i, 0.); }
  return r;
}
void styleLineH(TH1 *h, int col, int ls, int lw){ h->SetLineColor(col); h->SetLineStyle(ls); h->SetLineWidth(lw); h->SetMarkerSize(0); }
} // namespace its

void plotIterSys_PF(){
  using namespace its;
  TFile *fv = TFile::Open(fVar), *fs = TFile::Open(fSys);
  if(!fv || fv->IsZombie() || !fs || fs->IsZombie()){ printf("ERROR: input missing (run inclusiveJetsPerZSys_PF.C with saveVariations)\n"); return; }
  initPlotStyle();
  gSystem->mkdir(figDir, true);
  TH1 *axRef = (TH1*) fs->Get("h_nom_C1_incl");
  const int cLo = TColor::GetColor(okabeHex[5]), cHi = TColor::GetColor(okabeHex[6]);

  TFile *fsm = TFile::Open(fSmooth);
  if(!fsm || fsm->IsZombie()){ printf("ERROR: smoothed-systematics file missing\n"); return; }
  const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
  TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);
  auto band = [&](const char *name, bool symmetric, double scale){   // from 80 GeV: 1 +- v, or 0 to scale*v
    TH1 *sm = (TH1*) fsm->Get(name);
    if(!sm){ printf("ERROR: %s missing\n", name); return; }
    for(int b = 1; b <= sm->GetNbinsX(); b++){
      const double lo = sm->GetXaxis()->GetBinLowEdge(b), hi = sm->GetXaxis()->GetBinUpEdge(b), v = scale*sm->GetBinContent(b);
      if(lo < 80. - 1e-6 || hi > ptHi + 1e-6) continue;
      TBox *bx = new TBox(lo, symmetric ? 1. - v : 0., hi, symmetric ? 1. + v : v); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
    }
  };

  // per system: max(|N-1|, |N+1|) bin by bin, on the reporting axis
  TH1D *uBin[N];
  {
    TCanvas *c = new TCanvas("cItSh", "", 1500, 1000);
    GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
    const double yLo = 0.97, yHi = 1.03;
    TH1D *legL = nullptr, *legH = nullptr;
    printf("\n  iterations, reported bins: max |N+-1 / N - 1| bin by bin (assigned, file)\n");
    for(int p = 0; p < 6; p++){
      const int ix = p % 3, iy = p / 3;
      g.at(ix, iy)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, ix, iy, 0.060);
      if(!g.top(iy) && g.left(ix)) fr->GetYaxis()->ChangeLabel(0);   // 1.02 is clear of the seam
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      if(p == 5){
        auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
        TLegend *lg = makeLegend(g.frameLeft(ix) + 0.05, 0.64, 0.95, 0.90, padSize(26.));
        lg->AddEntry(legL, "#it{N} #minus 1", "l");
        lg->AddEntry(legH, "#it{N} + 1", "l");
        lg->AddEntry(legBand, "assigned uncertainty", "f");
        lg->Draw();
        g.text(ix, iy, 0.48, "measured spectrum unfolded with", 0.050);
        g.text(ix, iy, 0.56, "#it{N} #pm 1 iterations, over #it{N}", 0.050);
        g.text(ix, iy, 0.64, "#it{N}: closure optimum (tilt 0.3)", 0.050);
        continue;
      }
      const int i = p;
      band(Form("h_sysRel_iterations_%s_incl", sysT[i]), true, 1.);
      TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(3); one->SetLineColor(kGray+2); one->Draw();
      TH1D *n0 = (TH1D*) fv->Get(Form("h_nominal_%s", sysT[i])), *v0 = (TH1D*) fv->Get(Form("h_var_iterations_0_%s", sysT[i])), *v1 = (TH1D*) fv->Get(Form("h_var_iterations_1_%s", sysT[i]));
      if(!n0 || !v0 || !v1){ printf("ERROR: iteration variations missing for %s\n", sysT[i]); return; }
      TH1D *nA = toAxis(n0, axRef, Form("n%d", i));
      TH1D *rl = ratioH(toAxis(v0, axRef, Form("l%d", i)), nA, Form("rl%d", i)), *rh = ratioH(toAxis(v1, axRef, Form("h%d", i)), nA, Form("rh%d", i));
      styleLineH(rl, cLo, 1, 5); styleLineH(rh, cHi, 7, 5);
      rl->Draw("hist same"); rh->Draw("hist same");
      if(i == 0){ legL = rl; legH = rh; }
      uBin[i] = (TH1D*) rl->Clone(Form("ub%d", i)); uBin[i]->SetDirectory(nullptr);
      for(int b = 1; b <= uBin[i]->GetNbinsX(); b++) uBin[i]->SetBinContent(b, TMath::Max(fabs(rl->GetBinContent(b) - 1.), fabs(rh->GetBinContent(b) - 1.)));
      g.text(ix, iy, 0.10, Form("%s,  #it{N} = %d", lab[i], nIt[i]), 0.066);
      TH1 *as = (TH1*) fs->Get(i == 0 ? "h_sysRel_iterations_pp_incl" : Form("h_sysRel_iterations_%s_incl", sysT[i]));
      printf("    %-12s", lab[i]);
      for(int b = 1; b <= uBin[i]->GetNbinsX(); b++) printf("  %4.1f(%4.1f)", 100.*uBin[i]->GetBinContent(b), as ? 100.*as->GetBinContent(b) : -1.);
      printf("\n");
      gPad->RedrawAxis();
    }
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Varied / nominal", 0.036, 0.022, 0.025);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, Form("%s/iterSys_shifts_PF.pdf", figDir));
  }

  // ---- on R_Z -----------------------------------------------------------------------
  {
    TCanvas *c = new TCanvas("cItRz", "", 1800, 800);
    GridPads g = makeGridPads(c, 4, 1, 0.065, 0.012, 0.14, 0.09);
    const int cAA = TColor::GetColor(okabeHex[6]), cPP = TColor::GetColor(okabeHex[5]);   // as the JEU and JER R_Z figures
    TH1 *lH[3] = {nullptr};
    for(int p = 0; p < 4; p++){
      const int i = p + 1;
      g.at(p, 0)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, 4.); g.styleFrame(fr, p, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(p > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      TH1 *hrz = (TH1*) fs->Get(Form("h_sysRel_iterations_PbPbOverPP_%s_incl", sysT[i]));
      TH1D *as = (TH1D*) hrz->Clone(Form("as%d", p)), *a = (TH1D*) uBin[i]->Clone(Form("a%d", p)), *q = (TH1D*) uBin[0]->Clone(Form("q%d", p));
      for(TH1D *h : {as, a, q}) h->SetDirectory(nullptr);
      // the line is the bin-by-bin quadrature sum; the stored value is its mean where there is no pT trend (flattening), which enters the band
      for(int b = 1; b <= as->GetNbinsX(); b++) as->SetBinContent(b, hypot(uBin[i]->GetBinContent(b), uBin[0]->GetBinContent(b)));
      band(Form("h_sysRel_iterations_PbPbOverPP_%s_incl", sysT[i]), false, 100.);
      for(TH1D *h : {as, a, q}) h->Scale(100.);
      styleLineH(a, cAA, 1, 4); styleLineH(q, cPP, 7, 4); styleLineH(as, kBlack, 1, 5);
      for(TH1D *h : {a, q, as}) h->Draw("hist same");
      if(p == 0){ lH[0] = as; lH[1] = a; lH[2] = q; }
      g.text(p, 0, 0.08, Form("%s / pp", lab[i] + 5), 0.060);
      gPad->RedrawAxis();
    }
    auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c->GetWw(), pd->GetAbsHNDC()*c->GetWh()); };
    g.at(0, 0)->cd();
    TLegend *l0 = makeLegend(g.frameLeft(0) + 0.04, 0.64, 0.98, 0.79, padSize(g.at(0, 0), 26.));
    l0->AddEntry(lH[0], "R_{Z} (quadrature sum)", "l");
    l0->AddEntry(legBand, "assigned uncertainty", "f");
    l0->Draw();
    g.at(1, 0)->cd();
    TLegend *l1 = makeLegend(0.06, 0.64, 0.98, 0.79, padSize(g.at(1, 0), 26.));
    l1->AddEntry(lH[1], "PbPb alone", "l");
    l1->AddEntry(lH[2], "pp alone", "l");
    l1->Draw();
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Iterations (%)", 0.048, 0.020, 0.030, 0.048);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
    savePdfTight(c, Form("%s/iterSys_RZ_PF.pdf", figDir));
  }
}
