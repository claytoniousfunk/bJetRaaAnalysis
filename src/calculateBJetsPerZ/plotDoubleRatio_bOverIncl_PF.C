// Double ratio [b jets per N_Z (PbPb) / (pp)] / [inclusive jets per N_Z (PbPb) / (pp)],
// i.e. b-jet R_Z over inclusive R_Z, one panel per coarse class. PF configuration
// "MBcaloMatched". Created 2026-10-08 for the group meeting, in the style of
// plotRZ_bVsInclusive_PF.C; draws bJetsPerZSys_PF_PbPb.C's stored result
// (h_nom_bOverIncl_PbPbOverPP_C<n>, stat. = its bin errors, boxes = total
// systematic) and recomputes nothing. Run bJetsPerZSys_PF_PbPb.C(true,"PFJets") first.
//
// dropInclFloorFake: the inclusive side's fake-jet and reco-floor sources
// (incl_fakeJets, incl_recoFloor) left out, total = sqrt(total^2 - both^2) per bin
// (quadrature), as the 2026-10-08 talk's R_Z slide. Output name gains _noInclFloorFakeSys.
//
// ratio (2026-10-08): "PbPbOverPP" (default, 2x2 panels, class / pp) or "RCP"
// (1x3 panels, class / 50-80%, h_nom_bOverIncl_RCP_C<n>); output name carries it.
//
// Layout (2026-10-09): panels sharing their borders (headers/plotting/gridPads.h),
// 2x2 for PbPbOverPP and 1x3 for RCP, CMS publication style.
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q 'plotDoubleRatio_bOverIncl_PF.C(true)'
//   root -l -b -q 'plotDoubleRatio_bOverIncl_PF.C(false,"RCP")'
// variant "reverseUnfold" (2026-10-08): the b side from
// bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold.root (reverseUnfoldSys_PF.C:
// PbPb event-weighted response, pp offline reweight, no closure-bias uncertainty);
// figures in 12_reverseUnfold/ with _reverseUnfold in the name. Default unchanged.
//   root -l -b -q 'plotDoubleRatio_bOverIncl_PF.C(true,"PbPbOverPP","reverseUnfold")'
// layout (2026-10-09, Olga): "grid" = 2x2, "row" = 1x4 side by side, peripheral
// (left) to central (right); output name gains _row. PbPbOverPP only.
//   root -l -b -q 'plotDoubleRatio_bOverIncl_PF.C(false,"PbPbOverPP","reverseUnfold","row")'

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TMath.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

const char *drPath   = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root";
const char *drOutDir = "../../figures/fullChain_PF_MBcaloMatched/08_PbPbBChain/";
const double drPtMin = 80., drPtMax = 200.;   // 2026-10-09 (user): reported at 80-200 GeV; was 300
const char *drCls[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};

// fileTag (last argument, 2026-10-21): Bayes b file AND inclusive file
// ..._JEUppCorr<fileTag>.root, e.g. the deck chain "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch"
// or its event-count-stitch version "_noFlatJEU_fakeGeoOnly_evtCountStitch_noRecoFloor_normSep_noStitch";
// figures in figures/fullChain_PF_MBcaloMatched/14_fileTag/ with the tag in the name.
void plotDoubleRatio_bOverIncl_PF(bool dropInclFloorFake = false, const char *ratio = "PbPbOverPP", const char *variant = "reverseUnfold", const char *layout = "grid", TString fileTag = ""){
  if(fileTag != "") variant = "bayes";
  // default since 2026-10-09 (user): the reverse unfolding is the nominal b unfolding; "bayes" = the Bayes file
  if(TString(variant) == "bayes") variant = "";
  const bool rcp = TString(ratio) == "RCP";
  const bool row = !rcp && TString(layout) == "row";
  const bool wide = rcp || row;   // 1 x N: text sizes are canvas-height fractions
  const int nPan = rcp ? 3 : 4;
  initPlotStyle();
  const bool rev = TString(variant) == "reverseUnfold" || TString(variant) == "genFit";   // genFit added 2026-10-09
  if(TString(variant) != "" && !rev){ printf("ERROR: variant is \"\", reverseUnfold or genFit\n"); return; }
  const TString inPathS = fileTag != "" ? "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root" : rev ? TString(Form("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%s.root", variant)) : TString(drPath); const char *inPath = inPathS.Data();
  const char *oDir; oDir = rev ? (TString(variant) == "genFit" ? "../../figures/fullChain_PF_MBcaloMatched/13_genFit/" : "../../figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/") : drOutDir;
  if(fileTag != "") oDir = "../../figures/fullChain_PF_MBcaloMatched/14_fileTag/";
  gSystem->mkdir(oDir, true);
  TFile *f = TFile::Open(inPath);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", inPath); return; }
  TCanvas *cv = rcp ? new TCanvas("cvDR", "", 1500, 560) : row ? new TCanvas("cvDR", "", 2000, 600) : new TCanvas("cvDR", "", 1000, 900);
  GridPads g = rcp ? makeGridPads(cv, 3, 1, 0.075, 0.02, 0.17, 0.11) : row ? makeGridPads(cv, 4, 1, 0.06, 0.015, 0.17, 0.11) : makeGridPads(cv, 2, 2);
  const int col = TColor::GetColor(hexCorrected);
  TH1D *legP = nullptr;
  for(int c = 1; c <= nPan; c++){
    const int ix = rcp ? c-1 : row ? 4 - c : (c-1) % 2, iy = wide ? 0 : (c-1) / 2;   // row: 50-80% left ... 0-10% right
    TString q = Form("bOverIncl_%s_C%d", ratio, c);
    TH1D *h = nullptr, *s = nullptr;
    f->GetObject("h_nom_" + q, h); f->GetObject("h_sysRel_total_" + q, s);
    if(!h || !s){ printf("ERROR: %s missing\n", q.Data()); return; }
    h = (TH1D*) h->Clone(Form("dr_%d", c)); h->SetDirectory(nullptr);
    s = (TH1D*) s->Clone(Form("drs_%d", c)); s->SetDirectory(nullptr);
    if(dropInclFloorFake){
      TH1D *fk = nullptr, *fl = nullptr;
      f->GetObject("h_sysRel_incl_fakeJets_" + q, fk); f->GetObject("h_sysRel_incl_recoFloor_" + q, fl);
      if(!fk || !fl){ printf("ERROR: inclusive fake / floor sources missing for %s\n", q.Data()); return; }
      for(int i = 1; i <= s->GetNbinsX(); i++){
        double t = s->GetBinContent(i), a = fk->GetBinContent(i), b = fl->GetBinContent(i);
        s->SetBinContent(i, sqrt(TMath::Max(0., t*t - a*a - b*b)));
      }
    }
    g.at(ix, iy)->cd();
    TH1F *fr = gPad->DrawFrame(drPtMin, 0., drPtMax, 2.4); g.styleFrame(fr, ix, iy, wide ? 0.065 : 0.055);
    TLine *one = new TLine(drPtMin, 1., drPtMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
    printf("%-7s", drCls[c-1]);
    for(int i = 1; i <= h->GetNbinsX(); i++){
      double lo = h->GetBinLowEdge(i), hi = lo + h->GetBinWidth(i), y = h->GetBinContent(i), r = s->GetBinContent(i);
      if(y <= 0. || r <= 0. || lo < drPtMin - 1e-6 || hi > drPtMax + 1e-6){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); continue; }
      TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
      printf("  %3.0f-%-3.0f %.3f +- %.3f (stat) +- %.3f (syst)", lo, hi, y, h->GetBinError(i), y*r);
    }
    printf("\n");
    styleH(h, hexData, markFilledCircle, 1.3); h->Draw("E1 X0 same");
    if(c == 1) legP = h;
    const double ts = wide ? 0.072 : 0.062, ts2 = wide ? 0.057 : 0.048;
    g.text(ix, iy, 0.10, rcp ? Form("PbPb %s / 50-80%%", drCls[c-1]) : Form("PbPb %s / pp", drCls[c-1]), ts);
    if(row){   // narrow panels: the jet definition at the data-free bottom of the leftmost panel; luminosities in the top-right label
      if(ix == 0){ g.text(ix, iy, 0.58, "anti-#it{k}_{T} #it{R} = 0.4 PF jets", ts2); g.text(ix, iy, 0.66, "|#it{#eta}^{jet}| < 1.6", ts2); }
    } else if(rcp){   // 1x3: the jet definition at the data-free bottom of the leftmost panel; luminosity in the top-right label (user, 2026-10-12)
      if(c == 1){ g.text(ix, iy, 0.55, "anti-#it{k}_{T} #it{R} = 0.4 PF jets", ts2); g.text(ix, iy, 0.63, "|#it{#eta}^{jet}| < 1.6", ts2); }
    } else {
      if(c == 1) g.text(ix, iy, 0.19, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6", ts2);
    }
    // no "stat. (+) syst." legend (user, 2026-10-12): bars and boxes are implied
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "#it{R}_{Z}^{#it{b}} / #it{R}_{Z}^{incl}", wide ? 0.062 : 0.040, rcp ? 0.050 : row ? 0.040 : 0.028, wide ? 0.035 : 0.022, wide ? 0.072 : 0.050);   // y title larger (user, 2026-10-12), moved in so the superscripts stay on the canvas
  g.cmsLabel(cv, "Internal", rcp ? "PbPb 1.72 nb^{-1} (5.02 TeV)" : "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)", wide ? 1.6 : 1.);
  savePdfTight(cv, Form("%sdoubleRatio_bOverIncl_%s_PF_MBcaloMatched_JEUppCorr%s%s%s%s.pdf", oDir, ratio, dropInclFloorFake ? "_noInclFloorFakeSys" : "", rev ? Form("_%s", variant) : "", fileTag.Data(), row ? "_row" : ""));
}
