// R_Z = (jets per N_Z in PbPb) / (jets per N_Z in pp), b jets and inclusive jets
// overlaid in one panel per coarse class. PF configuration "MBcaloMatched":
// plain PF everywhere, the calo match only on the PbPb MinBias inclusive leg.
// Created 2026-10-08 for the group meeting; draws the same points and boxes as
//   bJetsPerZ_PF_PbPbOverPP_withSys_JEUppCorr.pdf          (bJetsPerZSys_PF_PbPb.C)
//   inclJetsPerZ_PF_MBcaloMatched_PbPbOverPP_withSys_...    (inclusiveJetsPerZSys_PF.C)
// and recomputes nothing. Run both of those first.
//
// inputs   rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root
//            h_nom_b_PbPbOverPP_C<n>, h_sysRel_total_b_PbPbOverPP_C<n>
//          rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root
//            h_nom_PbPbOverPP_C<n>_incl, h_sysRel_total_PbPbOverPP_C<n>_incl
// A bin is drawn when its total systematic is filled (the source macros leave
// unreported bins at 0) and it lies in [ptMin, ptMax). Stat. bars are the
// histograms' errors; boxes are the total systematic, JEU pp-PbPb correlated.
// Neither side carries the PbPb mu12 trigger-efficiency correction.
//
// dropFloorFake (2026-10-08): inclusive boxes without the recoFloor and fakeJets
// sources, total = sqrt(total^2 - floor^2 - fakes^2) per bin (the sources add in
// quadrature); output name gains _noFloorFakeSys. The b boxes are unchanged.
//
// Layout (2026-10-09): 2x2 panels sharing their borders (headers/plotting/gridPads.h),
// CMS publication style.
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q plotRZ_bVsInclusive_PF.C
//   root -l -b -q 'plotRZ_bVsInclusive_PF.C(true)'   // inclusive without floor + fake sys
// variant "reverseUnfold" (2026-10-08): the b side from
// bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold.root (reverseUnfoldSys_PF.C:
// PbPb event-weighted response, pp offline reweight, no closure-bias uncertainty);
// figures in 12_reverseUnfold/ with _reverseUnfold in the name. Default unchanged.
//   root -l -b -q 'plotRZ_bVsInclusive_PF.C(false,"reverseUnfold")'
// layout (2026-10-09, Olga): "grid" = 2x2, "row" = 1x4 side by side, peripheral
// (left) to central (right); output name gains _row.
//   root -l -b -q 'plotRZ_bVsInclusive_PF.C(false,"reverseUnfold","row")'

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TMath.h"
#include "TSystem.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

const char *bPath    = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root";
const char *inclPath = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root";
const char *outDir   = "../../figures/fullChain_PF_MBcaloMatched/08_PbPbBChain/";
const double ptMin = 80., ptMax = 200.;   // 2026-10-09 (user): results reported at 80-200 GeV (b unfolding with under/overflow bins); was 300
const char *clsLabel[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
const char *hexB = "#D55E00", *hexIncl = "#0072B2";

// fileTag (last argument, 2026-10-21): Bayes b file AND inclusive file
// ..._JEUppCorr<fileTag>.root, e.g. the deck chain "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch"
// or its event-count-stitch version "_noFlatJEU_fakeGeoOnly_evtCountStitch_noRecoFloor_normSep_noStitch";
// figures in figures/fullChain_PF_MBcaloMatched/14_fileTag/ with the tag in the name.
// inclTag / inclAx / inclLab (2026-11-17, user: "overlay this fine binned, prescale-joined RZ with
// the RZb (in its 7 bin configuration)"): the inclusive side from another file
// inclJetsPerZSys_..._JEUppCorr<inclTag>.root and its axis inclAx ("incl", or "fine" for the
// BJET_INCL_FINEAXIS=1 files), legend label inclLab; the output name gains _incl<inclTag>_<inclAx>.
// Defaults reproduce the earlier behavior. E.g. the 7-bin b nominal against the fine-binned
// prescale stitch:
//   plotRZ_bVsInclusive_PF.C(false,"bayes","row","_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch",
//     "_fineAxis_noFlatJEU_fakeGeoOnly_prescaleStitch_noRecoFloor_normSep_noStitch","fine","inclusive jets, prescale-joined")
void plotRZ_bVsInclusive_PF(bool dropFloorFake = false, const char *variant = "reverseUnfold", const char *layout = "grid", TString fileTag = "",
                            TString inclTag = "", TString inclAx = "incl", TString inclLab = "inclusive jets"){
  if(fileTag != "") variant = "bayes";
  const bool row = TString(layout) == "row";
  // default since 2026-10-09 (user): the reverse unfolding is the nominal b unfolding; "bayes" = the Bayes file
  if(TString(variant) == "bayes") variant = "";
  initPlotStyle();
  const bool rev = TString(variant) == "reverseUnfold" || TString(variant) == "genFit";   // genFit added 2026-10-09
  if(TString(variant) != "" && !rev){ printf("ERROR: variant is \"\", reverseUnfold or genFit\n"); return; }
  const TString bInS = fileTag != "" ? "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root" : rev ? TString(Form("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%s.root", variant)) : TString(bPath); const char *bIn = bInS.Data();
  const TString inS = inclTag != "" ? "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + inclTag + ".root"
                    : fileTag != "" ? "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root" : TString(inclPath);
  const char *oDir; oDir = rev ? (TString(variant) == "genFit" ? "../../figures/fullChain_PF_MBcaloMatched/13_genFit/" : "../../figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/") : outDir;
  if(fileTag != "") oDir = "../../figures/fullChain_PF_MBcaloMatched/14_fileTag/";
  gSystem->mkdir(oDir, true);
  TFile *fb = TFile::Open(bIn), *fi = TFile::Open(inS);
  if(!fb || fb->IsZombie() || !fi || fi->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  TCanvas *cv = row ? new TCanvas("cvRZ", "", 2000, 600) : new TCanvas("cvRZ", "", 1000, 900);
  GridPads g = row ? makeGridPads(cv, 4, 1, 0.06, 0.015, 0.17, 0.11) : makeGridPads(cv, 2, 2);
  const double ts = row ? 0.072 : 0.062, ts2 = row ? 0.058 : 0.048, lab = row ? 0.065 : 0.055;
  TH1D *legB = nullptr, *legI = nullptr;
  for(int c = 1; c <= 4; c++){
    const int ix = row ? 4 - c : (c-1) % 2, iy = row ? 0 : (c-1) / 2;   // row: 50-80% left ... 0-10% right
    TH1D *hB = nullptr, *sB = nullptr, *hI = nullptr, *sI = nullptr;
    fb->GetObject(Form("h_nom_b_PbPbOverPP_C%d", c), hB);       fb->GetObject(Form("h_sysRel_total_b_PbPbOverPP_C%d", c), sB);
    fi->GetObject(Form("h_nom_PbPbOverPP_C%d_%s", c, inclAx.Data()), hI);    fi->GetObject(Form("h_sysRel_total_PbPbOverPP_C%d_%s", c, inclAx.Data()), sI);
    if(!hB || !sB || !hI || !sI){ printf("ERROR: C%d histograms missing\n", c); return; }
    if(dropFloorFake){
      TH1D *fl = nullptr, *fk = nullptr;
      fi->GetObject(Form("h_sysRel_recoFloor_PbPbOverPP_C%d_%s", c, inclAx.Data()), fl); fi->GetObject(Form("h_sysRel_fakeJets_PbPbOverPP_C%d_%s", c, inclAx.Data()), fk);
      if(!fl || !fk){ printf("ERROR: C%d floor / fake sources missing\n", c); return; }
      sI = (TH1D*) sI->Clone(Form("sIred_%d", c)); sI->SetDirectory(nullptr);
      for(int i = 1; i <= sI->GetNbinsX(); i++){
        double t = sI->GetBinContent(i), a = fl->GetBinContent(i), b = fk->GetBinContent(i);
        sI->SetBinContent(i, sqrt(TMath::Max(0., t*t - a*a - b*b)));
      }
    }

    g.at(ix, iy)->cd();
    TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, 1.5); g.styleFrame(fr, ix, iy, lab);
    TLine *one = new TLine(ptMin, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();

    // boxes first (inclusive under b), then points on top
    TH1D *pts[2] = {(TH1D*) hI->Clone(Form("rzI_%d", c)), (TH1D*) hB->Clone(Form("rzB_%d", c))};
    TH1D *sys[2] = {sI, sB};
    const char *hex[2] = {hexIncl, hexB};
    for(int s = 0; s < 2; s++){
      TH1D *v = pts[s]; v->SetDirectory(nullptr);
      const int col = TColor::GetColor(hex[s]);
      for(int i = 1; i <= v->GetNbinsX(); i++){
        double lo = v->GetBinLowEdge(i), hi = lo + v->GetBinWidth(i), y = v->GetBinContent(i), r = sys[s]->GetBinContent(i);
        if(y <= 0. || r <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); continue; }
        TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r));
        bx->SetFillColorAlpha(col, 0.25); bx->SetLineColor(col); bx->Draw();
      }
    }
    styleH(pts[0], hexIncl, markFilledSquare, 1.2); pts[0]->Draw("E1 X0 same");
    styleH(pts[1], hexB,    markFilledCircle, 1.3); pts[1]->Draw("E1 X0 same");
    if(c == 1){ legI = pts[0]; legB = pts[1]; }

    g.text(ix, iy, 0.10, Form("PbPb %s / pp", clsLabel[c-1]), ts);
    if(row){   // narrow panels: details in two lines at the data-free bottom of the 30-50% and 10-30% panels
      if(ix == 1){ g.text(ix, iy, 0.58, "anti-#it{k}_{T} #it{R} = 0.4 PF jets", ts2); g.text(ix, iy, 0.66, "|#it{#eta}^{jet}| < 1.6", ts2); }
    } else {
      if(c == 1) g.text(ix, iy, 0.19, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6", ts2);
    }
    if(c == 4){   // legend where no data sit: upper right of the 50-80% panel (grid), its lower part (row)
      TLegend *lg = row ? makeLegend(0.42, 0.20, 0.95, 0.40, 0.058) : makeLegend(0.50, 0.64, 0.95, 0.82, 0.055);
      TH1D *lI = (TH1D*) legI->Clone("legRZI"); lI->SetFillColorAlpha(TColor::GetColor(hexIncl), 0.25); lI->SetLineColor(TColor::GetColor(hexIncl));
      TH1D *lB = (TH1D*) legB->Clone("legRZB"); lB->SetFillColorAlpha(TColor::GetColor(hexB), 0.25);    lB->SetLineColor(TColor::GetColor(hexB));
      lg->AddEntry(lI, inclLab, "pf"); lg->AddEntry(lB, "#it{b} jets", "pf"); lg->Draw();
    }
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "#it{R}_{Z}", row ? 0.062 : 0.040, row ? 0.016 : 0.028, row ? 0.035 : 0.022);
  g.cmsLabel(cv, "Internal", "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)", row ? 1.6 : 1.);   // luminosities beside the energy (user, 2026-11-05)
  savePdfTight(cv, Form("%sRZ_bVsInclusive_PF_MBcaloMatched_JEUppCorr%s%s%s%s.pdf", oDir, dropFloorFake ? "_noFloorFakeSys" : "", rev ? Form("_%s", variant) : "", (fileTag + (inclTag != "" || inclAx != "incl" ? "_incl" + inclTag + "_" + inclAx : TString(""))).Data(), row ? "_row" : ""));
}
