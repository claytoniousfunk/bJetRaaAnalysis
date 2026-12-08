// Inclusive R_Z (jets per N_Z, PbPb / pp) against the published jet R_AA at
// 5.02 TeV, one panel per coarse class in a 2x2 grid with shared borders
// (headers/plotting/gridPads.h), CMS publication style, for talks (2026-10-09).
// The talk version of drawJetsPerZVsPublished() in calculateJetsPerZ.cc, with
// our total systematic as boxes instead of the N_Z band.
//
// ours      rootFiles/systematics/inclJetsPerZSys_<tag>.root
//           h_nom_PbPbOverPP_C<n>_incl (stat.), h_sysRel_total_PbPbOverPP_C<n>_incl (boxes)
// published HEPData files of the sibling repo (read only):
//   ATLAS PLB 790 (2019) 108, ins1673184, Tables 19 / 20 / 22 / 24 = 0-10 / 10-20 / 30-40 / 50-60%,
//           R = 0.4, |y| < 2.8; e1 stat., e2 syst. (e3, e4: T_AA and luminosity, not drawn)
//   CMS   JHEP 05 (2021) 284, ins1848440, Figure 7-3 y1..y4 = 0-10 / 10-30 / 30-50 / 50-90%,
//           R = 0.4, |eta| < 2; e1 stat., e2 syst. (e3, e4: T_AA and luminosity, not drawn).
//           The file holds only part of the published points (2-3 per class).
// The published points are drawn with stat. (+) syst. error bars; the classes
// are the nearest published ones and are labelled per panel.
//
// Usage: root -l -b -q 'plotRZ_vsPublished_grid_PF.C("PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch")'   // AN appendix (deck chain)
// Output: figures/systematics/inclJetsPerZ_<tag>_vsPublished_grid<sfx>.pdf
// Run from: src/calculateJetsPerZ/
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TBox.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TMath.h"
#include "TColor.h"

// HEPData TH1 with error = e1 (+) e2 in quadrature; bins outside [lo, hi] blanked
static TH1D* pubHist(TDirectory *d, const char *y, const char *name, double lo, double hi){
  TH1 *h = (TH1*) d->Get(y); if(!h) return nullptr;
  TH1 *e1 = (TH1*) d->Get(Form("%s_e1plus", y)); TH1 *e2 = (TH1*) d->Get(Form("%s_e2plus", y)); if(!e2) e2 = (TH1*) d->Get(Form("%s_e2", y));
  TH1D *o = new TH1D(name, "", h->GetNbinsX(), h->GetXaxis()->GetXbins()->GetArray()); o->SetDirectory(nullptr);
  for(int i = 1; i <= h->GetNbinsX(); i++){
    double a = e1 ? e1->GetBinContent(i) : h->GetBinError(i), b = e2 ? e2->GetBinContent(i) : 0.;
    bool in = h->GetBinLowEdge(i) >= lo - 1e-6 && h->GetBinLowEdge(i+1) <= hi + 2.;   // ATLAS 398-501
    o->SetBinContent(i, in ? h->GetBinContent(i) : -999.); o->SetBinError(i, in ? sqrt(a*a + b*b) : 0.);
  }
  return o;
}

void plotRZ_vsPublished_grid_PF(const char *tag = "PF_MBcaloMatched_JEUppCorr"){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const char *hep  = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData";
  const double ptMin = 80., ptMax = 500., yMax = 1.4;
  const char *cls[4]      = {"0-10%", "10-30%", "30-50%", "50-80%"};
  const char *atlasTab[4] = {"19", "20", "22", "24"};
  const char *atlasCls[4] = {"0-10%", "10-20%", "30-40%", "50-60%"};
  const char *cmsCls[4]   = {"0-10%", "10-30%", "30-50%", "50-90%"};

  TFile *fo = TFile::Open(Form("%s/rootFiles/systematics/inclJetsPerZSys_%s.root", repo, tag));
  TFile *fc = TFile::Open(Form("%s/HEPData-ins1848440-v1-Figure_7-3.root", hep));
  if(!fo || !fc){ printf("ERROR: an input did not open\n"); return; }
  TDirectory *dc = (TDirectory*) fc->Get("Figure 7-3");

  initPlotStyle();
  const int col = TColor::GetColor(hexCorrected);
  TCanvas *cv = new TCanvas("cvPub", "", 1000, 900);
  GridPads g = makeGridPads(cv, 2, 2);
  TH1D *legO = nullptr, *legA = nullptr, *legC = nullptr;
  for(int c = 1; c <= 4; c++){
    const int ix = (4-c) % 2, iy = (4-c) / 2;   // 50-80% top left to 0-10% bottom right (2026-11-06)
    TH1D *v = nullptr, *to = nullptr;
    fo->GetObject(Form("h_nom_PbPbOverPP_C%d_incl", c), v); fo->GetObject(Form("h_sysRel_total_PbPbOverPP_C%d_incl", c), to);
    if(!v || !to){ printf("ERROR: C%d histograms missing\n", c); return; }
    v = (TH1D*) v->Clone(Form("rz_%d", c)); v->SetDirectory(nullptr);
    TFile *fa = TFile::Open(Form("%s/HEPData-ins1673184-v1-Table_%s.root", hep, atlasTab[c-1]));
    TDirectory *da = fa ? (TDirectory*) fa->Get(Form("Table %s", atlasTab[c-1])) : nullptr;
    TH1D *a = da ? pubHist(da, "Hist1D_y1", Form("atlas_%d", c), ptMin, ptMax) : nullptr;
    TH1D *m = pubHist(dc, Form("Hist1D_y%d", c), Form("cms_%d", c), ptMin, ptMax);
    if(!a || !m){ printf("ERROR: published histograms missing for C%d\n", c); return; }

    g.at(ix, iy)->cd();
    TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, yMax); g.styleFrame(fr, ix, iy); fr->GetYaxis()->SetNdivisions(507);
    TLine *one = new TLine(ptMin, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->SetLineWidth(2); one->Draw();
    for(int i = 1; i <= v->GetNbinsX(); i++){
      double lo = v->GetBinLowEdge(i), hi = lo + v->GetBinWidth(i), y = v->GetBinContent(i), r = to->GetBinContent(i);
      if(y <= 0. || r <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); continue; }
      TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
    }
    styleH(a, okabeHex[7], markOpenCircle, 1.8); a->SetLineWidth(2); a->Draw("E1 X0 same");   // reddish purple: apart from our vermilion boxes
    styleH(m, okabeHex[5], markOpenSquare, 1.8); m->SetLineWidth(2); m->Draw("E1 X0 same");
    styleH(v, hexData, markFilledCircle, 1.8); v->SetLineWidth(3); v->Draw("E1 X0 same");
    if(c == 1){ legO = v; legA = a; legC = m; }

    g.text(ix, iy, 0.10, Form("PbPb %s / pp", cls[c-1]), 0.058);
    g.text(ix, iy, 0.17, Form("ATLAS %s, CMS %s", atlasCls[c-1], cmsCls[c-1]), 0.046);
    // third line below the dashed line at 1 and above the data
    if(c == 2){ g.text(ix, iy, 0.36, "anti-#it{k}_{T} #it{R} = 0.4 PF jets", 0.046); g.text(ix, iy, 0.43, "|#it{#eta}^{jet}| < 1.6", 0.046); }
    if(c == 4){   // bottom of the 50-80% panel (top left): the only region every class leaves empty
      TLegend *lg = makeLegend(g.frameLeft(ix) + 0.03, 0.06, 0.97, 0.32, 0.046);
      TH1D *l = (TH1D*) legO->Clone("legPubO"); l->SetFillColorAlpha(col, 0.30); l->SetLineColor(col);
      lg->AddEntry(l, "jets / #it{N}_{Z}, this analysis", "pf");
      lg->AddEntry(legA, "ATLAS #it{R}_{AA}, PLB 790 (2019) 108", "pe");
      lg->AddEntry(legC, "CMS #it{R}_{AA}, JHEP 05 (2021) 284", "pe");
      lg->Draw();
    }
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "PbPb / pp");
  g.cmsLabel(cv, "Internal", "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)");   // luminosities beside the energy (user, 2026-11-05)
  TString tagS = tag, base = tagS; base.ReplaceAll("_JEUppCorr", ""); base.ReplaceAll("_JEUppUncorr", "");
  TString sfx = tagS.Contains("JEUppCorr") ? "_JEUppCorr" : tagS.Contains("JEUppUncorr") ? "_JEUppUncorr" : "";
  savePdfTight(cv, Form("%s/figures/systematics/inclJetsPerZ_%s_vsPublished_grid%s.pdf", repo, base.Data(), sfx.Data()));
  delete cv;
}
