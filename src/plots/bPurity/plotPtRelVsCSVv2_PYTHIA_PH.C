// Muon ptRel vs the CSVv2 b-tag discriminant of muon-tagged jets, b / c / light, in jet-pT windows, pp PYTHIA and
// PYTHIA+HYDJET per PbPb class (2026-10-27, user: "2d distributions of ptrel vs csvv2 for pythia and pythia+hydjet,
// same style as the equivalent maps, medium working point marked"). Copy of figure 1 of plotPtRelVsDeepCSV_PYTHIA.C
// with CSVv2 in place of DeepCSV. Reads the ptRel x jet pT x CSVv2 maps
// (h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn_<flavor>[_C<i>], headers/AnalysisSetup/ptRelDeepCSV3D.h;
// same selection and weights as the ptRel templates: triggered, muon-tagged reco jets, nominal jet pT).
//   b     = bJets (flavor creation) + bGSJets (g -> bb), at the natural share of PYTHIA / of the P+H DiJet sample
//   c     = cJets
//   light = dJets + uJets + sJets + gJets
// PYTHIA: the 2026-10-24 DiJet pThat-15 scan (the CSVv2 cut fits' templates).
// P+H:    the 2026-10-26 pThat-30 DiJet / BJet / MuJet scans combined as fitPtRelCSVv2Cut_PF_PbPb.C builds its templates:
//         per flavor group each sample normalized to unit area and weighted by its effective entries (c from DiJet +
//         MuJet), ultraFine slices summed into the class (0-10% = 1-2, 10-30% = 3-6, 30-50% = 7-10, 50-80% = 11-16).
// Jets the tagger did not evaluate (CSVv2 bin [-11, 0)) are left out of every figure.
//
// Figures, 3 rows (b, c, light) x the jet-pT windows: ptRel vs CSVv2, each panel normalized to unit integral, as
// probability density per unit CSVv2 per GeV (variable CSVv2 bins), log color scale shared by every panel;
// dashed red line = the CSVv2 working point (argument, default medium 0.84; other values add _wp<cut> to the names):
//   figures/bPurity/PFJets_pp/csvV2_2D/ptRelVsCSVv2_2D_PYTHIA_DiJet_2026-10-24.pdf
//   figures/bPurity/PFJets_PbPb/csvV2/ptRelVsCSVv2_2D_PYTHIAHYDJET_<C1..C4>.pdf
//
// wp < 0: no working-point line, outputs _noWP (the AN figures since 2026-12-07)
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPtRelVsCSVv2_PYTHIA_PH.C(-1.)'
#include "TFile.h"
#include "TH3D.h"
#include "TH2D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TPaletteAxis.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

namespace pcv {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *ppMC = "rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-24.root";
const char *phFmt = "rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_%s_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-26_ultraFineCentBins.root";
const char *h3 = "h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn";
double wpMed = 0.84;   // working point marked on the maps (argument)
const int NW = 6;
const double wLo[NW] = {60., 80., 100., 120., 150., 200.}, wHi[NW] = {80., 100., 120., 150., 200., 300.};
// CSVv2 bins: fine near 0 (light) and near 1 (b), every edge on the scan's 0.02 grid, 0.84 an edge
const double csvEdges[] = {0., 0.02, 0.04, 0.06, 0.1, 0.16, 0.24, 0.32, 0.4, 0.5, 0.6, 0.7, 0.8, 0.84, 0.88, 0.92, 0.96, 0.98, 1.0};
const int nCsv = sizeof(csvEdges)/sizeof(double) - 1;
const double ptRelWidth = 0.25;
const int pxLabel = 30, pxTitle = 40, pxPanel = 32, pxInfo = 28;
const int NC = 4;
const int slc[NC][2] = {{1, 2}, {3, 6}, {7, 10}, {11, 16}};
const char *cName[NC] = {"0-10%", "10-30%", "30-50%", "50-80%"}, *cTag[NC] = {"C1", "C2", "C3", "C4"};
const int NS = 3; const char *sName[NS] = {"DiJet", "BJet", "MuJet"};

// sum of the named 3D maps, projected onto (CSVv2, ptRel) over the jet-pT window, evaluated jets only,
// rebinned to csvEdges x ptRel 0-5 in ptRelWidth (bin centres of the native bins)
TH2D* rawMap(TFile *f, const std::vector<TString> &names, double lo, double hi, const char *name){
  TH2D *out = nullptr;
  for(const TString &nm : names){
    TH3D *h = nullptr; f->GetObject(nm, h);
    if(!h){ printf("ERROR: %s missing in %s\n", nm.Data(), f->GetName()); return nullptr; }
    TH3D *c = (TH3D*) h->Clone(Form("%s_%s", name, nm.Data())); c->SetDirectory(nullptr);
    c->GetYaxis()->SetRange(c->GetYaxis()->FindBin(lo + 1e-6), c->GetYaxis()->FindBin(hi - 1e-6));
    c->GetZaxis()->SetRange(2, c->GetNbinsZ());          // CSVv2 >= 0 (bin 1 = not evaluated)
    TH2D *p = (TH2D*) c->Project3D("xz");                 // y = ptRel (x of the 3D), x = CSVv2 (z of the 3D)
    p->SetName(Form("%s_%s_p", name, nm.Data())); p->SetDirectory(nullptr);
    if(!out) out = p; else { out->Add(p); delete p; }
    delete c;
  }
  const int ny = (int)(5./ptRelWidth + 0.5);
  TH2D *r = new TH2D(name, "", nCsv, csvEdges, ny, 0., 5.); r->SetDirectory(nullptr); r->Sumw2();
  for(int i = 1; i <= out->GetNbinsX(); i++) for(int j = 1; j <= out->GetNbinsY(); j++){
    const double x = out->GetXaxis()->GetBinCenter(i), y = out->GetYaxis()->GetBinCenter(j);
    if(x < 0. || x >= 1. || y < 0. || y >= 5.) continue;
    const int b = r->FindBin(x, y);
    r->SetBinContent(b, r->GetBinContent(b) + out->GetBinContent(i, j));
    r->SetBinError(b, std::hypot(r->GetBinError(b), out->GetBinError(i, j)));
  }
  delete out;
  return r;
}
double neff(TH2D *m){ double s2 = 0.; for(int i = 0; i < m->GetNcells(); i++) s2 += pow(m->GetBinError(i), 2); return s2 > 0. ? pow(m->Integral(), 2)/s2 : 0.; }
std::vector<TString> phNames(const std::vector<const char*> &fls, int c){
  std::vector<TString> v; for(const char *fl : fls) for(int i = slc[c][0]; i <= slc[c][1]; i++) v.push_back(Form("%s_%s_C%d", h3, fl, i)); return v;
}
// P+H: unit-area combination of the samples (weighted by effective entries), as fitPtRelCSVv2Cut_PF_PbPb.C
TH2D* combinedPH(TFile **fS, const std::vector<int> &smp, const std::vector<const char*> &fls, int c, double lo, double hi, const char *name){
  TH2D *out = nullptr; std::vector<TH2D*> m; std::vector<double> ne; double wsum = 0.;
  for(int s : smp){ TH2D *h = rawMap(fS[s], phNames(fls, c), lo, hi, Form("%s_%s", name, sName[s])); if(!h) return nullptr;
                    m.push_back(h); ne.push_back(h->Integral() > 0. ? neff(h) : 0.); wsum += ne.back(); }
  out = (TH2D*) m[0]->Clone(name); out->Reset(); out->SetDirectory(nullptr);
  for(size_t k = 0; k < m.size(); k++){ if(ne[k] <= 0.) continue; out->Add(m[k], (ne[k]/wsum)/m[k]->Integral()); }
  for(TH2D *h : m) delete h;
  return out;
}

// one figure: 3 rows (b, c, light) x NW windows
void drawMaps(TH2D *mB[NW], TH2D *mC[NW], TH2D *mL[NW], const char *sample, const char *system, const TString &out){
  gStyle->SetPalette(kViridis); gStyle->SetNumberContours(99);
  TCanvas *cv = new TCanvas(Form("cv2d_%s", out.Data()), "", 2200, 1700);
  const double lm = 0.075, rm = 0.075, bm = 0.075, tm = 0.15;
  GridPads g = makeGridPads(cv, NW, 3, lm, rm, bm, tm);
  TH2D **rowMap[3] = {mB, mC, mL};
  const double zMin = 3e-3, zMax = 30.;
  for(int row = 0; row < 3; row++) for(int w = 0; w < NW; w++){
    TH2D *m = (TH2D*) rowMap[row][w]->Clone(Form("draw%d_%d", row, w)); m->SetDirectory(nullptr);
    if(m->Integral() > 0.) m->Scale(1./m->Integral(), "width");   // unit integral, then per unit CSVv2 per GeV
    g.at(w, row)->cd(); gPad->SetLogz();
    TH1F *fr = gPad->DrawFrame(0., 0., 1., 5.); g.styleFrame(fr, w, row);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetTickLength(0.02); }
    fr->GetXaxis()->SetLabelSize(g.bottom(row) ? pxLabel : 0); fr->GetYaxis()->SetLabelSize(g.left(w) ? pxLabel : 0);
    fr->GetXaxis()->SetNdivisions(505);
    m->SetMinimum(zMin); m->SetMaximum(zMax);
    m->Draw(w == NW - 1 ? "COLZ SAME" : "COL SAME");
    if(w == NW - 1){
      gPad->Update();
      TPaletteAxis *pal = (TPaletteAxis*) m->GetListOfFunctions()->FindObject("palette");
      if(pal){ const double x1 = 1. - gPad->GetRightMargin(); pal->SetX1NDC(x1 + 0.03); pal->SetX2NDC(x1 + 0.11); pal->SetY1NDC(gPad->GetBottomMargin()); pal->SetY2NDC(1. - gPad->GetTopMargin());
               pal->SetLabelFont(43); pal->SetLabelSize(pxLabel - 4); }
    }
    TLine *wp = new TLine(wpMed, 0., wpMed, 5.); wp->SetLineWidth(4); wp->SetLineStyle(7); wp->SetLineColor(kRed + 1); if(wpMed >= 0.) wp->Draw();   // working point (none if wp < 0)
    gPad->RedrawAxis();
  }
  cv->cd();
  const double iw = (1. - lm - rm)/NW, ih = (1. - bm - tm)/3.;
  TLatex t; t.SetNDC(); t.SetTextFont(43);
  t.SetTextSize(pxPanel); t.SetTextAlign(21);
  for(int w = 0; w < NW; w++) t.DrawLatex(lm + (w + 0.5)*iw, 1. - tm + 0.012, Form("%.0f-%.0f GeV", wLo[w], wHi[w]));
  t.SetTextFont(63); t.SetTextSize(pxTitle); t.SetTextAngle(90);
  t.DrawLatex(0.016, 1. - tm - 0.5*ih, "b jets"); t.DrawLatex(0.016, 1. - tm - 1.5*ih, "c jets"); t.DrawLatex(0.016, bm + 0.5*ih, "light jets");
  t.SetTextFont(43); t.SetTextSize(pxInfo); t.DrawLatex(0.04, bm + (1. - bm - tm)/2., "Muon #it{p}_{T}^{rel} (GeV)");
  t.DrawLatex(0.992, bm + (1. - bm - tm)/2., "Probability density");
  t.SetTextAngle(0); t.SetTextSize(pxTitle); t.SetTextAlign(21);
  t.DrawLatex(lm + (1. - lm - rm)/2., 0.012, "CSVv2 b-tag discriminant");
  t.SetTextSize(pxInfo); t.SetTextAlign(11);
  TString info = Form("%s, muon-tagged anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6, #it{p}_{T}^{#mu} > 15 GeV", sample);
  if(wpMed >= 0.) info += Form(";  #color[%d]{- - -} CSVv2 = %.2f", kRed + 1, wpMed);
  t.DrawLatex(lm, 0.895, info);
  { GridPads gh = g; gh.tm = 0.06; gh.cmsLabel(cv, "Simulation Internal", system, 1.2); }
  savePdfTight(cv, out);
}
double fracAbove(TH2D *m){ const double t = m->Integral(); return t > 0. ? m->Integral(m->GetXaxis()->FindBin(wpMed + 1e-6), m->GetNbinsX(), 1, m->GetNbinsY())/t : 0.; }
} // namespace pcv

void plotPtRelVsCSVv2_PYTHIA_PH(double wp = 0.84){
  using namespace pcv;
  wpMed = wp;
  const TString wpSfx = wp < 0. ? TString("_noWP") : fabs(wp - 0.84) < 1e-6 ? TString("") : TString::Format("_wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data());
  initPlotStyle();
  TH2D *mB[NW], *mC[NW], *mL[NW];
  // ---- pp PYTHIA
  {
    TFile *f = TFile::Open(Form("%s/%s", repo, ppMC));
    if(!f || f->IsZombie()){ printf("ERROR: cannot open %s\n", ppMC); return; }
    auto nm = [](std::vector<const char*> fls){ std::vector<TString> v; for(const char *fl : fls) v.push_back(Form("%s_%s", h3, fl)); return v; };
    printf("PYTHIA DiJet: effective entries b / c / light, fraction above CSVv2 %.2f b / c / light\n", wpMed);
    for(int w = 0; w < NW; w++){
      mB[w] = rawMap(f, nm({"bJets", "bGSJets"}), wLo[w], wHi[w], Form("ppB%d", w));
      mC[w] = rawMap(f, nm({"cJets"}), wLo[w], wHi[w], Form("ppC%d", w));
      mL[w] = rawMap(f, nm({"dJets", "uJets", "sJets", "gJets"}), wLo[w], wHi[w], Form("ppL%d", w));
      if(!mB[w] || !mC[w] || !mL[w]) return;
      printf("  %3.0f-%3.0f GeV: %7.0f %7.0f %7.0f   %.3f %.3f %.3f\n", wLo[w], wHi[w], neff(mB[w]), neff(mC[w]), neff(mL[w]), fracAbove(mB[w]), fracAbove(mC[w]), fracAbove(mL[w]));
    }
    const TString outDir = Form("%s/figures/bPurity/PFJets_pp/csvV2_2D/", repo); gSystem->mkdir(outDir, true);
    drawMaps(mB, mC, mL, "PYTHIA 8", "pp (5.02 TeV)", outDir + "ptRelVsCSVv2_2D_PYTHIA_DiJet_2026-10-24" + wpSfx + ".pdf");
  }
  // ---- PYTHIA+HYDJET, per class
  {
    TFile *fS[NS];
    for(int s = 0; s < NS; s++){ fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s]))); if(!fS[s] || fS[s]->IsZombie()){ printf("ERROR: P+H %s\n", sName[s]); return; } }
    const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/", repo); gSystem->mkdir(outDir, true);
    for(int c = 0; c < NC; c++){
      printf("PYTHIA+HYDJET %s: effective entries (DiJet + BJet + MuJet) b / c / light, fraction above CSVv2 %.2f b / c / light\n", cName[c], wpMed);
      for(int w = 0; w < NW; w++){
        // b: flavor creation and g->bb combined separately, mixed at DiJet's natural g->bb share
        TH2D *fc = combinedPH(fS, {0, 1, 2}, {"bJets"}, c, wLo[w], wHi[w], Form("phFC%d_%d", c, w));
        TH2D *gs = combinedPH(fS, {0, 1, 2}, {"bGSJets"}, c, wLo[w], wHi[w], Form("phGS%d_%d", c, w));
        TH2D *dFC = rawMap(fS[0], phNames({"bJets"}, c), wLo[w], wHi[w], Form("djFC%d_%d", c, w));
        TH2D *dGS = rawMap(fS[0], phNames({"bGSJets"}, c), wLo[w], wHi[w], Form("djGS%d_%d", c, w));
        if(!fc || !gs || !dFC || !dGS) return;
        const double yB = dFC->Integral() + dGS->Integral(), sh = yB > 0. ? dGS->Integral()/yB : 0.;
        mB[w] = (TH2D*) fc->Clone(Form("phB%d_%d", c, w)); mB[w]->SetDirectory(nullptr); mB[w]->Scale(1. - sh); mB[w]->Add(gs, sh);
        mC[w] = combinedPH(fS, {0, 2}, {"cJets"}, c, wLo[w], wHi[w], Form("phC%d_%d", c, w));
        mL[w] = combinedPH(fS, {0, 1, 2}, {"dJets", "uJets", "sJets", "gJets"}, c, wLo[w], wHi[w], Form("phL%d_%d", c, w));
        if(!mC[w] || !mL[w]) return;
        // effective entries of the inputs (raw sums over samples)
        double ne[3] = {0., 0., 0.};
        const std::vector<std::vector<const char*>> grp = {{"bJets", "bGSJets"}, {"cJets"}, {"dJets", "uJets", "sJets", "gJets"}};
        for(int G = 0; G < 3; G++) for(int s = 0; s < NS; s++){ if(G == 1 && s == 1) continue; TH2D *r = rawMap(fS[s], phNames(grp[G], c), wLo[w], wHi[w], Form("ne%d_%d_%d_%d", c, w, G, s)); ne[G] += r->Integral() > 0. ? neff(r) : 0.; delete r; }
        printf("  %3.0f-%3.0f GeV: %7.0f %7.0f %7.0f   %.3f %.3f %.3f\n", wLo[w], wHi[w], ne[0], ne[1], ne[2], fracAbove(mB[w]), fracAbove(mC[w]), fracAbove(mL[w]));
        delete fc; delete gs; delete dFC; delete dGS;
      }
      drawMaps(mB, mC, mL, Form("PYTHIA 8 + HYDJET, %s", cName[c]), "PbPb (5.02 TeV)", outDir + Form("ptRelVsCSVv2_2D_PYTHIAHYDJET_%s%s.pdf", cTag[c], wpSfx.Data()));
    }
  }
}
