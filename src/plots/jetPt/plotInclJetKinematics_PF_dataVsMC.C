// INCLUSIVE PF jet kinematics (pT, eta, phi), data vs MC, pp and the four PbPb classes (2026-12-07, user: "a figure
// similar to figure 91 for inclusive jets"). Copy of plotMuTaggedKinematics_PF_dataVsMC.C (same layout and drawing).
//
// DATA = the measured inclusive sample of the analysis, stitched AS THE CHAIN DOES IT (prescale stitch,
// inclusiveJetsPerZSys_PF.C included): MinBias x k_MB below the first switch point, Jet80 x its HLT prescale up to the
// second, Jet100 above. jet pT = the chain's stitched, combinatorial-subtracted spectrum (stitch()); eta and phi = the
// same legs, weights and switch points applied to the pT x eta / pT x phi maps, NOT combinatorial-subtracted (the
// mixed-event estimate has no eta / phi). The macro checks that the stitched maps' pT projection equals stitch()
// without the subtraction. MC = PYTHIA DiJet and PYTHIA+HYDJET DiJet (pThat > 30), the scans of the muon-tagged figure.
// SHAPES ONLY: unit area over 80-500 GeV (pT) or for pT > 80 GeV (eta, phi).
//
// Usage (from src/plots/jetPt/):  root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' plotInclJetKinematics_PF_dataVsMC.C
// Figures: figures/kinematics/PF_dataVsMC/incl{JetPt,JetEta,JetPhi}_PF_dataVsMC.pdf
#include "/home/clayton/Analysis/code/bJetRaaAnalysis/src/calculateJetsPerZ/inclusiveJetsPerZSys_PF.C"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/plotting/coarseCent.h"

namespace ik {
const char *ppMCFile = "../../../rootFiles/scanningOuput/PYTHIA/"
  "PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-27.root";
const char *pbMCFile = "../../../rootFiles/scanningOuput/PYTHIAHYDJET/"
  "PYTHIAHYDJET_manualJEC_DiJet_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-26_ultraFineCentBins.root";
const char *outDir = "../../../figures/kinematics/PF_dataVsMC/";
const double ptMin = 80., ptMax = 500.;
// ---- systems, in figure order: peripheral to central ----------------------
const int NSys = 5;
struct Sys { const char *label, *dataLabel, *mcLabel; bool pbpb; int ci; };
const Sys sysDef[NSys] = {
  {"pp",          "pp data",   "PYTHIA",        false, -1},
  {"PbPb 50-80%", "PbPb data", "PYTHIA+HYDJET", true,   3},
  {"PbPb 30-50%", "PbPb data", "PYTHIA+HYDJET", true,   2},
  {"PbPb 10-30%", "PbPb data", "PYTHIA+HYDJET", true,   1},
  {"PbPb 0-10%",  "PbPb data", "PYTHIA+HYDJET", true,   0},
};

const double edgeJetPt[] = {80, 90, 100, 110, 120, 135, 150, 175, 200, 250, 300, 400, 500};
struct Obs {
  const char *tag, *base;
  bool isJetPt;
  const char *xTitle, *yTitle;
  double xMin, xMax;
  int rebin; const double *edges; int nEdges;
  bool logY, hideLastX, hideFirstX;
  double rLo, rHi;
};
const Obs obsDef[3] = {
  {"inclJetPt",  "h_inclRecoJetPt_inclRecoJetEta", true,  "#it{p}_{T}^{jet} [GeV]", "1/#it{N} d#it{N}/d#it{p}_{T}^{jet} [GeV^{-1}]", 80., 500., 0, edgeJetPt, 12, true, true, false, 0.0, 2.0},
  {"inclJetEta", "h_inclRecoJetPt_inclRecoJetEta", false, "#it{#eta}^{jet}", "1/#it{N} d#it{N}/d#it{#eta}^{jet}", -1.6, 1.6, 10, nullptr, 0, false, false, false, 0.5, 1.5},
  {"inclJetPhi", "h_inclRecoJetPt_inclRecoJetPhi", false, "#it{#phi}^{jet}", "1/#it{N} d#it{N}/d#it{#phi}^{jet}", -TMath::Pi(), TMath::Pi(), 5, nullptr, 0, false, false, false, 0.5, 1.5},
};

// ---- input -----------------------------------------------------------------
TH2D* get2(TFile *f, const TString &n){
  TH2D *h = nullptr; f->GetObject(n, h);
  if(!h){ printf("ERROR: %s missing in %s\n", n.Data(), f->GetName()); return nullptr; }
  h = (TH2D*) h->Clone(Form("%s_%d", n.Data(), gRandom->Integer(1000000000))); h->SetDirectory(nullptr); return h;
}
// the data map of chain system s (0 pp, 1-4 = 0-10 ... 50-80%), stitched with the chain's legs, weights and switch points
TH2D* dataMap(const char *base, int s){
  TH2D *mb = nullptr, *j80 = nullptr, *j100 = nullptr;
  if(s == 0){
    TFile *a = TFile::Open(fPPMB), *b = TFile::Open(fPP80), *c = TFile::Open(fPP100);
    mb = get2(a, base); j80 = get2(b, base); j100 = get2(c, base);
    a->Close(); b->Close(); c->Close();
  } else {
    TFile *a = TFile::Open(fAAMB), *b = TFile::Open(fAA80P), *c = TFile::Open(fAA100P);
    mb = coarseSum2(a, base, s - 1, Form("mbmap_%s_%d", base, s));   // per MinBias event of the class, as raw[s].mb
    TH1D *vz = coarseSum1(a, "h_vz", s - 1, Form("mbvz_%s_%d", base, s));
    if(mb && vz){ mb->SetDirectory(nullptr); mb->Scale(1./vz->Integral()); }
    j80 = get2(b, Form("%s_C%d", base, s)); j100 = get2(c, Form("%s_C%d", base, s));
    a->Close(); b->Close(); c->Close();
  }
  if(!mb || !j80 || !j100) return nullptr;
  TH2D *out = (TH2D*) j100->Clone(Form("data_%s_%d", base, s)); out->SetDirectory(nullptr); out->Reset();
  for(int ix = 0; ix <= out->GetNbinsX() + 1; ix++){
    const double pT = out->GetXaxis()->GetBinCenter(ix);
    TH2D *src = pT < cntJ80Lo[s] ? mb : pT < cntJ100Lo[s] ? j80 : j100;
    const double k = pT < cntJ80Lo[s] ? cntKMB[s] : pT < cntJ100Lo[s] ? cntK80[s] : 1.;
    for(int iy = 0; iy <= out->GetNbinsY() + 1; iy++){ out->SetBinContent(ix, iy, k*src->GetBinContent(ix, iy)); out->SetBinError(ix, iy, k*src->GetBinError(ix, iy)); }
  }
  // check against the chain's own stitch without the combinatorial subtraction
  Opts o; o.fakeAlt = 2;
  TH1D *ref = stitch(s, o, Form("ref_%s_%d", base, s)), *px = out->ProjectionX(Form("chk_%s_%d", base, s), 0, -1);
  double worst = 0.;
  for(int b = ref->FindBin(ptMin + 1.); b <= ref->FindBin(ptMax - 1.); b++) if(ref->GetBinContent(b) > 0.) worst = TMath::Max(worst, fabs(px->GetBinContent(b)/ref->GetBinContent(b) - 1.));
  printf("check %-14s %s: stitched map / chain stitch, largest |ratio - 1| over %.0f-%.0f GeV = %.2g\n", sysLabel[s], base, ptMin, ptMax, worst);
  delete ref; delete px; delete mb; delete j80; delete j100;
  return out;
}
TFile *fMC[2];
struct Summary { double mean = 0., n = 0.; };
static TH1D* project(const Obs &o, int is, bool mc, Summary &s){
  const Sys &sy = sysDef[is];
  const int chain = sy.pbpb ? sy.ci + 1 : 0;
  TH1D *p = nullptr;
  TString nm = Form("p_%s_%d_%d", o.tag, is, (int) mc);
  if(!mc && o.isJetPt){ Opts opt; p = stitch(chain, opt, nm); }   // the chain's stitched, combinatorial-subtracted spectrum
  else {
    TH2D *H = nullptr;
    if(!mc) H = dataMap(o.base, chain);
    else if(sy.pbpb){ H = coarseSum2(fMC[1], o.base, sy.ci, Form("mc_%s_%d", o.tag, is)); if(H) H->SetDirectory(nullptr); }
    else H = get2(fMC[0], o.base);
    if(!H) return nullptr;
    p = o.isJetPt ? H->ProjectionX(nm, 0, -1) : H->ProjectionY(nm, H->GetXaxis()->FindBin(ptMin + 1e-6), H->GetNbinsX() + 1);
    delete H;
  }
  p->SetDirectory(nullptr);
  p->GetXaxis()->SetRangeUser(o.xMin + 1e-6, o.xMax - 1e-6); s.mean = p->GetMean(); p->GetXaxis()->SetRange(0, 0);
  TH1D *r = p;
  if(o.rebin > 0) p->Rebin(o.rebin);
  else { r = rebinTo(p, o.nEdges, o.edges, Form("%s_r", nm.Data())); delete p; }
  const int b1 = r->FindBin(o.xMin + 1e-6), b2 = r->FindBin(o.xMax - 1e-6);
  s.n = r->Integral(b1, b2);
  if(s.n <= 0.){ printf("ERROR: %s empty for system %d\n", o.tag, is); delete r; return nullptr; }
  r->Scale(1./s.n);
  divideByBinwidth(r);
  return r;
}

// ---- five-panel figure -----------------------------------------------------
const double cW = 2000., cH = 860.;
const double LM = 0.075, RM = 0.012, TM = 0.085, BM = 0.135, topFrac = 0.66;
const int    fLab = 32, fText = 34;   // font-43 pixel sizes
const double tickPx = 14.;

static void styleFrameAxes(TH1F *fr, int ix, bool bottomRow, bool hideLastX, bool hideFirstX,
                           double padWpx, double padHpx, bool logY = false)
{
  for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){
    a->SetTitle(""); a->SetLabelFont(43); a->SetLabelSize(fLab); a->SetLabelOffset(0.012);
  }
  fr->GetXaxis()->SetNdivisions(505);
  fr->GetYaxis()->SetNdivisions(bottomRow ? 504 : 505);
  fr->GetXaxis()->SetTickLength(tickPx/padHpx);
  fr->GetYaxis()->SetTickLength(tickPx/padWpx);
  if(!bottomRow) fr->GetXaxis()->SetLabelSize(0);
  if(ix > 0)     fr->GetYaxis()->SetLabelSize(0);
  // labels sitting on a seam would be clipped by the pad edge: hide both
  if(bottomRow && ix < NSys - 1 && hideLastX) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);
  if(bottomRow && ix > 0 && hideFirstX)       fr->GetXaxis()->ChangeLabel(1, -1, 0.);
  // the pads meet with no margin, so a label on the seam is clipped: drop the
  // ratio's top label and, on a linear axis, the top row's bottom one
  if(bottomRow && ix == 0) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);
  if(!bottomRow && ix == 0 && !logY) fr->GetYaxis()->ChangeLabel(1, -1, 0.);
}

struct PanelResult { double chi2 = 0.; int ndf = 0; };

static void drawFive(const Obs &o, TH1D *hD[NSys], TH1D *hM[NSys], const TString &unused,
                     const TString &outPath, const TString &selText, PanelResult res[NSys])
{
  TCanvas *cv = new TCanvas(Form("cv_%s", hD[0]->GetName()), "", cW, cH);
  const double iw = (1. - LM - RM)/NSys, ih = 1. - TM - BM, yS = BM + ih*(1. - topFrac);

  // shared y range of the top row
  double ymax = 0., ymin = 1e30;
  for(int is = 0; is < NSys; is++){
    if(!hD[is] || !hM[is]) continue;
    for(int b = 1; b <= hD[is]->GetNbinsX(); b++){
      double x = hD[is]->GetBinCenter(b);
      if(x < o.xMin || x > o.xMax) continue;
      for(TH1D *h : {hD[is], hM[is]}){
        double v = h->GetBinContent(b);
        ymax = TMath::Max(ymax, v + h->GetBinError(b));
        if(v > 0.) ymin = TMath::Min(ymin, v);
      }
    }
  }
  double yLo = o.logY ? ymin*0.3 : 0., yHi = o.logY ? ymax*60. : ymax*1.85;

  const int cD = TColor::GetColor(hexData), cM = TColor::GetColor(hexMC);
  for(int is = 0; is < NSys; is++){
    double x1 = is == 0 ? 0. : LM + is*iw, x2 = is == NSys - 1 ? 1. : LM + (is + 1)*iw;
    double w = x2 - x1, lmP = is == 0 ? LM/w : 0., rmP = is == NSys - 1 ? RM/w : 0.;

    // ---- top ----
    cv->cd();
    TPad *pt = new TPad(Form("pt_%d", is), "", x1, yS, x2, 1.);
    pt->SetLeftMargin(lmP); pt->SetRightMargin(rmP); pt->SetTopMargin(TM/(1. - yS)); pt->SetBottomMargin(0.);
    pt->SetTicks(1, 1); if(o.logY) pt->SetLogy();
    pt->Draw(); pt->cd();
    TH1F *fr = pt->DrawFrame(o.xMin, yLo, o.xMax, yHi);
    styleFrameAxes(fr, is, false, o.hideLastX, o.hideFirstX, w*cW, (1. - yS)*cH, o.logY);
    fr->Draw("AXIS");

    TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(fText); la.SetTextAlign(33);
    const double fx = 1. - rmP - 0.05*(1. - lmP - rmP), fyTop = 1. - TM/(1. - yS) - 0.05;
    la.DrawLatex(fx, fyTop, sysDef[is].label);

    if(hD[is] && hM[is]){
      TH1D *band = (TH1D*) hM[is]->Clone(Form("%s_band", hM[is]->GetName()));
      band->SetDirectory(nullptr);
      styleLine(band, hexMC, 3);
      band->SetFillColorAlpha(cM, 0.30); band->SetFillStyle(1001);
      styleLine(hM[is], hexMC, 3);
      styleH(hD[is], hexData, markFilledCircle, 1.5);
      hD[is]->SetLineWidth(2);
      band->Draw("E2 same");
      hM[is]->Draw("HIST same ][");
      hD[is]->Draw("E1 X0 same");

      if(is <= 1){
        TLegend *leg = new TLegend(1. - rmP - 0.97*(1. - lmP - rmP), 0.60, fx, fyTop - 0.09);
        leg->SetMargin(0.20);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(fLab);
        leg->AddEntry(hD[is], sysDef[is].dataLabel, "pe");
        leg->AddEntry(band, sysDef[is].mcLabel, "lf");
        leg->Draw();
      }
    }
    pt->RedrawAxis();

    // ---- ratio ----
    cv->cd();
    TPad *pb = new TPad(Form("pb_%d", is), "", x1, 0., x2, yS);
    pb->SetLeftMargin(lmP); pb->SetRightMargin(rmP); pb->SetTopMargin(0.); pb->SetBottomMargin(BM/yS);
    pb->SetTicks(1, 1);
    pb->Draw(); pb->cd();
    TH1F *fb = pb->DrawFrame(o.xMin, o.rLo, o.xMax, o.rHi);
    styleFrameAxes(fb, is, true, o.hideLastX, o.hideFirstX, w*cW, yS*cH);
    fb->Draw("AXIS");
    if(hD[is] && hM[is]){
      TH1D *mBand = (TH1D*) hM[is]->Clone(Form("%s_rband", hM[is]->GetName()));
      mBand->SetDirectory(nullptr);
      for(int b = 0; b <= mBand->GetNbinsX() + 1; b++){
        double m = hM[is]->GetBinContent(b);
        mBand->SetBinContent(b, m > 0. ? 1. : kAbsent);
        mBand->SetBinError(b, m > 0. ? hM[is]->GetBinError(b)/m : 0.);
      }
      mBand->SetFillColorAlpha(cM, 0.30); mBand->SetFillStyle(1001); mBand->SetLineWidth(0); mBand->SetMarkerSize(0);
      mBand->Draw("E2 same");
      unityLine(o.xMin, o.xMax)->Draw();
      TH1D *r = makeRatio(hD[is], hM[is], Form("%s_ratio", hD[is]->GetName()), RatioErr::kNumerator);
      styleH(r, hexData, markFilledCircle, 1.5);
      r->Draw("E1 X0 same");

      for(int b = 1; b <= r->GetNbinsX(); b++){
        double x = r->GetBinCenter(b);
        if(x < o.xMin || x > o.xMax || r->GetBinContent(b) == kAbsent) continue;
        double e = hypot(r->GetBinError(b), mBand->GetBinError(b)*r->GetBinContent(b));
        if(e <= 0.) continue;
        res[is].chi2 += pow((r->GetBinContent(b) - 1.)/e, 2); res[is].ndf++;
      }
    }
    pb->RedrawAxis();
  }

  // titles and header
  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(43);
  t.SetTextSize(fText + 2); t.SetTextAlign(31); t.DrawLatex(1. - RM, 0.018, o.xTitle);
  t.SetTextAngle(90); t.SetTextAlign(33);
  t.DrawLatex(0.004, 1. - TM, o.yTitle);
  t.SetTextAlign(23); t.DrawLatex(0.004, yS - 0.5*(yS - BM), "Data / MC");
  t.SetTextAngle(0); t.SetTextAlign(11);
  t.SetTextFont(63); t.SetTextSize(fText + 4); t.DrawLatex(LM, 1. - TM + 0.022, "CMS Internal");
  t.SetTextFont(43); t.SetTextSize(fText); t.SetTextAlign(31);
  t.DrawLatex(1. - RM, 1. - TM + 0.022, selText);

  savePdfTight(cv, outPath);
  delete cv;
}

} // namespace ik

void plotInclJetKinematics_PF_dataVsMC(){
  using namespace ik;
  modeMB = true; nomFloor = 60.; centMode = ""; trigAA = "plain"; prescaleK80 = true; evtCountStitch = true;
  if(!loadInputs()) return;
  initPlotStyle(); gStyle->SetOptStat(0);
  gSystem->mkdir(outDir, kTRUE);
  fMC[0] = TFile::Open(ppMCFile); fMC[1] = TFile::Open(pbMCFile);
  if(!fMC[0] || !fMC[1]){ printf("ERROR: MC inputs\n"); return; }
  const TString common = "5.02 TeV,  anti-#it{k}_{T} #it{R} = 0.4 PF jets,  |#it{#eta}^{jet}| < 1.6";
  for(int io = 0; io < 3; io++){
    const Obs &o = obsDef[io];
    TH1D *hD[NSys] = {nullptr}, *hM[NSys] = {nullptr};
    Summary sD[NSys], sM[NSys];
    for(int is = 0; is < NSys; is++){ hD[is] = project(o, is, false, sD[is]); hM[is] = project(o, is, true, sM[is]); if(!hD[is] || !hM[is]) return; }
    PanelResult res[NSys];
    drawFive(o, hD, hM, "", Form("%s%s_PF_dataVsMC.pdf", outDir, o.tag), o.isJetPt ? common : common + Form(",  #it{p}_{T}^{jet} > %.0f GeV", ptMin), res);
    printf("\n==== %s: data/MC per bin (low edge: pp | 50-80 | 30-50 | 10-30 | 0-10), data stat. error\n", o.tag);
    for(int b = 1; b <= hD[0]->GetNbinsX(); b++){
      const double x = hD[0]->GetBinCenter(b);
      if(x < o.xMin || x > o.xMax) continue;
      printf("  %7.3f", hD[0]->GetXaxis()->GetBinLowEdge(b));
      for(int is = 0; is < NSys; is++){
        if(hM[is]->GetBinContent(b) <= 0. || hD[is]->GetBinContent(b) <= 0.){ printf("  %12s", "-"); continue; }
        printf("  %5.2f+-%-5.2f", hD[is]->GetBinContent(b)/hM[is]->GetBinContent(b), hD[is]->GetBinError(b)/hM[is]->GetBinContent(b));
      }
      printf("\n");
    }
  }
}
