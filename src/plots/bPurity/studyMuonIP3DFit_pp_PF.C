// b purity of muon-tagged jets from a template fit of the muon 3D impact parameter, pp PF (2026-10-27, user:
// "i want to try template fitting with muon-jet IP3D for the high pT region"; CMS BTV-12-001 / JINST 8 P04013
// Sec. 5.1: ln(|IP| [cm]) of the muon separates b from c / light better than ptRel above a jet pT of ~120 GeV;
// three templates, b, c, light, fitted with their fractions free).
//
// Inputs: the 2026-10-27 pp SingleMuon and PYTHIA DiJet scans with doMuonIP3DMaps (headers/AnalysisSetup/
// muonIP3D.h): h_muLnIP3D_recoJetPt_csvV2_..., summed over the CSVv2 axis (= every muon-tagged jet), and the joint
// h_muptrel_muLnIP3D_recoJetPt_.... Templates: b = b + g->bb at PYTHIA's natural share, c, light = u+d+s+g, all
// raw PYTHIA (NO jet-axis smearing, NO IP-resolution correction).
// Fits (TFractionFitter: binned likelihood with the template statistics, Barlow-Beeston), per jet-pT window:
//   IP3D 3t     ln|IP3D| over the full axis (-11 to 1), b, c, light free (the paper's fit)
//   IP3D 2t     same, c + light merged at the PYTHIA c / light ratio (as the ptRel fits treat them)
//   ptRel 2t    muon ptRel 0-5 GeV, b vs c + light at the PYTHIA ratio: the same framework on ptRel, raw templates
//   joint 3t    ptRel (0.5 GeV) x ln|IP3D| (rebinned x4, 1 unit) flattened, b, c, light free
// IP RESOLUTION. Raw PYTHIA has too many muons at ln|IP| < -7 (|IP| < 9 um; data/MC 0.6-0.7) and a dip near -6 that
// the data lack (data/MC 1.3-1.6): the data IP resolution is worse than the simulation's, and the free fit absorbs
// it by turning light into c (light -> 0, c ~ 0.6, chi2/ndf 3-4). The templates are therefore SMEARED: the IP lies
// in the plane transverse to the muon, so each of its two components gets an independent Gaussian of width sigma,
// |IP| -> sqrt((|IP| + g1 sigma)^2 + (g2 sigma)^2), the same for every flavor (a detector effect), applied as a
// migration matrix in ln|IP| (toys, fixed seed). sigma is tuned on the data: the IP3D 3t chi2 summed over the
// windows, scanned (argument < 0, default) or given in um. The joint fit's IP axis is smeared row by row in ptRel.
// Reference: the NOMINAL pp chain purity (bPuritySys_total_PFJets_pp.root, h_bPurity_nominal: ptRel, smeared
// templates, with its total systematic h_sysAbs_total) and the PYTHIA b fraction of the tagged jets.
// Figures: figures/bPurity/PFJets_pp/IP3D/{templates,fits_IP3D,fits_ptRel,purity}_pp.pdf
// Output:  rootFiles/bPurityResults/muonIP3DFit_PF_pp.root
// Usage, from src/plots/bPurity/:  root -l -b -q studyMuonIP3DFit_pp_PF.C      (sigma scanned; 'studyMuonIP3DFit_pp_PF.C(0)' = raw)
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TH3D.h"
#include "TObjArray.h"
#include "TFractionFitter.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TGraphErrors.h"
#include "TSystem.h"
#include "TRandom3.h"
#include <map>
#include "THStack.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

namespace ipfit {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *dataName = "rootFiles/scanningOuput/pp/pp_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-27.root";
const char *mcName = "rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-27.root";
const char *hIP = "h_muLnIP3D_recoJetPt_csvV2_inclRecoMuonTag_triggerOn", *hJ = "h_muptrel_muLnIP3D_recoJetPt_inclRecoMuonTag_triggerOn";
const int NF = 3; const char *flName[NF] = {"b", "c", "light"};
const std::vector<std::vector<const char*>> flMembers = {{"bJets", "bGSJets"}, {"cJets"}, {"uJets", "dJets", "sJets", "gJets"}};
const int colF[NF] = {kRed - 4, kGreen + 2, kBlue - 4};   // b, c, light (user, 2026-10-22)
const int NW = 6;
const double wLo[NW] = {60., 80., 100., 120., 150., 200.}, wHi[NW] = {80., 100., 120., 150., 200., 300.};
double ipSmear = 0.;   // cm, the IP resolution added to every PYTHIA template
const int NM = 4; const char *mName[NM] = {"IP3D 3t", "IP3D 2t", "ptRel 2t", "joint 3t"};
const char *mLabel[NM] = {"ln|IP_{3D}|, b / c / light free", "ln|IP_{3D}|, c / light at PYTHIA ratio", "#it{p}_{T}^{rel}, c / light at PYTHIA ratio (raw templates)", "#it{p}_{T}^{rel} #times ln|IP_{3D}|, b / c / light free"};

// migration matrix of ln|IP| bins for a resolution sigma (cm), cached per sigma: M[j][k] = P(bin j -> bin k)
std::map<int, std::vector<std::vector<double>>> migCache;
const std::vector<std::vector<double>>& migration(TAxis *ax, double sigma){
  const int key = (int) std::lround(sigma*1e7);   // 0.001 um
  auto it = migCache.find(key); if(it != migCache.end()) return it->second;
  const int n = ax->GetNbins(); std::vector<std::vector<double>> M(n + 2, std::vector<double>(n + 2, 0.));
  TRandom3 rng(12345); const int NT = 2000;
  for(int j = 1; j <= n; j++){
    for(int t = 0; t < NT; t++){
      const double ip = exp(ax->GetBinLowEdge(j) + rng.Rndm()*ax->GetBinWidth(j));
      const double a = ip + rng.Gaus(0., sigma), b = rng.Gaus(0., sigma), l = log(sqrt(a*a + b*b));
      int k = ax->FindBin(l); if(k < 1) k = 1; if(k > n) k = n;   // folded into the edge bins, as the scan does
      M[j][k] += 1./NT;
    }
  }
  return migCache[key] = M;
}
// smear the ln|IP| content of h (axis = its x axis) in place
void smearLnIP(TH1D *h, double sigma){
  if(sigma <= 0.) return;
  const auto &M = migration(h->GetXaxis(), sigma); const int n = h->GetNbinsX();
  std::vector<double> c(n + 2, 0.), e2(n + 2, 0.);
  for(int j = 1; j <= n; j++) for(int k = 1; k <= n; k++){ c[k] += M[j][k]*h->GetBinContent(j); e2[k] += M[j][k]*M[j][k]*pow(h->GetBinError(j), 2); }
  for(int k = 1; k <= n; k++){ h->SetBinContent(k, c[k]); h->SetBinError(k, sqrt(e2[k])); }
}
// 1D distribution of one observable in a jet-pT window: obs 0 = ln|IP| (IP map, all CSVv2), 1 = ptRel 0-5 GeV,
// 2 = joint ptRel x ln|IP| (IP rebinned by 4) flattened
TH1D* window(TFile *f, const std::vector<TString> &names, double lo, double hi, int obs, const char *id, double sigma = 0.){
  TH1D *out = nullptr;
  for(const TString &nm : names){
    TH3D *h = nullptr; f->GetObject(nm, h); if(!h){ printf("ERROR: missing %s\n", nm.Data()); return nullptr; }
    TH1D *p = nullptr;
    if(obs == 0){
      const int y1 = h->GetYaxis()->FindBin(lo + 1e-6), y2 = h->GetYaxis()->FindBin(hi - 1e-6);
      p = h->ProjectionX(Form("%s_p%s", id, nm.Data()), y1, y2, 0, -1, "e");
      smearLnIP(p, sigma);
    } else {
      const int z1 = h->GetZaxis()->FindBin(lo + 1e-6), z2 = h->GetZaxis()->FindBin(hi - 1e-6);
      h->GetZaxis()->SetRange(z1, z2);
      TH2D *xy = (TH2D*) ((TH2D*) h->Project3D("yx"))->Clone(Form("yx_%s_%s", id, nm.Data()));   // y = ln|IP|, x = ptRel
      xy->SetDirectory(nullptr);
      h->GetZaxis()->SetRange(0, 0);
      if(obs == 1) p = xy->ProjectionX(Form("%s_p%s", id, nm.Data()), 0, -1, "e");
      else {
        if(sigma > 0.) for(int i = 1; i <= xy->GetNbinsX(); i++){   // smear the IP axis in each ptRel row
          TH1D *row = xy->ProjectionY(Form("%s_row%d", id, i), i, i, "e"); row->SetDirectory(nullptr); smearLnIP(row, sigma);
          for(int j = 1; j <= xy->GetNbinsY(); j++){ xy->SetBinContent(i, j, row->GetBinContent(j)); xy->SetBinError(i, j, row->GetBinError(j)); }
          delete row;
        }
        xy->RebinY(4);
        const int nx = xy->GetNbinsX(), ny = xy->GetNbinsY();
        p = new TH1D(Form("%s_p%s", id, nm.Data()), "", nx*ny, 0., nx*ny); p->Sumw2();
        for(int i = 1; i <= nx; i++) for(int j = 1; j <= ny; j++){ const int k = (j - 1)*nx + i; p->SetBinContent(k, xy->GetBinContent(i, j)); p->SetBinError(k, xy->GetBinError(i, j)); }
      }
      delete xy;
    }
    p->SetDirectory(nullptr);
    if(!out){ out = (TH1D*) p->Clone(id); out->SetDirectory(nullptr); out->Reset(); }
    out->Add(p); delete p;
  }
  return out;
}
std::vector<TString> mcNames(const char *h, int F){ std::vector<TString> v; for(const char *fl : flMembers[F]) v.push_back(Form("%s_%s", h, fl)); return v; }

// effective-entry version of a weighted template (TFractionFitter treats template bins as Poisson counts)
TH1D* effCounts(const TH1D *h, const char *id){
  TH1D *e = (TH1D*) h->Clone(id); e->SetDirectory(nullptr);
  double s = 0., s2 = 0.; for(int j = 1; j <= h->GetNbinsX(); j++){ s += h->GetBinContent(j); s2 += pow(h->GetBinError(j), 2); }
  const double k = s2 > 0. ? s/s2 : 1.;   // global entries-per-weight
  for(int j = 1; j <= e->GetNbinsX(); j++){ e->SetBinContent(j, TMath::Max(0., h->GetBinContent(j))*k); e->SetBinError(j, sqrt(TMath::Max(0., h->GetBinContent(j))*k)); }
  return e;
}

struct Fit { bool ok = false; double pur = 0., epur = 0., frac[NF] = {}, efrac[NF] = {}, chi2 = 0.; int ndf = 0; TH1D *pred[NF] = {}; };
// fit data d with templates t (nT = 2 or 3); for nT = 2 the second template is c + light; purity = b fraction
Fit doFit(TH1D *d, std::vector<TH1D*> t, const char *id){
  Fit R; const int nT = (int) t.size();
  TObjArray *arr = new TObjArray(nT);
  for(int k = 0; k < nT; k++) arr->Add(effCounts(t[k], Form("%s_eff%d", id, k)));
  TFractionFitter ff(d, arr, "Q");
  for(int k = 0; k < nT; k++) ff.Constrain(k, 0., 1.);
  int nUsed = 0; for(int j = 1; j <= d->GetNbinsX(); j++) if(d->GetBinContent(j) > 0. || t[0]->GetBinContent(j) > 0.) nUsed++;
  const int st = ff.Fit();
  if(st != 0){ printf("  %s: fit status %d\n", id, st); }
  R.ok = st == 0;
  for(int k = 0; k < nT; k++){ double v, e; ff.GetResult(k, v, e); R.frac[k] = v; R.efrac[k] = e; }
  R.pur = R.frac[0]; R.epur = R.efrac[0];
  R.chi2 = ff.GetChisquare(); R.ndf = ff.GetNDF();
  // predictions per component, normalized to the data
  const double nd = d->Integral();
  for(int k = 0; k < nT; k++){
    TH1D *p = (TH1D*) ff.GetMCPrediction(k);
    TH1D *c = (TH1D*) (p ? p : t[k])->Clone(Form("%s_pred%d", id, k)); c->SetDirectory(nullptr);
    if(c->Integral() > 0.) c->Scale(R.frac[k]*nd/c->Integral());
    R.pred[k] = c;
  }
  return R;
}
} // namespace ipfit

void studyMuonIP3DFit_pp_PF(double sigmaUm = -1.){
  using namespace ipfit;
  initPlotStyle();
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
  // ---- IP resolution: scan sigma on the IP3D 3t fit (chi2 summed over the windows)
  const int NS = 9; const double sScan[NS] = {0., 5., 10., 15., 20., 25., 30., 40., 50.};   // um
  double chiS[NS] = {}, chiSW[NS][6] = {}, purSW[NS][6] = {};
  double sigBest = sigmaUm;
  if(sigmaUm < 0.){
    printf("\nIP-resolution scan (IP3D 3t fit): sigma [um] | chi2 per window (ndf 45) | sum | b purity per window\n");
    TFile *fD0 = fD;
    for(int k = 0; k < NS; k++){
      for(int w = 0; w < NW; w++){
        TH1D *d = window(fD0, {hIP}, wLo[w], wHi[w], 0, Form("sd%d_%d", k, w)), *t[NF];
        for(int F = 0; F < NF; F++) t[F] = window(fM, mcNames(hIP, F), wLo[w], wHi[w], 0, Form("st%d_%d_%d", k, w, F), sScan[k]*1e-4);
        Fit r = doFit(d, {t[0], t[1], t[2]}, Form("S%d_%d", k, w));
        chiSW[k][w] = r.chi2; purSW[k][w] = r.pur; chiS[k] += r.chi2;
      }
      printf("  %4.0f |", sScan[k]); for(int w = 0; w < NW; w++) printf(" %6.0f", chiSW[k][w]); printf(" | %6.0f |", chiS[k]); for(int w = 0; w < NW; w++) printf(" %.3f", purSW[k][w]); printf("\n");
    }
    int kb = 0; for(int k = 1; k < NS; k++) if(chiS[k] < chiS[kb]) kb = k;
    sigBest = sScan[kb];
    if(kb > 0 && kb < NS - 1){   // parabola through the minimum and its neighbours
      const double x0 = sScan[kb-1], x1 = sScan[kb], x2 = sScan[kb+1], y0 = chiS[kb-1], y1 = chiS[kb], y2 = chiS[kb+1];
      const double den = (x0 - x1)*(x0 - x2)*(x1 - x2), A = (x2*(y1 - y0) + x1*(y0 - y2) + x0*(y2 - y1))/den, B = (x2*x2*(y0 - y1) + x1*x1*(y2 - y0) + x0*x0*(y1 - y2))/den;
      if(A > 0.) sigBest = -B/(2.*A);
    }
    printf("  best sigma %.1f um (grid minimum %.0f um)\n", sigBest, sScan[kb]);
  }
  ipSmear = sigBest*1e-4;
  printf("\nIP templates smeared with sigma = %.1f um\n", sigBest);
  TFile *fN = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp.root", repo));
  if(!fD || !fM || !fN){ printf("ERROR: inputs\n"); return; }
  TH1 *hNom = (TH1*) fN->Get("h_bPurity_nominal"), *hNomSys = (TH1*) fN->Get("h_sysAbs_total");
  const TString figDir = Form("%s/figures/bPurity/PFJets_pp/IP3D/", repo); gSystem->mkdir(figDir, true);

  TH1D *dI[NW], *dP[NW], *dJ[NW], *tI[NW][NF], *tP[NW][NF], *tJ[NW][NF];
  Fit R[NM][NW]; double truth[NW], sepI[NW], sepP[NW];
  for(int w = 0; w < NW; w++){
    const double lo = wLo[w], hi = wHi[w];
    dI[w] = window(fD, {hIP}, lo, hi, 0, Form("dI%d", w)); dP[w] = window(fD, {hJ}, lo, hi, 1, Form("dP%d", w)); dJ[w] = window(fD, {hJ}, lo, hi, 2, Form("dJ%d", w));
    for(int F = 0; F < NF; F++){
      tI[w][F] = window(fM, mcNames(hIP, F), lo, hi, 0, Form("tI%d_%d", w, F), ipSmear);
      tP[w][F] = window(fM, mcNames(hJ, F), lo, hi, 1, Form("tP%d_%d", w, F));
      tJ[w][F] = window(fM, mcNames(hJ, F), lo, hi, 2, Form("tJ%d_%d", w, F), ipSmear);
      if(!tI[w][F] || !tP[w][F] || !tJ[w][F]) return;
    }
    if(!dI[w] || !dP[w] || !dJ[w]) return;
    const double nb = tI[w][0]->Integral(), nc = tI[w][1]->Integral(), nl = tI[w][2]->Integral();
    truth[w] = nb/(nb + nc + nl);
    // c + light at the PYTHIA ratio
    TH1D *clI = (TH1D*) tI[w][1]->Clone(Form("clI%d", w)); clI->Add(tI[w][2]);
    TH1D *clP = (TH1D*) tP[w][1]->Clone(Form("clP%d", w)); clP->Add(tP[w][2]);
    // separation b vs c+light: 1/2 sum (p_b - p_cl)^2 / (p_b + p_cl), shapes normalized
    auto sep = [](TH1D *a, TH1D *b){ double s = 0., na = a->Integral(), nb = b->Integral(); for(int j = 1; j <= a->GetNbinsX(); j++){ const double x = a->GetBinContent(j)/na, y = b->GetBinContent(j)/nb; if(x + y > 0.) s += 0.5*(x - y)*(x - y)/(x + y); } return s; };
    sepI[w] = sep(tI[w][0], clI); sepP[w] = sep(tP[w][0], clP);
    R[0][w] = doFit(dI[w], {tI[w][0], tI[w][1], tI[w][2]}, Form("I3_%d", w));
    R[1][w] = doFit(dI[w], {tI[w][0], clI}, Form("I2_%d", w));
    R[2][w] = doFit(dP[w], {tP[w][0], clP}, Form("P2_%d", w));
    R[3][w] = doFit(dJ[w], {tJ[w][0], tJ[w][1], tJ[w][2]}, Form("J3_%d", w));
  }
  printf("\npp PF, muon-tagged jets: b purity by method (chi2/ndf), separation b vs c+light (0 = none, 1 = disjoint)\n");
  printf("  window   | data jets | PYTHIA b | nominal (ptRel, chain) | IP3D 3t              | IP3D 2t              | ptRel 2t (raw)       | joint 3t             | sep IP / ptRel | IP3D 3t c, light\n");
  for(int w = 0; w < NW; w++){
    const double x = 0.5*(wLo[w] + wHi[w]); const int b = hNom->FindBin(x);
    const bool inNom = x > hNom->GetXaxis()->GetXmin() && hNom->GetBinContent(b) > 0.;
    printf("  %3.0f-%3.0f  | %9.0f | %.3f    | ", wLo[w], wHi[w], dI[w]->Integral(), truth[w]);
    if(inNom) printf("%.3f +- %.3f (sys)     | ", hNom->GetBinContent(b), hNomSys ? hNomSys->GetBinContent(hNomSys->FindBin(x)) : 0.); else printf("      -                | ");
    for(int m = 0; m < NM; m++) printf("%.3f+-%.3f %5.0f/%-3d%s| ", R[m][w].pur, R[m][w].epur, R[m][w].chi2, R[m][w].ndf, R[m][w].ok ? " " : "!");
    printf("%.3f / %.3f  | %.3f %.3f\n", sepI[w], sepP[w], R[0][w].frac[1], R[0][w].frac[2]);
  }

  // ---- templates: ln|IP| and ptRel shapes per flavor with the data, per window (2 rows x NW)
  {
    TCanvas *cv = new TCanvas("cvT", "", 2600, 1150);
    GridPads g = makeGridPads(cv, NW, 2, 0.06, 0.01, 0.15, 0.10);
    for(int w = 0; w < NW; w++) for(int row = 0; row < 2; row++){
      g.at(w, row)->cd();
      TH1D *d = (TH1D*) (row == 0 ? dI[w] : dP[w])->Clone(Form("tdn%d_%d", w, row)); d->Scale(1./d->Integral());
      double ymax = d->GetMaximum();
      TH1D *s[NF]; for(int F = 0; F < NF; F++){ s[F] = (TH1D*) (row == 0 ? tI[w][F] : tP[w][F])->Clone(Form("tsn%d_%d_%d", w, row, F)); s[F]->Scale(1./s[F]->Integral()); ymax = TMath::Max(ymax, s[F]->GetMaximum()); }
      TH1F *fr = gPad->DrawFrame(row == 0 ? -10. : 0., 0., row == 0 ? 0. : 5., 1.25*ymax); g.styleFrame(fr, w, row, 0.055);
      fr->GetYaxis()->SetLabelSize(w == 0 ? 0.055 : 0.);
      for(int F = 0; F < NF; F++){ s[F]->SetLineColor(colF[F]); s[F]->SetLineWidth(4); s[F]->Draw("HIST SAME"); }
      styleH(d, hexData, markFilledCircle, 1.4); d->SetLineWidth(2); d->Draw("E1 X0 SAME");
      gPad->RedrawAxis();
      if(row == 0) g.text(w, row, 0.10, Form("%.0f-%.0f GeV", wLo[w], wHi[w]), 0.065, 62);
      g.text(w, row, row == 0 ? 0.20 : 0.10, Form("separation %.2f", row == 0 ? sepI[w] : sepP[w]), 0.050);
      if(w == 0 && row == 0){ cv->cd(); TLegend *lg = makeLegend(0.30, 0.905, 0.80, 0.945, 0.030); lg->SetNColumns(4); lg->AddEntry(d, "data", "pe");
        for(int F = 0; F < NF; F++) lg->AddEntry(s[F], Form("PYTHIA %s", flName[F]), "l"); lg->Draw(); }
    }
    cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.030); a.SetTextAlign(31);
    const double yS = g.bm + 0.5*(1. - g.bm - g.tm);
    a.DrawLatex(1. - 0.01, yS + 0.012, "muon ln(|IP_{3D}| [cm])"); a.DrawLatex(1. - 0.01, 0.06, "muon #it{p}_{T}^{rel} (GeV)");
    a.SetTextAngle(90); a.DrawLatex(0.015, 1. - g.tm, "normalized");
    g.cmsLabel(cv, "Internal", "pp 5.02 TeV, muon-tagged PF jets, separation = #frac{1}{2}#Sigma(p_{b}-p_{c+l})^{2}/(p_{b}+p_{c+l})", 1.1);
    savePdfTight(cv, figDir + "templates_pp.pdf");
  }
  // ---- fits: IP3D 3t (top) and ptRel 2t (bottom) per window, fit / data below each
  auto drawFits = [&](int mTop, TH1D **dTop, int mBot, TH1D **dBot, const char *out, const char *xTop, const char *xBot){
    TCanvas *cv = new TCanvas(Form("cvF_%s", out), "", 2600, 1500);
    const double lm = 0.06, rm = 0.01, bm = 0.08, tm = 0.10, iw = (1. - lm - rm)/NW, gap = 0.06, rowH = (1. - bm - tm - gap)/2.;
    for(int row = 0; row < 2; row++){
      const int m = row == 0 ? mTop : mBot; TH1D **dd = row == 0 ? dTop : dBot;
      const double yTop = 1. - tm - row*(rowH + gap), yMid = yTop - 0.72*rowH, yBot = yTop - rowH;
      for(int w = 0; w < NW; w++){
        const double x1 = w == 0 ? 0. : lm + w*iw, x2 = w == NW - 1 ? 1. : lm + (w + 1)*iw, pw = x2 - x1, lM = w == 0 ? lm/pw : 0., rM = w == NW - 1 ? rm/pw : 0.;
        const bool isIP = TString(mName[m]).BeginsWith("IP");
        const double xlo = isIP ? -10. : 0., xhi = isIP ? 0. : 5.;
        cv->cd(); TPad *pt = new TPad(Form("pf_%s_%d_%d", out, row, w), "", x1, yMid, x2, yTop); pt->Draw(); pt->cd();
        pt->SetLeftMargin(lM); pt->SetRightMargin(rM); pt->SetTopMargin(0.); pt->SetBottomMargin(0.); pt->SetTicks(1, 1);
        const double nd = dd[w]->Integral();
        TH1D *d = (TH1D*) dd[w]->Clone(Form("fd_%s_%d_%d", out, row, w)); d->Scale(1./nd);
        THStack *st = new THStack(Form("fs_%s_%d_%d", out, row, w), "");
        const int nT = TString(mName[m]).Contains("3t") ? 3 : 2;
        TH1D *tot = nullptr;
        for(int k = nT - 1; k >= 0; k--){ TH1D *c = (TH1D*) R[m][w].pred[k]->Clone(Form("fc_%s_%d_%d_%d", out, row, w, k)); c->Scale(1./nd);
          const int col = nT == 3 ? colF[k] : (k == 0 ? colF[0] : kAzure - 9); c->SetFillColor(col); c->SetLineColor(col); st->Add(c);
          if(!tot){ tot = (TH1D*) c->Clone(Form("ft_%s_%d_%d", out, row, w)); } else tot->Add(c); }
        TH1F *fr = gPad->DrawFrame(xlo, 0., xhi, 1.30*TMath::Max(d->GetMaximum(), tot->GetMaximum()));
        fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(w == 0 ? 0.045/(yTop - yMid)*0.30 : 0.); fr->GetYaxis()->SetNdivisions(505);
        st->Draw("HIST SAME"); styleH(d, hexData, markFilledCircle, 1.3); d->SetLineWidth(2); d->Draw("E1 X0 SAME"); gPad->RedrawAxis();
        TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextAlign(13); la.SetTextSize(0.016/(yTop - yMid));
        la.DrawLatex(lM + 0.05, 0.93, Form("%.0f-%.0f GeV", wLo[w], wHi[w]));
        la.SetTextSize(0.014/(yTop - yMid)); la.DrawLatex(lM + 0.05, 0.80, Form("#it{P}_{b} = %.2f #pm %.2f", R[m][w].pur, R[m][w].epur));
        la.DrawLatex(lM + 0.05, 0.69, Form("#chi^{2}/ndf = %.0f/%d", R[m][w].chi2, R[m][w].ndf));
        cv->cd(); TPad *pb = new TPad(Form("pr_%s_%d_%d", out, row, w), "", x1, yBot, x2, yMid); pb->Draw(); pb->cd();
        pb->SetLeftMargin(lM); pb->SetRightMargin(rM); pb->SetTopMargin(0.); pb->SetBottomMargin(0.); pb->SetTicks(1, 1);
        TH1F *f2 = gPad->DrawFrame(xlo, 0.4, xhi, 1.6); f2->GetYaxis()->SetNdivisions(503);
        f2->GetYaxis()->SetLabelSize(w == 0 ? 0.040/(yMid - yBot)*0.30 : 0.); f2->GetXaxis()->SetLabelSize(0.040/(yMid - yBot)*0.30); f2->GetXaxis()->SetLabelOffset(0.03);
        if(w != NW - 1) f2->GetXaxis()->ChangeLabel(-1, -1, 0.);
        TLine *u = new TLine(xlo, 1., xhi, 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
        TGraphErrors *q = new TGraphErrors();
        for(int j = 1; j <= d->GetNbinsX(); j++){ const double x = d->GetBinCenter(j), v = d->GetBinContent(j); if(x < xlo || x > xhi || v <= 0.) continue;
          q->SetPoint(q->GetN(), x, tot->GetBinContent(j)/v); q->SetPointError(q->GetN() - 1, 0., tot->GetBinContent(j)/v*d->GetBinError(j)/v); }
        q->SetMarkerStyle(markFilledCircle); q->SetMarkerSize(1.2); q->SetLineWidth(2); q->Draw("PZ SAME"); gPad->RedrawAxis();
      }
      cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.024); a.SetTextAlign(31);
      a.DrawLatex(1. - rm, yBot - 0.045, row == 0 ? xTop : xBot);
      a.SetTextAlign(11); a.SetTextFont(62); a.DrawLatex(lm, yTop + 0.008, mLabel[m]);
    }
    cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.024); a.SetTextAngle(90); a.SetTextAlign(33);
    a.DrawLatex(0.004, 1. - tm, "fraction of jets per bin  (fit / data below each)");
    TLegend *lg = makeLegend(0.40, 1. - tm + 0.04, 0.99, 1. - tm + 0.075, 0.024); lg->SetNColumns(5);
    TH1D *k0 = new TH1D(Form("k0%s", out), "", 1, 0, 1); styleH(k0, hexData, markFilledCircle, 1.3); lg->AddEntry(k0, "data", "pe");
    for(int F = 0; F < NF; F++){ TH1D *k = new TH1D(Form("k%d%s", F + 1, out), "", 1, 0, 1); k->SetFillColor(colF[F]); k->SetLineColor(colF[F]); lg->AddEntry(k, flName[F], "f"); }
    TH1D *k4 = new TH1D(Form("k4%s", out), "", 1, 0, 1); k4->SetFillColor(kAzure - 9); k4->SetLineColor(kAzure - 9); lg->AddEntry(k4, "c + light", "f"); lg->Draw();
    a.SetTextAngle(0); a.SetTextAlign(11); a.SetTextFont(61); a.SetTextSize(0.032); a.DrawLatex(lm, 1. - tm + 0.045, "CMS"); a.SetTextFont(52); a.SetTextSize(0.026); a.DrawLatex(lm + 0.045, 1. - tm + 0.045, "Internal");
    savePdfTight(cv, figDir + out);
  };
  drawFits(0, dI, 1, dI, "fits_IP3D_pp.pdf", "muon ln(|IP_{3D}| [cm])", "muon ln(|IP_{3D}| [cm])");
  drawFits(2, dP, 0, dI, "fits_ptRelVsIP3D_pp.pdf", "muon #it{p}_{T}^{rel} (GeV)", "muon ln(|IP_{3D}| [cm])");

  // ---- purity vs jet pT: the four fits, the nominal (with its systematic) and PYTHIA
  {
    TCanvas *cv = new TCanvas("cvP", "", 1500, 1100); cv->SetLeftMargin(0.13); cv->SetBottomMargin(0.13); cv->SetRightMargin(0.03); cv->SetTopMargin(0.08);
    TH1F *fr = cv->DrawFrame(60., 0., 300., 1.25); fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); fr->GetYaxis()->SetTitle("b purity of muon-tagged jets");
    TGraphErrors *gN = new TGraphErrors(), *gNs = new TGraphErrors();
    for(int b = 1; b <= hNom->GetNbinsX(); b++){ const double x = hNom->GetBinCenter(b), v = hNom->GetBinContent(b); if(x < 60. || x > 300. || v <= 0.) continue;
      gN->SetPoint(gN->GetN(), x, v); gN->SetPointError(gN->GetN() - 1, 0., hNom->GetBinError(b));
      const double sa = hNomSys ? hNomSys->GetBinContent(hNomSys->FindBin(x)) : 0.; gNs->SetPoint(gNs->GetN(), x, v); gNs->SetPointError(gNs->GetN() - 1, 0.5*hNom->GetBinWidth(b), sa); }
    gNs->SetFillColorAlpha(kGray + 1, 0.45); gNs->SetLineWidth(0); gNs->Draw("2 SAME");
    gN->SetMarkerStyle(24); gN->SetMarkerSize(2.4); gN->SetLineWidth(3); gN->Draw("PZ SAME");
    TH1D *hT = new TH1D("hTruth", "", NW, 0, 1); TGraph *gT = new TGraph(); for(int w = 0; w < NW; w++){ gT->SetPoint(w, wLo[w], truth[w]); gT->SetPoint(gT->GetN(), wHi[w], truth[w]); }
    (void) hT; gT->SetLineColor(kGray + 2); gT->SetLineStyle(7); gT->SetLineWidth(4); gT->Draw("L SAME");
    const char *hexM[NM] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]}; const int markM[NM] = {markFilledCircle, markFilledSquare, markFilledDiamond, 34};
    TLegend *lg = makeLegend(0.15, 0.70, 0.95, 0.91, 0.030); lg->SetNColumns(2);
    TGraphErrors *gM[NM];
    for(int m = 0; m < NM; m++){ gM[m] = new TGraphErrors();
      for(int w = 0; w < NW; w++){ gM[m]->SetPoint(w, 0.5*(wLo[w] + wHi[w]), R[m][w].pur); gM[m]->SetPointError(w, 0., R[m][w].epur); }
      const int c = TColor::GetColor(hexM[m]); gM[m]->SetMarkerColor(c); gM[m]->SetLineColor(c); gM[m]->SetMarkerStyle(markM[m]); gM[m]->SetMarkerSize(2.2); gM[m]->SetLineWidth(3); gM[m]->Draw("PZ SAME");
      lg->AddEntry(gM[m], mLabel[m], "pe"); }
    lg->AddEntry(gN, "nominal (#it{p}_{T}^{rel}, smeared templates) #pm syst.", "pe"); lg->AddEntry(gT, "PYTHIA b fraction (tagged jets)", "l"); lg->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(61); a.SetTextSize(0.045); a.DrawLatex(0.13, 0.935, "CMS"); a.SetTextFont(52); a.SetTextSize(0.036); a.DrawLatex(0.235, 0.935, "Internal");
    a.SetTextFont(42); a.SetTextAlign(31); a.DrawLatex(0.97, 0.935, "pp 5.02 TeV, muon-tagged PF jets");
    savePdfTight(cv, figDir + "purity_pp.pdf");
  }
  TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/muonIP3DFit_PF_pp.root", repo), "RECREATE");
  double ed[NW + 1]; for(int w = 0; w < NW; w++) ed[w] = wLo[w]; ed[NW] = wHi[NW - 1];
  for(int m = 0; m < NM; m++){ TString n = mName[m]; n.ReplaceAll(" ", "_"); TH1D *h = new TH1D("h_bPurity_" + n, mLabel[m], NW, ed);
    for(int w = 0; w < NW; w++){ h->SetBinContent(w + 1, R[m][w].pur); h->SetBinError(w + 1, R[m][w].epur); } h->Write(); }
  TH1D *ht = new TH1D("h_bFraction_PYTHIA", "", NW, ed); for(int w = 0; w < NW; w++) ht->SetBinContent(w + 1, truth[w]); ht->Write();
  fo->Close();
  printf("\nfigures in %s\n", figDir.Data());
}
