// Jet-axis smearing for the pp CALO-jet ptRel templates: measure sigma from pp
// data, then refit the b purity with the smeared templates.
//
// PYTHIA's reco jet axis is too good: the muon-jet DeltaR is narrower in
// PYTHIA than in pp data (calo jets: mean 0.063 vs 0.069 at 80-200 GeV). The
// fix, as in the 2025 PF-jet study (sigma = 0.005, tuned on the leading-track
// DeltaR, PYTHIA_jetTrkMax_scan.C), is to Gaussian-smear the reco jet axis by
// sigma in eta and in phi. That PF value does not carry over to calo jets, so
// sigma is measured again here, two independent ways:
//
//   DeltaR  shape chi2 of the muon-jet DeltaR, pp data vs PYTHIA (T0), with
//           the PYTHIA DeltaR smeared here and its b and light+c parts mixed
//           at the purity fitted to the data at the same sigma (mixedDR). An isotropic Gaussian
//           offset of the axis moves DeltaR -> |DeltaR_vec + delta|, which
//           depends only on |DeltaR_vec| and sigma (a Rice distribution), so
//           the 1D histogram can be smeared exactly by sampling. Compared over
//           DeltaR < dRCmpMax: jets that a smeared axis would pull in from
//           beyond the 0.4 tag cone are not in the histogram, so the edge is
//           left out.
//   ptRel   chi2 of the 2-template (natural bGS) fit to pp data with every
//           template taken from the axis-smeared scan at each grid sigma.
//           The b fraction floats, so this measures the shape only.
//
// Each gives chi2(sigma) per jet-pT window and summed over the reported
// windows; sigma is the minimum of a parabola through the grid minimum and its
// neighbours, its error the Delta chi2 = 1 half-width.
//
// Then the purity is refitted (2tpl natural GS, 2tpl GS+0.175, 3tpl free GS)
// with the templates at the DeltaR-measured sigma, against sigma = 0 from the
// same file.
//
// Figures (PDF) in figures/bPurity/caloJets_pp/axisSmear/:
//   chi2VsSigma_dR.pdf, chi2VsSigma_ptRel.pdf   per window and summed
//   muJetDR_jetPt<lo>-<hi>.pdf                 data vs PYTHIA at 0 and sigma
//   bPurity_vsJetPt_axisSmear.pdf              purity, sigma = 0 vs smeared
//
// Usage: root -l -b -q plotAxisSmearTune_caloJets_pp.C
// Run from: src/plots/bPurity/

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TLatex.h"
#include "TLine.h"
#include "TRandom3.h"
#include "TSystem.h"
#include "TColor.h"
#include "RooMsgService.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/functions/caloJetBPurityFit_pp.h"

const char *figDirAS = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bPurity/caloJets_pp/axisSmear";

const double dRCmpMax = 0.30;      // DeltaR comparison range (tag cone is 0.4)
const int    dRRebin  = 4;         // 0.0025 -> 0.01 bins
const int    NSigFine = 17;        // DeltaR scan: 0 .. 0.04 in 0.0025
const double sigFineStep = 0.0025;
const int    NSample  = 400;       // samples per DeltaR bin

// one fixed set of unit draws, reused for every sigma, so chi2(sigma) is smooth
struct UnitDraws { double u[NSample], th[NSample], z1[NSample], z2[NSample]; };
UnitDraws makeDraws()
{
  UnitDraws d; TRandom3 r(4357);
  for(int s = 0; s < NSample; s++){ d.u[s] = r.Uniform(); d.th[s] = r.Uniform(0., TMath::TwoPi()); d.z1[s] = r.Gaus(); d.z2[s] = r.Gaus(); }
  return d;
}

// DeltaR histogram with the axis smeared by sigma (eta and phi). Bin errors
// keep the relative MC error of the unsmeared bin the entries came from.
TH1D* smearDR(TH1D *h, double sigma, const UnitDraws &d, const char *name)
{
  TH1D *o = (TH1D*) h->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  TH1D *e2 = (TH1D*) h->Clone(Form("%s_e2", name)); e2->Reset();
  for(int i = 1; i <= h->GetNbinsX(); i++){
    double w = h->GetBinContent(i); if(w <= 0.) continue;
    double rel = h->GetBinError(i)/w;
    double lo = h->GetXaxis()->GetBinLowEdge(i), wd = h->GetXaxis()->GetBinWidth(i);
    for(int s = 0; s < NSample; s++){
      double r = lo + d.u[s]*wd;
      double x = r*cos(d.th[s]) + sigma*d.z1[s], y = r*sin(d.th[s]) + sigma*d.z2[s];
      int j = o->FindBin(sqrt(x*x + y*y));
      o->AddBinContent(j, w/NSample);
      e2->AddBinContent(j, pow(rel*w/NSample, 2)*NSample);   // fully correlated within a source bin
    }
  }
  for(int j = 1; j <= o->GetNbinsX(); j++) o->SetBinError(j, sqrt(e2->GetBinContent(j)));
  delete e2;
  return o;
}

TH1D* projDR(TFile *f, const char *name, double lo, double hi, const char *out)
{
  TH2D *H = nullptr; f->GetObject(name, H);
  if(!H){ printf("ERROR: missing %s\n", name); return nullptr; }
  TH1D *p = H->ProjectionX(out, H->GetYaxis()->FindBin(lo + 1e-6), H->GetYaxis()->FindBin(hi - 1e-6));
  p->SetDirectory(nullptr);
  return p;
}

// PYTHIA DeltaR at axis sigma, b and light+c mixed at the b purity fitted to
// the data with the templates at the same sigma (2 templates, natural bGS).
// PYTHIA's own flavor mix is not the data's (fitted purity ~0.5 against a
// truth ~0.4 at 80-200 GeV), and b muons sit at larger DeltaR, so the
// all-flavor DeltaR would read part of the flavor difference as smearing.
// fbOut (optional) returns the purity used.
TH1D* mixedDR(TH1D *data05, double lo, double hi, double sigma, const UnitDraws &d, const char *name, double *fbOut = nullptr)
{
  Tpl t = buildTemplates(nullptr, lo, hi, 1.0, 0, sigma);
  double fb = doFit(data05, {bWithGS(t, t.fGSnat), t.lc}).fb;
  if(fbOut) *fbOut = fb;
  const char *hn = "h_muJetDr_recoJetPt_%sJets_T0";
  auto P = [&](const char *fl){ return projDR(ppSmearFile(), Form(hn, fl), lo, hi, Form("mx%d", uidP++)); };
  TH1D *b = P("b"); b->Add(P("bGS"));                    // natural bGS share
  TH1D *l = P("c"); for(const char *fl : {"u", "d", "s", "g"}) l->Add(P(fl));   // c at MC truth
  TH1D *bs = smearDR(b, sigma, d, Form("%s_b", name)), *ls = smearDR(l, sigma, d, Form("%s_l", name));
  // fractions are of all jets with 0 < ptRel < 5 GeV, i.e. of the whole sample
  bs->Scale(fb/bs->Integral()); ls->Scale((1. - fb)/ls->Integral());
  bs->Add(ls); bs->SetName(name);
  delete b; delete l; delete ls;
  return bs;
}

// shape chi2 over DeltaR < dRCmpMax, both normalised there, both errors
double dRChi2(TH1D *data, TH1D *mc)
{
  TH1D *a = (TH1D*) data->Rebin(dRRebin, Form("ra%d", uidP++)), *b = (TH1D*) mc->Rebin(dRRebin, Form("rb%d", uidP++));
  int n = a->FindBin(dRCmpMax - 1e-6);
  double na = a->Integral(1, n), nb = b->Integral(1, n), c2 = 0.;
  for(int i = 1; i <= n; i++){
    double x = a->GetBinContent(i)/na, y = b->GetBinContent(i)/nb;
    double e2 = pow(a->GetBinError(i)/na, 2) + pow(b->GetBinError(i)/nb, 2);
    if(e2 > 0.) c2 += (x - y)*(x - y)/e2;
  }
  delete a; delete b;
  return c2;
}

// parabola through the minimum of y[] on grid x[] and its neighbours:
// minimum (clamped to the neighbours) and Delta chi2 = 1 half-width
void parabolaMinGrid(int n, const double *x, const double *y, double &xm, double &err)
{
  int kb = 0; for(int k = 1; k < n; k++) if(y[k] < y[kb]) kb = k;
  xm = x[kb]; err = 0.;
  if(kb == 0 || kb == n-1) return;
  double x0 = x[kb-1], x1 = x[kb], x2 = x[kb+1], y0 = y[kb-1], y1 = y[kb], y2 = y[kb+1];
  double den = (x0 - x1)*(x0 - x2)*(x1 - x2);
  double A = (x2*(y1 - y0) + x1*(y0 - y2) + x0*(y2 - y1))/den;
  double B = (x2*x2*(y0 - y1) + x1*x1*(y2 - y0) + x0*x0*(y1 - y2))/den;
  if(A > 0.){ xm = TMath::Min(TMath::Max(-B/(2.*A), x0), x2); err = 1./sqrt(A); }
}

// chi2 vs sigma: one curve per reported window (min-subtracted) plus the sum
void drawChi2(const char *pdf, const char *title, int n, const double *sig,
              std::vector<std::vector<double>> &chi, std::vector<int> &win, double sBest, double eBest)
{
  TCanvas *c = new TCanvas(Form("cc%d", uidP++), "", 800, 700);
  c->SetLeftMargin(0.14); c->SetBottomMargin(0.13); c->SetRightMargin(0.07); c->SetTopMargin(0.06);
  std::vector<double> sum(n, 0.);
  double ymax = 0.;
  for(auto &v : chi){
    double m = *std::min_element(v.begin(), v.end());
    for(int k = 0; k < n; k++){ sum[k] += v[k]; ymax = TMath::Max(ymax, v[k] - m); }
  }
  double ms = *std::min_element(sum.begin(), sum.end());
  for(int k = 0; k < n; k++) ymax = TMath::Max(ymax, sum[k] - ms);
  ymax = TMath::Min(ymax, 60.);
  TH1F *fr = c->DrawFrame(sig[0], 0., sig[n-1], 1.25*ymax);
  fr->GetXaxis()->SetTitle("jet-axis smearing #sigma (#eta and #phi)");
  fr->GetYaxis()->SetTitle("#chi^{2} #minus #chi^{2}_{min}");
  fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.048);
  fr->GetXaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetLabelSize(0.040);
  fr->GetXaxis()->SetNdivisions(505);
  TLegend *leg = makeLegend(0.55, 0.60, 0.95, 0.92, 0.030);
  const int marks[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle};
  for(size_t w = 0; w < chi.size(); w++){
    double m = *std::min_element(chi[w].begin(), chi[w].end());
    TGraph *g = new TGraph(n);
    for(int k = 0; k < n; k++) g->SetPoint(k, sig[k], chi[w][k] - m);
    int col = TColor::GetColor(okabeHex[(w % 7) + 1]);
    g->SetLineColor(col); g->SetMarkerColor(col); g->SetMarkerStyle(marks[w % 4]); g->SetLineWidth(2);
    g->Draw("LP same");
    leg->AddEntry(g, Form("%.0f-%.0f GeV", ptEdges[win[w]], ptEdges[win[w]+1]), "lp");
  }
  TGraph *gs = new TGraph(n);
  for(int k = 0; k < n; k++) gs->SetPoint(k, sig[k], sum[k] - ms);
  gs->SetLineColor(kBlack); gs->SetLineWidth(4); gs->SetMarkerStyle(markFilledCircle); gs->SetMarkerColor(kBlack);
  gs->Draw("LP same");
  leg->AddEntry(gs, "sum of windows", "lp");
  TLine *l = new TLine(sBest, 0., sBest, 1.25*ymax); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
  leg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.038);
  la.DrawLatex(0.18, 0.87, "pp 5.02 TeV, calo jets");
  la.SetTextSize(0.032);
  la.DrawLatex(0.18, 0.82, title);
  la.DrawLatex(0.18, 0.77, Form("sum: #sigma = %.4f #pm %.4f", sBest, eBest));
  savePdfTight(c, pdf);
  delete c;
}

void plotAxisSmearTune_caloJets_pp()
{
  initPlotStyle();
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  gSystem->mkdir(figDirAS, kTRUE);

  TFile *fD = TFile::Open(dataPath);
  if(!fD || fD->IsZombie() || !ppSmearFile()){ printf("ERROR: cannot open inputs\n"); return; }

  // reported, fittable windows
  std::vector<int> win;
  for(int i = 0; i < NPt; i++){
    if(ptEdges[i] < ptReportMin - 1e-6) continue;
    TH1D *d05 = range05(projWin(fD, hName, ptEdges[i], ptEdges[i+1]), Form("chk%d", i));
    if(fittable(d05)) win.push_back(i);
  }

  // ---- 1. DeltaR -------------------------------------------------------------
  UnitDraws dr = makeDraws();
  double sigF[NSigFine]; for(int k = 0; k < NSigFine; k++) sigF[k] = k*sigFineStep;
  std::vector<std::vector<double>> chiDR;
  double sumDR[NSigFine] = {0};
  printf("\nDeltaR shape chi2 (DeltaR < %.2f, %d bins)\n", dRCmpMax, (int) TMath::Nint(dRCmpMax/0.0025/dRRebin));
  for(int w : win){
    double lo = ptEdges[w], hi = ptEdges[w+1];
    TH1D *hd = projDR(fD, "h_muJetDr_recoJetPt", lo, hi, Form("drD%d", w));
    TH1D *d05 = range05(projWin(fD, hName, lo, hi), Form("drd05_%d", w));
    std::vector<double> v(NSigFine);
    for(int k = 0; k < NSigFine; k++){
      TH1D *s = mixedDR(d05, lo, hi, sigF[k], dr, Form("drS%d_%d", w, k));
      v[k] = dRChi2(hd, s); sumDR[k] += v[k]; delete s;
    }
    double sm, se; parabolaMinGrid(NSigFine, sigF, v.data(), sm, se);
    printf("  %3.0f-%-4.0f chi2(0) = %6.1f  min %6.1f  sigma = %.4f +- %.4f\n", lo, hi, v[0], *std::min_element(v.begin(), v.end()), sm, se);
    chiDR.push_back(v);
  }
  double sDR, eDR; parabolaMinGrid(NSigFine, sigF, sumDR, sDR, eDR);
  printf("  summed:   chi2(0) = %6.1f  min %6.1f  sigma = %.4f +- %.4f\n", sumDR[0], *std::min_element(sumDR, sumDR + NSigFine), sDR, eDR);
  drawChi2(Form("%s/chi2VsSigma_dR.pdf", figDirAS), Form("muon-jet #DeltaR shape, #DeltaR < %.2f", dRCmpMax),
           NSigFine, sigF, chiDR, win, sDR, eDR);

  // DeltaR figures: data vs PYTHIA at sigma = 0 and at the summed sigma
  for(int w : win){
    double lo = ptEdges[w], hi = ptEdges[w+1];
    TH1D *hd = projDR(fD, "h_muJetDr_recoJetPt", lo, hi, Form("fD%d", w));
    TH1D *d05 = range05(projWin(fD, hName, lo, hi), Form("fd05_%d", w));
    TH1D *hm = mixedDR(d05, lo, hi, 0., dr, Form("fM%d", w));
    TH1D *hs = mixedDR(d05, lo, hi, sDR, dr, Form("fS%d", w));
    std::vector<TH1D*> hh = {hd, hm, hs};
    for(auto &h : hh){
      h = (TH1D*) h->Rebin(dRRebin, Form("%s_rb", h->GetName()));
      h->Scale(1./h->Integral(1, h->FindBin(dRCmpMax - 1e-6)));
      divideByBinwidth(h);
      h->GetXaxis()->SetRangeUser(0., 0.4);
    }
    TH1D *r0 = makeRatio(hh[0], hh[1], Form("r0_%d", w), RatioErr::kBoth);
    TH1D *rS = makeRatio(hh[0], hh[2], Form("rS_%d", w), RatioErr::kBoth);
    styleH(hh[0], hexData, markFilledCircle, 1.0);
    styleLine(hh[1], hexMC, 3); styleLine(hh[2], hexCorrected, 3); hh[2]->SetLineStyle(2);
    styleH(r0, hexMC, markOpenSquare, 1.0); styleH(rS, hexCorrected, markFilledDiamond, 1.2);
    TCanvas *c = new TCanvas(Form("cdr%d", w), "", 700, 800);
    TPad *pTop, *pBot; splitPads(pTop, pBot);
    pTop->cd();
    hh[0]->SetMinimum(0.); hh[0]->SetMaximum(1.35*TMath::Max(hh[0]->GetMaximum(), hh[1]->GetMaximum()));
    hh[0]->SetTitle(""); hh[0]->GetXaxis()->SetLabelSize(0);
    hh[0]->GetYaxis()->SetTitle("(1/#it{N}) d#it{N}/d#DeltaR");
    hh[0]->GetYaxis()->SetTitleSize(0.055); hh[0]->GetYaxis()->SetTitleOffset(1.35); hh[0]->GetYaxis()->SetLabelSize(0.045);
    hh[0]->Draw("E"); hh[1]->Draw("HIST same"); hh[2]->Draw("HIST same"); hh[0]->Draw("E same");
    TLegend *leg = makeLegend(0.52, 0.66, 0.93, 0.89, 0.042);
    leg->AddEntry(hh[0], "pp data", "lp");
    leg->AddEntry(hh[1], "PYTHIA, b at fitted purity", "l");
    leg->AddEntry(hh[2], Form("PYTHIA, axis #sigma = %.4f", sDR), "l");
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.044);
    la.DrawLatex(0.21, 0.85, "pp 5.02 TeV, calo jets");
    la.DrawLatex(0.21, 0.79, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", lo, hi));
    la.SetTextSize(0.036);
    la.DrawLatex(0.21, 0.73, Form("normalized over #DeltaR < %.2f", dRCmpMax));
    pBot->cd();
    styleRatioAxes(r0, "muon-jet #DeltaR", "data / PYTHIA");
    r0->SetMinimum(0.6); r0->SetMaximum(1.4);
    r0->Draw("E"); unityLine(0., 0.4)->Draw(); rS->Draw("E same"); r0->Draw("E same");
    TLine *lc = new TLine(dRCmpMax, 0.6, dRCmpMax, 1.4); lc->SetLineStyle(3); lc->Draw();
    c->SaveAs(Form("%s/muJetDR_jetPt%.0f-%.0f.pdf", figDirAS, lo, hi));
    delete c;
  }

  // ---- 2. ptRel fit chi2 -----------------------------------------------------
  std::vector<std::vector<double>> chiPR;
  double sumPR[NAxisSmearPP] = {0};
  printf("\nptRel fit chi2 (2 templates, natural bGS), all templates at grid sigma\n");
  for(int w : win){
    double lo = ptEdges[w], hi = ptEdges[w+1];
    TH1D *d05 = range05(projWin(fD, hName, lo, hi), Form("pd%d", w));
    std::vector<double> v(NAxisSmearPP);
    printf("  %3.0f-%-4.0f", lo, hi);
    for(int k = 0; k < NAxisSmearPP; k++){
      Tpl t = buildTemplates(nullptr, lo, hi, 1.0, 0, axisSmearSigmaPP[k]);
      FitRes r = doFit(d05, {bWithGS(t, t.fGSnat), t.lc});
      v[k] = r.chi2; sumPR[k] += v[k];
      printf(" %6.1f", r.chi2);
    }
    double sm, se; parabolaMinGrid(NAxisSmearPP, axisSmearSigmaPP, v.data(), sm, se);
    printf("   sigma = %.4f +- %.4f\n", sm, se);
    chiPR.push_back(v);
  }
  double sPR, ePR; parabolaMinGrid(NAxisSmearPP, axisSmearSigmaPP, sumPR, sPR, ePR);
  printf("  summed: sigma = %.4f +- %.4f\n", sPR, ePR);
  drawChi2(Form("%s/chi2VsSigma_ptRel.pdf", figDirAS), "2-template p_{T}^{rel} fit to data",
           NAxisSmearPP, axisSmearSigmaPP, chiPR, win, sPR, ePR);

  // ---- 3. refit at the DeltaR sigma -------------------------------------------
  const double sigUse = sDR;
  double x[NPt], ex[NPt], p0[NPt], e0[NPt], pS[NPt], eS[NPt], pU0[NPt], pUS[NPt], p30[NPt], p3S[NPt], tr0[NPt], trS[NPt];
  std::vector<int> all;
  printf("\nb purity, sigma = 0 vs sigma = %.4f (both from the axis-smear file)\n", sigUse);
  printf("%-9s %-22s %-22s %-15s %-15s %-13s\n", "jet pT", "2tpl natGS  0", "2tpl natGS  sig", "GS+0.175 0/sig", "3tpl 0/sig", "truth 0/sig");
  for(int i = 0; i < NPt; i++){
    double lo = ptEdges[i], hi = ptEdges[i+1];
    TH1D *d05 = range05(projWin(fD, hName, lo, hi), Form("rd%d", i));
    if(lo < ptReportMin - 1e-6 || !fittable(d05)) continue;
    all.push_back(i);
    x[i] = 0.5*(lo + hi); ex[i] = 0.5*(hi - lo);
    Tpl t0 = buildTemplates(nullptr, lo, hi, 1.0, 0, 0.);
    Tpl tS = buildTemplates(nullptr, lo, hi, 1.0, 0, sigUse);
    FitRes n0 = doFit(d05, {bWithGS(t0, t0.fGSnat), t0.lc}), nS = doFit(d05, {bWithGS(tS, tS.fGSnat), tS.lc});
    FitRes u0 = doFit(d05, {bWithGS(t0, TMath::Min(1., t0.fGSnat + 0.175)), t0.lc});
    FitRes uS = doFit(d05, {bWithGS(tS, TMath::Min(1., tS.fGSnat + 0.175)), tS.lc});
    FitRes a0 = doFit(d05, {t0.bFC, t0.bGS, t0.lc}), aS = doFit(d05, {tS.bFC, tS.bGS, tS.lc});
    p0[i] = n0.fb; e0[i] = n0.efb; pS[i] = nS.fb; eS[i] = nS.efb;
    pU0[i] = u0.fb; pUS[i] = uS.fb; p30[i] = a0.fb + a0.fGS; p3S[i] = aS.fb + aS.fGS;
    tr0[i] = t0.truthB; trS[i] = tS.truthB;
    printf("%3.0f-%-5.0f %.3f+-%.3f (%5.1f/%d) %.3f+-%.3f (%5.1f/%d) %.3f/%.3f     %.3f/%.3f     %.3f/%.3f\n",
           lo, hi, n0.fb, n0.efb, n0.chi2, n0.ndf, nS.fb, nS.efb, nS.chi2, nS.ndf, pU0[i], pUS[i], p30[i], p3S[i], tr0[i], trS[i]);
  }

  {
    const int n = (int) all.size();
    TGraphErrors *g0 = new TGraphErrors(n), *gS = new TGraphErrors(n), *gT = new TGraphErrors(n);
    for(int j = 0; j < n; j++){
      int i = all[j];
      g0->SetPoint(j, x[i], p0[i]); g0->SetPointError(j, ex[i], e0[i]);
      gS->SetPoint(j, x[i], pS[i]); gS->SetPointError(j, ex[i], eS[i]);
      gT->SetPoint(j, x[i], tr0[i]); gT->SetPointError(j, ex[i], 0.);
    }
    TCanvas *c = new TCanvas("cPur", "", 800, 700);
    c->SetLeftMargin(0.14); c->SetBottomMargin(0.13); c->SetRightMargin(0.04); c->SetTopMargin(0.06);
    TH1F *fr = c->DrawFrame(ptReportMin, 0., ptEdges[NPt], 1.1);
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("b-jet purity");
    fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.048);
    fr->GetXaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetLabelSize(0.040);
    auto sty = [](TGraphErrors *g, const char *hex, int m){ int col = TColor::GetColor(hex);
      g->SetLineColor(col); g->SetMarkerColor(col); g->SetMarkerStyle(m); g->SetMarkerSize(1.3); g->SetLineWidth(2); };
    sty(g0, hexMC, markOpenSquare); sty(gS, hexCorrected, markFilledCircle); sty(gT, "#000000", markOpenCircle);
    gT->Draw("P same"); g0->Draw("P same"); gS->Draw("P same");
    TLegend *leg = makeLegend(0.45, 0.64, 0.95, 0.80, 0.032);
    leg->AddEntry(g0, "templates unsmeared", "lp");
    leg->AddEntry(gS, Form("templates axis-smeared, #sigma = %.4f", sigUse), "lp");
    leg->AddEntry(gT, "PYTHIA truth", "p");
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.040);
    la.DrawLatex(0.18, 0.88, "pp 5.02 TeV, calo jets");
    la.SetTextSize(0.032);
    la.DrawLatex(0.18, 0.835, "2 templates, natural g#rightarrowb#bar{b} share");
    savePdfTight(c, Form("%s/bPurity_vsJetPt_axisSmear.pdf", figDirAS));
    delete c;
  }
  printf("\nfigures written to %s\n", figDirAS);
}
