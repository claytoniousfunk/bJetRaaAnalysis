// Jet trigger turn-on curves and stitching thresholds for PF jets: the PF copy
// of deriveTriggerThresholds_caloJets.C (2026-10-08), for the PF jets-per-Z
// chain in mode MBcaloMatched (calculateJetsPerZ(false,-1,-1.,false,true)).
// The threshold criterion, rebinning, plateau normalization and erf diagnostic
// are copied unchanged -- read that macro's header. What differs is the inputs:
//
// PbPb, ABSOLUTE, from one file: the calo-matched MinBias Part1 2026-10-06
// ultraFine scan, the MinBias leg of the chain. It is ungated
// (h_nEventsNoJetTrigSel mean 0, checked) and carries the PF HLT bits
// (HLT_HICsAK4PFJet{60,80,100}Eta1p5), so
//   eff(Jet80)          = h_leadJetPt_jet80_C  / h_leadJetPt_all_C
//   eff(Jet100)         = h_leadJetPt_jet100_C / h_leadJetPt_all_C
//   eff(Jet100 | Jet80) = h_leadJetPt_jet80_and_jet100_C / h_leadJetPt_jet80_C
// ultraFine slices summed into the coarse classes (coarseCent.h). CAVEAT: the
// leading jet here is the leading CALO-MATCHED PF jet, while the Jet80 / Jet100
// legs of the chain are plain PF (sibling 2026-05-05 HardProbes scans, which
// have no turn-on histograms). Above ~80 GeV the calo match removes few
// leading jets, so the turn-on should carry over; it is not tested here.
//
// pp, RELATIVE only (no pp file has an ungated leading-jet histogram; the
// h_leadJetPt_jetXX of a file gated on G count events passing G AND XX, with
// the PF HLT bits that are also the PF gate):
//   eff(Jet80 | Jet60)  = h_leadJetPt_jet80 / h_leadJetPt_jet60   Jet60 file 2026-06-16
//   eff(Jet100 | Jet80) = h_leadJetPt_jet100 / h_leadJetPt_jet80  Jet80 file 2026-07-27
// The chain's own Jet60 file (sibling 2026-03-10) has no turn-on histograms.
// Jet60's absolute efficiency is not measured, as in the calo macro.
//
// Output   rootFiles/JetsPerZ/triggerThresholds_PFJets.txt, triggerTurnOn_PFJets.root
//          figures/JetsPerZ/triggerTurnOn_{pp,PbPb}_PFJets.pdf
//
// Usage, from src/newFractionCalculation/:
//   root -l -b -q 'deriveTriggerThresholds_PFJets.C'

#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/coarseCent.h"
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TColor.h"
#include "TMath.h"
#include "TSystem.h"
#include <cstdio>
#include <vector>

const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";

// nominal target first: it is the one written out and used downstream
const double targets[2] = {0.98, 0.95};

const double minCountsPerBin = 120.;   // per bin, numerator AND denominator
const double nSigmaBelow     = 2.0;    // a point this far below target counts as low
const double nSigmaCatastrophic = 4.0; // a point this far below target vetoes on its own
const double maxRelErrForPower = 0.25; // median rel. error above which the test has no power

const char *clsLabel[5] = {"", "0-10%", "10-30%", "30-50%", "50-80%"};
const char *clsTag[5]   = {"", "0to10pct", "10to30pct", "30to50pct", "50to80pct"};

struct TrigDef {
  const char *name;
  double nominal;
  double fitLo, fitHi;     // erf diagnostic range
  double platLo, platHi;   // plateau normalization window
};
TrigDef trigs[3] = {
  {"Jet60",   60.,  50., 160.,  110., 200.},
  {"Jet80",   80.,  55., 200.,  150., 260.},
  {"Jet100", 100.,  70., 240.,  190., 300.},
};

static bool ok = true;

// precision a bin needs to take part in the flatness test (calo macro: 0.05,
// a local constant there). The PbPb Jet80 absolute curve runs out of MinBias
// statistics at ~170 GeV (Jet80 is prescaled, plateau ~0.45), so it is also
// evaluated at jet80AbsRelErr and that relaxed threshold is the one written.
static double maxRelErrForFlat = 0.05;
const double jet80AbsRelErr = 0.10;

static TFile* openOrFail(TString p)
{
  TFile *f = TFile::Open(p);
  if(!f || f->IsZombie()){ printf("ERROR: cannot open %s\n", p.Data()); ok = false; return nullptr; }
  return f;
}

static TH1D* getOrFail(TFile *f, const char *name, const char *newName)
{
  if(!f) return nullptr;
  TH1D *h = nullptr;
  f->GetObject(name, h);
  if(!h){ printf("ERROR: %s missing from %s\n", name, f->GetName()); ok = false; return nullptr; }
  TH1D *c = (TH1D*) h->Clone(newName);
  c->SetDirectory(nullptr);
  return c;
}

// Variable rebinning: fine through the turn-on, wide across the plateau.
//
// A uniform 5 GeV axis left the plateaus scattering by several percent, which is
// what made the threshold scan sensitive to single outliers. The rise still has
// to be resolved -- the threshold is read off it, so its bin width is the
// threshold granularity -- while the plateau only has to be flat, so its bins
// can be several times wider. Both widths stay on the 5 GeV grid of the input
// histograms, so every new edge falls on an existing boundary.
//
// The rise width adapts to the curve: it grows until both numerator and
// denominator carry minCountsPerBin through the turn-on, capped at maxRiseWidth
// so a threshold never becomes coarser than that.
const double maxRiseWidth = 20., maxPlateauWidth = 50.;
const double drawMax = 300.;   // common upper edge, so every curve fills the frame

static std::vector<double> buildEdges(TH1D *num, TH1D *den, const TrigDef &t,
                                      double &riseW, double &platW)
{
  std::vector<double> edges;
  const double grid = den->GetXaxis()->GetBinWidth(1);
  const double lo = 40., hi = t.platHi;

  // counts per grid bin through the rise, whichever of the two is thinner
  double sn = 0., sd = 0.; int nb = 0;
  for(int b = 1; b <= den->GetNbinsX(); b++){
    double x = den->GetBinCenter(b);
    if(x < t.fitLo || x > t.platLo) continue;
    sn += num->GetBinContent(b); sd += den->GetBinContent(b); nb++;
  }
  double perBin = (nb > 0) ? TMath::Min(sn, sd)/nb : 0.;
  int g = 1;
  while(g*grid < maxRiseWidth && perBin*g < minCountsPerBin) g++;
  riseW = g*grid;
  platW = TMath::Min(4.*riseW, maxPlateauWidth);

  for(double x = lo; x < t.platLo - 1e-6; x += riseW) edges.push_back(x);
  // plateau bins, with platHi kept as an edge so the normalization window is
  // exactly [platLo, platHi], then carried on to a common drawMax so the
  // plateaus of all three triggers stay on one frame
  for(double x = t.platLo; x < hi - 1e-6; ){
    edges.push_back(x);
    x = (x + platW > hi - 1e-6) ? hi : x + platW;
  }
  edges.push_back(hi);
  for(double x = hi + platW; x < drawMax + 1e-6; x += platW) edges.push_back(x);
  if(edges.back() < drawMax - 1e-6) edges.push_back(drawMax);
  return edges;
}

struct Curve {
  TH1D  *eff = nullptr;
  TF1   *fit = nullptr;
  double plateau = -1., plateauRelErr = -1.;
  double thr[2]    = {-1., -1.};   // PRIMARY, flatness
  double thrErf[2] = {-1., -1.};   // diagnostic
  double erfChi2ndf = -1.;
  double flatChi2ndf = -1.;
  double evalHi = -1.;            // top of the range where the curve still has power
  double riseW = 0., platW = 0.;  // bin widths through the turn-on and the plateau
  bool   good = false;
  bool   weakTest = false;
  TString note;
};

static Curve makeCurve(TH1D *num, TH1D *den, const TrigDef &t, bool binomial, const char *name)
{
  Curve c;
  if(!num || !den) return c;

  double riseW = 0., platW = 0.;
  std::vector<double> edges = buildEdges(num, den, t, riseW, platW);
  TH1D *n = (TH1D*) num->Rebin((int)edges.size()-1, Form("%s_num", name), &edges[0]);
  TH1D *d = (TH1D*) den->Rebin((int)edges.size()-1, Form("%s_den", name), &edges[0]);
  n->SetDirectory(nullptr); d->SetDirectory(nullptr);
  c.riseW = riseW; c.platW = platW;

  const double eps = 0.01;
  double sn = n->Integral(n->FindBin(t.platLo + eps), n->FindBin(t.platHi - eps));
  double sd = d->Integral(d->FindBin(t.platLo + eps), d->FindBin(t.platHi - eps));
  if(sd <= 0. || sn <= 0.){
    c.note = Form("empty plateau window [%.0f,%.0f]", t.platLo, t.platHi);
    delete n; delete d; return c;
  }
  c.plateau = sn / sd;
  c.plateauRelErr = binomial ? sqrt(TMath::Max(0., c.plateau * (1. - c.plateau) / sd)) / c.plateau
                             : sqrt(1./sn + 1./sd);

  c.eff = (TH1D*) n->Clone(name);
  c.eff->SetDirectory(nullptr);
  c.eff->Divide(n, d, 1, 1, binomial ? "B" : "");
  c.eff->Scale(1. / c.plateau);

  // ---- PRIMARY: lowest edge above which the curve is flat at the target ----
  //
  // Only bins that still carry precision take part. In the tail the statistics
  // die (the 10-30% Jet80/Jet60 curve is flat from ~108 GeV but has a
  // 0.9045 +- 0.0357 point at 192 GeV, 2.7 sigma low), and letting such a point
  // veto every candidate edge beneath it pushed that class to 195 GeV and left
  // 30-50% with no threshold at all. A bin with no power should abstain, not
  // decide.
  int bLast = c.eff->FindBin(t.platHi - eps);
  int bEval = 0;
  for(int b = 1; b <= bLast; b++){
    double y = c.eff->GetBinContent(b), e = c.eff->GetBinError(b);
    if(y <= 0. || e <= 0.) continue;
    if(e/y <= maxRelErrForFlat) bEval = b;
  }
  if(bEval > 0) c.evalHi = c.eff->GetXaxis()->GetBinUpEdge(bEval);

  for(int it = 0; it < 2; it++){
    double found = -1.;
    for(int bStart = 1; bStart <= bEval; bStart++){
      double edge = c.eff->GetXaxis()->GetBinLowEdge(bStart);
      if(edge < t.fitLo) continue;

      int    nPts = 0, nLow = 0;
      double sw = 0., swy = 0., chi2 = 0.;
      bool   catastrophic = false;
      for(int b = bStart; b <= bEval; b++){
        double y = c.eff->GetBinContent(b), e = c.eff->GetBinError(b);
        if(y <= 0. || e <= 0.) continue;
        if(e/y > maxRelErrForFlat) continue;      // no power: abstain
        nPts++;
        double w = 1./(e*e);
        sw += w; swy += w*y;
        chi2 += (y - 1.)*(y - 1.)/(e*e);
        double pull = (targets[it] - y)/e;        // sigma BELOW target
        if(pull > nSigmaBelow)     nLow++;
        if(pull > nSigmaCatastrophic) catastrophic = true;
      }
      if(nPts < 3) break;
      double mean = sw > 0. ? swy/sw : -1.;
      // A hard "no point may sit 2 sigma low" veto is wrong: among ~25 points
      // one such fluctuation is expected, and exactly one (0.9045 +- 0.0357 at
      // 192 GeV) dragged the 10-30% Jet80 threshold to 195 GeV on a curve flat
      // from 110. Tolerate the expected rate, but let any single catastrophic
      // point veto -- inside the rise the points are many sigma low, which is
      // what must still be rejected.
      double allowedLow = TMath::Max(1., 0.05 * nPts);
      if(!catastrophic && nLow <= allowedLow && mean >= targets[it]){
        found = edge;
        // Reported, never required: with 0.1% errors a real 2% creep that stays
        // inside the target gives chi2/ndf of tens, and demanding a small chi2
        // would drive the threshold far above where the trigger is usable.
        if(it == 0) c.flatChi2ndf = nPts > 1 ? chi2/(nPts - 1) : -1.;
        break;
      }
    }
    c.thr[it] = found;
  }
  c.good = (c.thr[0] > 0.);

  // A curve whose usable range ends before the turn-on has finished cannot
  // locate a threshold at all -- that is the PbPb Jet60 anchor in every class:
  // the MinBias calo sample gives 0.944 +- 4.2% at 90 GeV in 0-10% and
  // 0.586 +- 15% at 90 GeV in 50-80%, so "consistent with the plateau" is true
  // of almost any edge. Say so instead of printing a bare "none".
  if(c.evalHi > 0. && c.evalHi < t.nominal + 20.){
    c.weakTest = true;
    c.note = Form("usable range ends at %.0f GeV, before the turn-on completes:"
                  " these statistics cannot locate a threshold", c.evalHi);
  }
  else if(c.evalHi <= 0.){
    c.weakTest = true;
    c.note = "no bin reaches the precision needed to test flatness";
  }

  // is the test able to reject anything, or are the errors simply huge?
  {
    std::vector<double> rel;
    for(int b = 1; b <= bLast; b++){
      double y = c.eff->GetBinContent(b), e = c.eff->GetBinError(b);
      if(c.eff->GetXaxis()->GetBinLowEdge(b) < t.nominal) continue;
      if(y <= 0. || e <= 0.) continue;
      rel.push_back(e/y);
    }
    if(!rel.empty()){
      std::sort(rel.begin(), rel.end());
      double med = rel[rel.size()/2];
      if(med > maxRelErrForPower){
        c.weakTest = true;
        c.note = Form("median rel. error %.0f%% above %.0f GeV: the flatness test has no power here",
                      100.*med, t.nominal);
      }
    }
  }

  // ---- DIAGNOSTIC: floor + erf, so the floor is not absorbed into the rise --
  c.fit = new TF1(Form("%s_erf", name),
                  "[2]+(1.-[2])*0.5*(1.+TMath::Erf((x-[0])/(TMath::Sqrt(2.)*[1])))",
                  t.fitLo, t.fitHi);
  c.fit->SetParameters(t.nominal, 10., 0.1);
  c.fit->SetParLimits(1, 0.5, 80.);
  c.fit->SetParLimits(2, 0., 0.9);
  if(c.eff->Fit(c.fit, "QNR") == 0 && c.fit->GetParameter(1) > 0.){
    double mu = c.fit->GetParameter(0), sg = c.fit->GetParameter(1), f0 = c.fit->GetParameter(2);
    if(c.fit->GetNDF() > 0) c.erfChi2ndf = c.fit->GetChisquare()/c.fit->GetNDF();
    for(int i = 0; i < 2; i++){
      double frac = (targets[i] - f0)/(1. - f0);
      if(frac > 0. && frac < 1.)
        c.thrErf[i] = 5.*ceil((mu + TMath::Sqrt(2.)*sg*TMath::ErfInverse(2.*frac - 1.))/5. - 1e-9);
    }
  }

  delete n; delete d;
  return c;
}

static void styleCurve(TH1D *h, int i)
{
  const char *hex[3] = {okabeHex[5], okabeHex[1], okabeHex[2]};
  const int   mk[3]  = {markFilledCircle, markFilledSquare, markFilledDiamond};
  styleH(h, hex[i % 3], mk[i % 3], 0.9);
}
static int curveColor(int i)
{
  const char *hex[3] = {okabeHex[5], okabeHex[1], okabeHex[2]};
  return TColor::GetColor(hex[i % 3]);
}

static void report(const char *tag, const Curve &c)
{
  if(!c.eff){ printf("    %-16s UNUSABLE: %s\n", tag, c.note.Data()); return; }
  printf("    %-16s plateau %.4f +-%4.1f%%  bins %2.0f/%2.0f GeV   %.0f%% at ", tag,
         c.plateau, 100.*c.plateauRelErr, c.riseW, c.platW, 100.*targets[0]);
  if(c.good) printf("%5.0f GeV", c.thr[0]); else printf("  none");
  printf("   %.0f%% at ", 100.*targets[1]);
  if(c.thr[1] > 0.) printf("%5.0f GeV", c.thr[1]); else printf("  none");
  printf("   [eval to %4.0f; erf %5.0f, chi2/ndf %6.1f; flat chi2/ndf %5.2f]\n",
         c.evalHi, c.thrErf[0], c.erfChi2ndf, c.flatChi2ndf);
  if(c.weakTest) printf("      WEAK: %s -- no threshold written\n", c.note.Data());
  else if(c.good && c.thrErf[0] > 0. && fabs(c.thrErf[0] - c.thr[0]) > 20.)
    printf("      NOTE: flatness and erf disagree by %.0f GeV; the erf is a poor model here\n",
           fabs(c.thrErf[0] - c.thr[0]));
}

void deriveTriggerThresholds_PFJets()
{
  initPlotStyle();
  ok = true;

  TString figDir = Form("%s/figures/JetsPerZ", repo);
  gSystem->mkdir(figDir, kTRUE);
  TString outDir = "./rootFiles/JetsPerZ";
  gSystem->mkdir(outDir, kTRUE);

  // ------------------------------------------------------------------ pp ---
  printf("\n=== pp PF jet triggers: RELATIVE efficiency ===\n");
  TFile *fpp60 = openOrFail(Form("%s/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-6-16.root", repo));
  TFile *fpp80 = openOrFail(Form("%s/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root", repo));
  if(!ok) return;
  TH1D *pp60d = getOrFail(fpp60, "h_leadJetPt_jet60",  "pp60d");
  TH1D *pp60n = getOrFail(fpp60, "h_leadJetPt_jet80",  "pp60n");
  TH1D *pp80d = getOrFail(fpp80, "h_leadJetPt_jet80",  "pp80d");
  TH1D *pp80n = getOrFail(fpp80, "h_leadJetPt_jet100", "pp80n");
  if(!ok) return;
  Curve ppC[3];
  ppC[1] = makeCurve(pp60n, pp60d, trigs[1], true, "effPP_Jet80_relJet60");
  ppC[2] = makeCurve(pp80n, pp80d, trigs[2], true, "effPP_Jet100_relJet80");
  report("Jet80 / Jet60",  ppC[1]);
  report("Jet100 / Jet80", ppC[2]);

  // ---------------------------------------------------------------- PbPb ---
  printf("\n=== PbPb PF jet triggers, ABSOLUTE vs calo-matched MinBias, per class ===\n");
  TFile *f_MB = openOrFail(Form("%s/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root", repo));
  if(!ok) return;
  { TH1D *g = nullptr; f_MB->GetObject("h_nEventsNoJetTrigSel", g);
    if(!g || g->GetMean() > 0.5){ printf("ERROR: the PbPb MinBias scan is jet-triggered or unmarked, not a valid reference\n"); return; } }

  // [c][0] Jet80 abs, [c][1] Jet100 abs, [c][2] Jet100 | Jet80
  Curve pbC[5][3];
  for(int c = 1; c <= 4; c++){
    printf("\n  %s\n", clsLabel[c]);
    TH1D *all  = coarseSum1(f_MB, "h_leadJetPt_all",   c-1, "all");
    TH1D *j80  = coarseSum1(f_MB, "h_leadJetPt_jet80", c-1, "j80");
    TH1D *j100 = coarseSum1(f_MB, "h_leadJetPt_jet100", c-1, "j100");
    TH1D *j8100= coarseSum1(f_MB, "h_leadJetPt_jet80_and_jet100", c-1, "j8100");
    if(!all || !j80 || !j100 || !j8100){ printf("ERROR: a turn-on slice is missing for %s\n", clsLabel[c]); return; }
    Curve strict = makeCurve(j80, all, trigs[1], true, Form("effPbPb_Jet80_abs_strict_C%d", c));
    report("Jet80 (abs, 5%)", strict);
    maxRelErrForFlat = jet80AbsRelErr;
    pbC[c][0] = makeCurve(j80,   all, trigs[1], true, Form("effPbPb_Jet80_abs_C%d", c));
    maxRelErrForFlat = 0.05;
    pbC[c][1] = makeCurve(j100,  all, trigs[2], true, Form("effPbPb_Jet100_abs_C%d", c));
    pbC[c][2] = makeCurve(j8100, j80, trigs[2], true, Form("effPbPb_Jet100_relJet80_C%d", c));
    report(Form("Jet80 (abs, %.0f%%)", 100*jet80AbsRelErr), pbC[c][0]);
    report("Jet100 (absolute)", pbC[c][1]);
    report("Jet100 / Jet80",    pbC[c][2]);
  }

  // ------------------------------------------------------------- figures ---
  auto drawSet = [&](Curve *cs, const char *const *labels, int n, const char *head, bool small){
    double ts = small ? 0.055 : 0.045;
    TLegend *leg = makeLegend(small ? 0.38 : 0.48, small ? 0.15 : 0.18, small ? 0.97 : 0.94, small ? 0.39 : 0.38, small ? 0.045 : 0.034);
    bool first = true;
    for(int i = 0; i < n; i++){
      if(!cs[i].eff) continue;
      styleCurve(cs[i].eff, i);
      if(first){
        cs[i].eff->SetTitle(""); cs[i].eff->SetMinimum(0.); cs[i].eff->SetMaximum(1.35);
        cs[i].eff->GetXaxis()->SetRangeUser(40., 300.);
        cs[i].eff->GetXaxis()->SetTitle("leading jet #it{p}_{T} [GeV]");
        cs[i].eff->GetXaxis()->SetTitleSize(ts); cs[i].eff->GetXaxis()->SetLabelSize(ts*0.9);
        cs[i].eff->GetYaxis()->SetTitle("trigger efficiency (plateau-normalized)");
        cs[i].eff->GetYaxis()->SetTitleSize(ts*0.95); cs[i].eff->GetYaxis()->SetLabelSize(ts*0.9);
        cs[i].eff->GetYaxis()->SetTitleOffset(small ? 1.30 : 1.50);
        cs[i].eff->Draw("E1"); first = false;
      }
      else cs[i].eff->Draw("E1 same");
    }
    TLine *l1 = new TLine(40., 1., 300., 1.); l1->SetLineStyle(7); l1->Draw();
    TLine *l2 = new TLine(40., targets[0], 300., targets[0]); l2->SetLineStyle(3); l2->SetLineColor(kGray+2); l2->Draw();
    for(int i = 0; i < n; i++){
      if(!cs[i].good || cs[i].weakTest) continue;
      TLine *lt = new TLine(cs[i].thr[0], 0., cs[i].thr[0], targets[0]); lt->SetLineStyle(2); lt->SetLineColor(curveColor(i)); lt->Draw();
    }
    for(int i = 0; i < n; i++){
      if(!cs[i].eff) continue;
      cs[i].eff->Draw("E1 same");
      TString lab = cs[i].weakTest ? Form("%s: too noisy", labels[i]) : cs[i].good ? Form("%s: %.0f GeV", labels[i], cs[i].thr[0]) : Form("%s: none", labels[i]);
      leg->AddEntry(cs[i].eff, lab, "lp");
    }
    leg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(small ? 0.055 : 0.036);
    la.DrawLatex(small ? 0.21 : 0.15, small ? 0.88 : 0.945, head);
  };
  {
    Curve set[2] = {ppC[1], ppC[2]};
    const char *labs[2] = {"Jet80 / Jet60", "Jet100 / Jet80"};
    TCanvas *cv = new TCanvas("c_turnOn_pp", "", 700, 800);
    cv->SetLeftMargin(0.15); cv->SetBottomMargin(0.12); cv->SetTopMargin(0.13); cv->SetRightMargin(0.05);
    drawSet(set, labs, 2, "pp 5.02 TeV, PF jets, relative trigger efficiency", false);
    cv->SaveAs(Form("%s/triggerTurnOn_pp_PFJets.pdf", figDir.Data()));
    delete cv;
  }
  {
    const char *labs[3] = {"Jet80 (abs.)", "Jet100 (abs.)", "Jet100 / Jet80"};
    TCanvas *cv = new TCanvas("c_turnOn_PbPb", "", 700, 800);
    cv->Divide(2, 2, 0.001, 0.001);
    for(int c = 1; c <= 4; c++){
      cv->cd(c);
      gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.08); gPad->SetRightMargin(0.04);
      drawSet(pbC[c], labs, 3, Form("PbPb %s, PF (calo-matched MB)", clsLabel[c]), true);
    }
    cv->SaveAs(Form("%s/triggerTurnOn_PbPb_PFJets.pdf", figDir.Data()));
    delete cv;
  }

  // ------------------------------------------------------------- outputs ---
  TString txtPath = Form("%s/triggerThresholds_PFJets.txt", outDir.Data());
  FILE *fp = fopen(txtPath, "w");
  if(fp){
    fprintf(fp, "# PF jet trigger thresholds from deriveTriggerThresholds_PFJets.C\n");
    fprintf(fp, "# criterion: flat within %.0f sigma of %.2f of the plateau, upward\n", nSigmaBelow, targets[0]);
    fprintf(fp, "# pp values are RELATIVE; PbPb absolute vs the calo-matched MinBias scan\n");
    fprintf(fp, "# system class trigger reference threshold plateau\n");
    if(ppC[1].good && !ppC[1].weakTest) fprintf(fp, "pp inclusive Jet80 Jet60 %.0f %.6f\n", ppC[1].thr[0], ppC[1].plateau);
    if(ppC[2].good && !ppC[2].weakTest) fprintf(fp, "pp inclusive Jet100 Jet80 %.0f %.6f\n", ppC[2].thr[0], ppC[2].plateau);
    const char *trg[3] = {"Jet80", "Jet100", "Jet100"}, *refs[3] = {"MinBias", "MinBias", "Jet80"};
    for(int c = 1; c <= 4; c++)
      for(int i = 0; i < 3; i++)
        if(pbC[c][i].good && !pbC[c][i].weakTest)
          fprintf(fp, "PbPb %s %s %s %.0f %.6f\n", clsTag[c], trg[i], refs[i], pbC[c][i].thr[0], pbC[c][i].plateau);
    fclose(fp);
  }
  TString rootPath = Form("%s/triggerTurnOn_PFJets.root", outDir.Data());
  TFile *wf = TFile::Open(rootPath, "recreate");
  if(ppC[1].eff) ppC[1].eff->Write("effPP_Jet80_relJet60");
  if(ppC[2].eff) ppC[2].eff->Write("effPP_Jet100_relJet80");
  const char *nm[3] = {"Jet80_abs", "Jet100_abs", "Jet100_relJet80"};
  for(int c = 1; c <= 4; c++) for(int i = 0; i < 3; i++) if(pbC[c][i].eff) pbC[c][i].eff->Write(Form("effPbPb_%s_C%d", nm[i], c));
  wf->Close();
  printf("\n  figures   : %s/triggerTurnOn_{pp,PbPb}_PFJets.pdf\n", figDir.Data());
  printf("  thresholds: %s\n  curves    : %s\n", txtPath.Data(), rootPath.Data());
}
