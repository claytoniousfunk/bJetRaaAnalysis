// Every CSVv2-cut ptRel fit on one page: rows = system (pp, then PbPb 50-80 / 30-50 / 10-30 / 0-10%), columns =
// jet-pT window (60-70, 70-80, then 80-100 ... 200-300 GeV), each cell the fit (b / c / light stack over data) with fit / data
// below (2026-10-26, user: "a big glorious table of fits ... with one axis being jet pt bin and the other
// being system"; 2026-10-27: "add 60-70 and 70-80 columns"). One page per working point.
//
// The fits are those of fitPtRelCSVv2Cut_pp_PF.C and fitPtRelCSVv2Cut_PF_PbPb.C (same templates, likelihood,
// fit range); every window is built from its own edges by fitPtRelCSVv2Cut_lowPt_PF.C (included; identical to
// buildWindows / buildCls from 80 GeV, and the 60-80 GeV windows are its low-pT fits); nothing is refitted differently. Each cell is normalized to the
// tagged data inside the fit range (fraction of jets per 0.5 GeV), so every cell shares one y axis.
// Cell text: tagged-jet b purity P_tag (the fit's), deviance / ndf, and the number of tagged jets.
//
// UNTAGGED (3rd argument true; 2026-10-27, user: "make a grid fitting the untagged (CSVv2 < threshold) jets"): the same
// fit to the jets FAILING the cut instead (CSVv2 < wp, including jets with no discriminant), with the MC templates of
// the failing jets; cell text P_untag. Not stored by the cut-fit macros, so no reference values to compare with.
//
// Figures: figures/bPurity/PFJets_PbPb/csvV2/fitGrid[_untagged]_wp<cut>_fit<max>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPtRelCSVv2Cut_fitGrid_PF.C(0.84, 5.0)'   (untagged: (0.84, 5.0, true))
#include "fitPtRelCSVv2Cut_lowPt_PF.C"

namespace fgrid {
using namespace p2d;
const int NG = 7;   // columns: jet-pT windows
const double gLo[NG] = {60., 70., 80., 100., 120., 150., 200.}, gHi[NG] = {70., 80., 100., 120., 150., 200., 300.};
// the jets of CSVv2 category k (0 = fail, 1 = pass) as a one-category window: passWin for k = 1
Win catWin(const Win &X, int k){
  Win P; P.sigma = X.sigma;
  for(int j = 0; j < nPR; j++){
    P.d[0][j] = X.d[k][j];
    for(int F = 0; F < NF; F++){ P.t[F].n[0][j] = X.t[F].n[k][j]; P.t[F].e2[0][j] = X.t[F].e2[k][j]; }
  }
  for(int F = 0; F < NF; F++){ for(int j = 0; j < nPR; j++) P.t[F].tot += P.t[F].n[0][j]; P.t[F].eps[0] = 1.; }
  for(int j = 0; j < nPR; j++) P.nData += P.d[0][j];
  P.truthB = P.t[0].tot/(P.t[0].tot + P.t[1].tot + P.t[2].tot);
  P.rc = P.t[1].tot/(P.t[1].tot + P.t[2].tot);
  return P;
}
// normalized fit / data histograms of one selected window
struct Cell { TH1D *d = nullptr, *t = nullptr, *c[NF] = {}; double pur = 0., epur = 0., dev = 0., nTag = 0.; int ndf = 0; };
Cell makeCell(const Model &M, Win &P, const Result &R, const char *id){
  Cell C;
  cur = &M; cw = &P; cd = P.d; Kf = 1;
  double mu[KMAX][NPR], va[KMAX][NPR], comp[NF][KMAX][NPR];
  const int nSave = nFit; expectAll(R.par, mu, va, comp);
  double muIn = 0.; for(int j = 0; j < nSave; j++) muIn += mu[0][j];
  nFit = nPR; expectAll(R.par, mu, va, comp);
  double muIn2 = 0.; for(int j = 0; j < nSave; j++) muIn2 += mu[0][j];
  nFit = nSave; const double rs = muIn2 > 0. ? muIn/muIn2 : 1.;   // the fit normalized inside the fit range, drawn over 0-5 GeV
  double dIn = 0.; for(int j = 0; j < nSave; j++) dIn += P.d[0][j];
  const double nm = dIn > 0. ? 1./dIn : 1.;
  C.d = new TH1D(Form("gd_%s", id), "", nPR, 0., 5.); C.t = new TH1D(Form("gt_%s", id), "", nPR, 0., 5.);
  C.d->SetDirectory(nullptr); C.t->SetDirectory(nullptr);
  for(int F = 0; F < NF; F++){ C.c[F] = new TH1D(Form("gc_%s_%d", id, F), "", nPR, 0., 5.); C.c[F]->SetDirectory(nullptr); }
  for(int j = 0; j < nPR; j++){
    const double d = P.d[0][j];
    C.d->SetBinContent(j + 1, nm*d); C.d->SetBinError(j + 1, nm*sqrt(d));
    for(int F = 0; F < NF; F++) C.c[F]->SetBinContent(j + 1, nm*comp[F][0][j]*rs);
    C.t->SetBinContent(j + 1, nm*mu[0][j]*rs);
  }
  C.pur = R.pur; C.epur = R.epur; C.dev = R.dev; C.ndf = R.ndf; C.nTag = P.nData;
  return C;
}
} // namespace fgrid
TString fitGridTag = "";   // appended to the figure name by drivers that change a template knob (e.g. "_gsNatural")

void plotPtRelCSVv2Cut_fitGrid_PF(double wp = 0.84, double fitMax = 5.0, bool untagged = false){
  const int kSel = untagged ? 0 : 1; const char *selName = untagged ? "untagged" : "tagged";
  using namespace fgrid; using namespace plow; using namespace pcut;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  if(nFit < 2 || nFit > nPR){ printf("ERROR: fitMax in 1-5 GeV\n"); return; }
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  const Model &M1 = models[0];
  const int NR = 1 + NC;   // rows: pp, then PbPb peripheral (top) to central (bottom)
  const char *rName[NR] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  Cell cell[NR][fgrid::NG];

  // pp, as fitPtRelCSVv2Cut_pp_PF.C
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: pp inputs\n"); return; }
    for(int w = 0; w < fgrid::NG; w++){
      Win X; if(!buildPP(fD, fM, gLo[w], gHi[w], X)) return;
      Win P = catWin(X, kSel); Result rT = fitWin(M1, P, P.d);
      cell[0][w] = makeCell(M1, P, rT, Form("pp_%d", w));
    }
  }
  // PbPb, as fitPtRelCSVv2Cut_PF_PbPb.C
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
    for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
    if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
    for(int i = 0; i < NC; i++){
      const int c = NC - 1 - i;   // 50-80% first
      for(int w = 0; w < fgrid::NG; w++){
        Win X; double nEffB = 0., nEffL = 0.; if(!buildPb(fD, c, gLo[w], gHi[w], X, nEffB, nEffL)) return;
        Win P = catWin(X, kSel); Result rT = fitWin(M1, P, P.d);
        cell[1 + i][w] = makeCell(M1, P, rT, Form("%s_%d", cTag[c], w));
      }
    }
  }
  printf("\nCSVv2 %s %.2f, fit 0-%.1f GeV: %s purity (deviance/ndf)\n", untagged ? "<" : ">", wp, fitMax, selName);
  for(int r = 0; r < NR; r++){ printf("  %-12s", rName[r]); for(int w = 0; w < fgrid::NG; w++) printf("  %.3f+-%.3f (%5.1f/%d)", cell[r][w].pur, cell[r][w].epur, cell[r][w].dev, cell[r][w].ndf); printf("\n"); }

  // ---- the grid: columns and rows share borders; each system row = fit pad (70%) over ratio pad (30%)
  const double lm = 0.065, rm = 0.035, bm = 0.050, tm = 0.090, gap = 0., fRat = 0.30;
  TCanvas *cv = new TCanvas("cvGrid", "", 3300, 2900);
  const double iw = (1. - lm - rm)/fgrid::NG, rowH = (1. - bm - tm - (NR - 1)*gap)/NR;
  double yMax = 0.; for(int r = 0; r < NR; r++) for(int w = 0; w < fgrid::NG; w++) yMax = TMath::Max(yMax, TMath::Max(cell[r][w].d->GetMaximum(), cell[r][w].t->GetMaximum()));
  yMax *= 1.30;
  const double tickPx = 14.;   // tick length in canvas pixels
  const int colF[NF] = {TColor::GetColor(okabeHex[1]), TColor::GetColor(okabeHex[5]), TColor::GetColor(okabeHex[2])};   // b orange, c blue, light sky blue (user, 2026-11-01)
  TLegend *lg = nullptr;
  for(int r = 0; r < NR; r++){
    const double yTop = 1. - tm - r*(rowH + gap), yMid = yTop - (1. - fRat)*rowH, yBot = yTop - rowH;
    for(int w = 0; w < fgrid::NG; w++){
      const double x1 = w == 0 ? 0. : lm + w*iw, x2 = w == fgrid::NG - 1 ? 1. : lm + (w + 1)*iw, pw = x2 - x1;
      const double lM = w == 0 ? lm/pw : 0., rM = w == fgrid::NG - 1 ? rm/pw : 0.;
      Cell &C = cell[r][w];
      // fit pad
      cv->cd(); TPad *pt = new TPad(Form("gpt_%d_%d", r, w), "", x1, yMid, x2, yTop); pt->Draw(); pt->cd();
      pt->SetLeftMargin(lM); pt->SetRightMargin(rM); pt->SetTopMargin(0.); pt->SetBottomMargin(0.); pt->SetTicks(1, 1);
      const double ph = yTop - yMid, sz = 0.017/ph;   // text sizes as a fraction of the CANVAS height
      TH1F *fr = gPad->DrawFrame(0., 0., 5., yMax);
      for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); ax->SetNdivisions(505); }
      fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(w == 0 ? 0.80*sz : 0.); fr->GetYaxis()->SetLabelOffset(0.012);
      fr->GetYaxis()->ChangeLabel(1, -1, 0.);   // the "0" against the ratio pad's top label
      fr->GetXaxis()->SetTickLength(tickPx/(ph*cv->GetWh())); fr->GetYaxis()->SetTickLength(tickPx/(pw*cv->GetWw()));   // one physical length on every pad
      THStack *st = new THStack(Form("gst_%d_%d", r, w), "");
      for(int F = NF - 1; F >= 0; F--){ C.c[F]->SetFillColor(colF[F]); C.c[F]->SetLineColor(colF[F]); st->Add(C.c[F]); }
      st->Draw("HIST SAME");
      styleH(C.d, hexData, markFilledCircle, 1.6); C.d->SetLineWidth(3); C.d->Draw("E1 X0 SAME");
      if(fitMax < 5.){ TLine *e = new TLine(fitMax, 0., fitMax, yMax); e->SetLineStyle(7); e->SetLineWidth(3); e->SetLineColor(kGray + 2); e->Draw(); }
      gPad->RedrawAxis();
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextAlign(33); la.SetTextSize(0.80*sz);
      const double xr = 1. - rM - 0.04;
      la.DrawLatex(xr, 0.95, Form("#it{P}_{%s} = %.2f #pm %.2f", untagged ? "untag" : "tag", C.pur, C.epur));
      la.SetTextSize(0.62*sz);
      la.DrawLatex(xr, 0.80, Form("dev./ndf = %.0f/%d", C.dev, C.ndf));
      la.DrawLatex(xr, 0.68, Form("%.0f jets", C.nTag));
      if(r == 0 && w == 0){ lg = new TLegend(0.30, 1. - tm + 0.032, 0.70, 1. - tm + 0.054); lg->SetNColumns(4); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.014);
        lg->AddEntry(C.d, "data", "pe"); for(int F = 0; F < NF; F++) lg->AddEntry(C.c[F], Form("%s jets", flLabel[F]), "f"); }
      // ratio pad
      cv->cd(); TPad *pb = new TPad(Form("gpb_%d_%d", r, w), "", x1, r == NR - 1 ? 0. : yBot, x2, yMid); pb->Draw(); pb->cd();
      const double bh = yMid - (r == NR - 1 ? 0. : yBot), szb = 0.017/bh;
      pb->SetLeftMargin(lM); pb->SetRightMargin(rM); pb->SetTopMargin(0.); pb->SetBottomMargin(r == NR - 1 ? bm/bh : 0.); pb->SetTicks(1, 1);
      TH1F *fr2 = gPad->DrawFrame(0., 0., 5., 2.);
      for(TAxis *ax : {fr2->GetXaxis(), fr2->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); }
      fr2->GetYaxis()->SetNdivisions(202); fr2->GetXaxis()->SetNdivisions(505);
      fr2->GetYaxis()->SetLabelSize(w == 0 ? 0.80*szb : 0.); fr2->GetYaxis()->SetLabelOffset(0.012);
      if(r != NR - 1) fr2->GetYaxis()->ChangeLabel(1, -1, 0.);   // the "0" against the next row's top label
      fr2->GetXaxis()->SetLabelSize(r == NR - 1 ? 0.80*szb : 0.); fr2->GetXaxis()->SetLabelOffset(0.02);
      if(w != fgrid::NG - 1) fr2->GetXaxis()->ChangeLabel(-1, -1, 0.);   // "5" against the next column's "0"
      fr2->GetXaxis()->SetTickLength(tickPx/(bh*cv->GetWh())); fr2->GetYaxis()->SetTickLength(tickPx/(pw*cv->GetWw()));
      TLine *u = new TLine(0., 1., 5., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
      if(fitMax < 5.){ TLine *e = new TLine(fitMax, 0., fitMax, 2.); e->SetLineStyle(7); e->SetLineWidth(3); e->SetLineColor(kGray + 2); e->Draw(); }
      TH1D *q = (TH1D*) C.t->Clone(Form("gq_%d_%d", r, w)); q->SetDirectory(nullptr);   // fit / data, data statistical error
      for(int j = 1; j <= nPR; j++){ const double d = C.d->GetBinContent(j);
        if(d > 0.){ q->SetBinContent(j, C.t->GetBinContent(j)/d); q->SetBinError(j, C.t->GetBinContent(j)/d*C.d->GetBinError(j)/d); } else { q->SetBinContent(j, -999.); q->SetBinError(j, 0.); } }
      styleH(q, hexData, markFilledCircle, 1.4); q->SetLineWidth(3); q->Draw("E1 X0 SAME");
      gPad->RedrawAxis();
    }
  }
  // column headers, legend, axis titles, label
  cv->cd(); lg->Draw(); TLatex a; a.SetNDC(); a.SetTextFont(62); a.SetTextSize(0.016); a.SetTextAlign(21);
  for(int w = 0; w < fgrid::NG; w++) a.DrawLatex(lm + (w + 0.5)*iw, 1. - tm + 0.008, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", gLo[w], gHi[w]));
  a.SetTextAngle(-90); a.SetTextAlign(22);   // row headers, right of the grid
  for(int r = 0; r < NR; r++) a.DrawLatex(1. - 0.45*rm, 1. - tm - r*(rowH + gap) - 0.5*rowH, rName[r]);
  a.SetTextAngle(0);
  a.SetTextFont(42); a.SetTextSize(0.016); a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.008, "muon #it{p}_{T}^{rel} (GeV)");
  a.SetTextAngle(90); a.SetTextAlign(33); a.DrawLatex(0.004, 1. - tm, Form("fraction of %s jets per %g GeV  (fit / data below each)", selName, ptRelBW));
  a.SetTextAngle(0); a.SetTextAlign(11);
  a.SetTextFont(61); a.SetTextSize(0.020); a.DrawLatex(lm, 1. - tm + 0.064, "CMS");
  a.SetTextFont(52); a.SetTextSize(0.016); a.DrawLatex(lm + 0.055, 1. - tm + 0.064, "Internal");
  a.SetTextFont(42); a.SetTextAlign(31); a.DrawLatex(1. - rm, 1. - tm + 0.064, Form("pp, PbPb (5.02 TeV),  muon-tagged jets with CSVv2 %s %.2f,  fit #it{p}_{T}^{rel} < %.0f GeV", untagged ? "<" : ">", wp, fitMax));
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/", repo); gSystem->mkdir(outDir, true);
  const TString out = outDir + (untagged ? "fitGrid_untagged_" : "fitGrid_") + TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data()) + Form("_fit%g", fitMax) + fitGridTag + fitEngineTag() + ".pdf";   // fitEngineTag: _roofit / _lightFixMC variants never overwrite the nominal
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
