// Muon ptRel template SHAPES by flavor, b / c / light, of the nominal b-purity fit (2026-11-05, user: "for the
// analysis note, please generate template shapes by flavor in an appendix to show the relative shape distributions
// (along with ratios) for b, c, and light jets, in PYTHIA and PYTHIA+HYDJET centrality bins").
//
// The templates are exactly those the nominal CSVv2-cut fits use (fitPtRelCSVv2Cut_pp_PF.C, fitPtRelCSVv2Cut_PF_PbPb.C,
// built per window by buildPP / buildPb of fitPtRelCSVv2Cut_lowPt_PF.C, included): muon-tagged jets with CSVv2 > wp
// (default the nominal loose 0.54), b = flavor creation + g->bb at the natural share x 1.175 (gsMult, nominal since 2026-11-09), c, light
// u+d+s+g; pp from PYTHIA DiJet, PbPb from PYTHIA+HYDJET DiJet + BJet + MuJet combined by effective entries, per
// class (0-10 / 10-30 / 30-50 / 50-80% = ultraFine slices 1-2 / 3-6 / 7-10 / 11-16). Nothing is fitted.
//
// One figure per system (PYTHIA pp; PYTHIA+HYDJET 50-80 ... 0-10%), columns = the fit's jet-pT windows 80-90 ... 200-300 GeV,
// two blocks: ALL muon-tagged jets (no CSVv2 requirement, the statistically well-populated shapes) and the jets with
// CSVv2 > wp, the templates the fit actually uses (after the cut light jets are a few per mille and their template has
// only tens of effective MC jets). Each block: the three shapes, unit area over ptRel 0-5 GeV (the fit range), MC
// statistical errors (lines = shapes, bars = MC statistics), mean ptRel per flavor in the cell; below, c / b and light / b. The printout lists mean ptRel and
// effective MC entries per flavor, cell by cell.
//
// Figures: figures/bPurity/PFJets_PbPb/csvV2/templateShapes/templateShapesByFlavor_<pp|PbPb_C<i>>_wp<cut>.pdf
// 2nd argument: g->bb mode of the b template (setGSMode: "" nominal x 1.175, "abs" natural + 0.175 -> _gsAbs, "nat" -> _gsNat).
// Since 2026-12-07 (user) the lower block is the CSVv2 DISTRIBUTION of the same jets by flavor with ratios to b (the fit's
// 25 bins), replacing the ptRel shapes after CSVv2 > wp; outputs ..._ptRelCSVv2<gsTag>.pdf.
// 3rd argument true: only the CSVv2 > wp block (one row), outputs suffixed _tagOnly (2026-11-10 deck).
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotTemplateShapesByFlavor_PF.C(0.54)'
#ifndef P2D_KMAX
#define P2D_KMAX 25   // array size: the fit's 25 CSVv2 bins (lower block, 2026-12-07)
#endif
#include "fitPtRelCSVv2Cut_lowPt_PF.C"

namespace tshape {
using namespace p2d;
// columns = the jet-pT windows of the nominal 7-bin purity fit, 80-300 GeV (2026-12-07, user: no unfolding-underflow
// windows, binning as the fit). TSHAPE_OLD_WINDOWS restores the 60-300 GeV windows (studyCBFlatness_PF.C).
#ifdef TSHAPE_OLD_WINDOWS
const int NG = 7;
const double gLo[NG] = {60., 70., 80., 100., 120., 150., 200.}, gHi[NG] = {70., 80., 100., 120., 150., 200., 300.};
#else
const int NG = 8;
const double gLo[NG] = {80., 90., 100., 110., 120., 135., 150., 200.}, gHi[NG] = {90., 100., 110., 120., 135., 150., 200., 300.};
#endif
struct Cell { TH1D *s[NF] = {}, *r[NF] = {}; double mean[NF] = {}, neff[NF] = {}; int nC = NF; TString note; };
// unit-area shapes of the first nC templates of window X, CSVv2 category k (k < 0: every category, all muon-tagged jets),
// and their ratios to the first
Cell makeCell(const Win &X, int k, const char *id, int nC = NF){
  Cell C; C.nC = nC;
  for(int F = 0; F < nC; F++){
    TH1D *h = new TH1D(Form("ts_%s_%d", id, F), "", nPR, 0., 5.); h->SetDirectory(nullptr);
    double t = 0., v = 0., m = 0.;
    double nn[NPR] = {}, ee[NPR] = {};
    for(int j = 0; j < nPR; j++) for(int m = 0; m < K; m++) if(k < 0 || m == k){ nn[j] += X.t[F].n[m][j]; ee[j] += X.t[F].e2[m][j]; }
    for(int j = 0; j < nPR; j++){ t += nn[j]; v += ee[j]; }
    for(int j = 0; j < nPR; j++){
      const double n = nn[j], e = sqrt(ee[j]);
      h->SetBinContent(j + 1, t > 0. ? n/t : 0.); h->SetBinError(j + 1, t > 0. ? e/t : 0.);
      m += n*h->GetBinCenter(j + 1);
    }
    C.s[F] = h; C.mean[F] = t > 0. ? m/t : 0.; C.neff[F] = v > 0. ? t*t/v : 0.;
  }
  for(int F = 1; F < nC; F++){
    TH1D *q = (TH1D*) C.s[F]->Clone(Form("tr_%s_%d", id, F)); q->SetDirectory(nullptr);
    for(int j = 1; j <= nPR; j++){
      const double a = C.s[F]->GetBinContent(j), b = C.s[0]->GetBinContent(j), ea = C.s[F]->GetBinError(j), eb = C.s[0]->GetBinError(j);
      if(a > 0. && b > 0.){ q->SetBinContent(j, a/b); q->SetBinError(j, a/b*sqrt(pow(ea/a, 2) + pow(eb/b, 2))); }
      else { q->SetBinContent(j, -999.); q->SetBinError(j, 0.); }
    }
    C.r[F] = q;
  }
  return C;
}
// CSVv2 distribution of the first NF templates of window X, summed over ptRel 0-5 GeV, in the fit's CSVv2 bins (the jets
// without a discriminant value are in the first, as in the fit), unit area, and the ratios to b (2026-12-07, user)
Cell makeCsvCell(const Win &X, const char *id){
  Cell C; C.nC = NF;
  for(int F = 0; F < NF; F++){
    TH1D *h = new TH1D(Form("cs_%s_%d", id, F), "", K, 0., 1.); h->SetDirectory(nullptr);
    double t = 0., v = 0.;
    for(int k = 0; k < K; k++){ double n = 0., e = 0.; for(int j = 0; j < nPR; j++){ n += X.t[F].n[k][j]; e += X.t[F].e2[k][j]; }
      h->SetBinContent(k + 1, n); h->SetBinError(k + 1, sqrt(e)); t += n; v += e; }
    if(t > 0.) h->Scale(1./t);
    C.s[F] = h; C.neff[F] = v > 0. ? t*t/v : 0.;
  }
  for(int F = 1; F < NF; F++){
    TH1D *q = (TH1D*) C.s[F]->Clone(Form("cr_%s_%d", id, F)); q->SetDirectory(nullptr);
    for(int k = 1; k <= K; k++){
      const double a = C.s[F]->GetBinContent(k), b = C.s[0]->GetBinContent(k), ea = C.s[F]->GetBinError(k), eb = C.s[0]->GetBinError(k);
      if(a > 0. && b > 0.){ q->SetBinContent(k, a/b); q->SetBinError(k, a/b*sqrt(pow(ea/a, 2) + pow(eb/b, 2))); }
      else { q->SetBinContent(k, -999.); q->SetBinError(k, 0.); }
    }
    C.r[F] = q;
  }
  return C;
}
// one figure: columns = jet-pT windows; two blocks (b = 0 all muon-tagged jets, b = 1 CSVv2 > wp), each the shapes over
// their ratios to the first curve. colF / ls / lab / legLab: per curve; lab = short cell-text label
void drawShapeFigure(Cell cell[2][NG], const char *id, const int *colF, const int *ls, const char *const *lab, const char *const *legLab,
                     const char *ratioTitle, const char *sysName, const char *wpS, double rHi, const TString &out, bool tagOnly = false, double rHiCsv = 0., bool allOnly = false){
  // rHiCsv > 0: the lower block is the CSVv2 distribution (makeCsvCell) of the same jets, with its own x axis and ratio range
  const bool csv = rHiCsv > 0.;
  // tagOnly (2026-11-10, user): only the CSVv2 > wp block, one row of shapes over ratios, on a shorter canvas
  // allOnly (2026-12-07): only the all-jets block. Same day (user): no printed means, legend inside the left-most
  // panel, bigger titles, column headers = the jet-pT ranges
  const bool one = tagOnly || allOnly;
  const int NB = one ? 1 : 2;
  const double H = one ? 1150. : 1900., f = 1900./H;   // canvas height; f keeps the absolute sizes of the two-block layout
  // ---- one figure per system: columns = jet-pT windows; two blocks (all jets, tagged), each shapes over ratios to b
  const double lm = 0.070, rm = 0.040, bm = 0.085*f, tm = 0.112*f, fRat = 0.38, bGap = one ? 0. : (csv ? 0.080 : 0.020);
  const double iw = (1. - lm - rm)/tshape::NG, blkH = (1. - bm - tm - bGap)/NB;
  const double rLo = 0., tickPx = 16., T = 0.026*f;   // T: text size as a fraction of the canvas height
    TCanvas *cv = new TCanvas(Form("cvTS_%s", id), "", 3300*tshape::NG/7, (int) H);
    TLegend *lg = nullptr;
    for(int b = 0; b < NB; b++){
      const int cb = tagOnly ? 1 : b;   // which block of cell[][]
      const Cell &C0 = cell[cb][0]; double yMax = 0.; for(int w = 0; w < tshape::NG; w++) for(int F = 0; F < (csv && cb == 1 ? C0.nC : TMath::Min(2, C0.nC)); F++) yMax = TMath::Max(yMax, cell[cb][w].s[F]->GetMaximum());   // b and c set the scale; light may run off
      yMax *= 1.45;
      if(b == 0){   // headroom so that no shape of the first panel runs into the legend (right 60% of the panel, below its entries)
        const double yb = (C0.note.Length() ? 0.82 : 0.95) - 0.15*C0.nC;
        double m = 0.; for(int F = 0; F < C0.nC; F++) for(int j = 1; j <= C0.s[F]->GetNbinsX(); j++) if(C0.s[F]->GetXaxis()->GetBinUpEdge(j) > 0.37*C0.s[F]->GetXaxis()->GetXmax()) m = TMath::Max(m, C0.s[F]->GetBinContent(j) + C0.s[F]->GetBinError(j));
        yMax = TMath::Max(yMax, m/(yb - 0.03)); }
      const double yTop = 1. - tm - b*(blkH + bGap), yMid = yTop - (1. - fRat)*blkH, yBot = yTop - blkH;
      const bool last = b == NB - 1;
      const bool isCsv = csv && cb == 1;
      const bool xLab = last || csv;                 // the two blocks of the CSVv2 layout have different x axes
      const double xMax = isCsv ? 1. : 5., yHi = isCsv ? rHiCsv : rHi;
      const double xLabH = xLab ? (last ? bm : 0.045) : 0.;   // room for the x labels under the ratio pads
      for(int w = 0; w < tshape::NG; w++){
        const double x1 = w == 0 ? 0. : lm + w*iw, x2 = w == tshape::NG - 1 ? 1. : lm + (w + 1)*iw, pw = x2 - x1;
        const double lM = w == 0 ? lm/pw : 0., rM = w == tshape::NG - 1 ? rm/pw : 0.;
        Cell &C = cell[cb][w];
        cv->cd(); TPad *pt = new TPad(Form("tpt_%s_%d_%d", id, b, w), "", x1, yMid, x2, yTop); pt->Draw(); pt->cd();
        pt->SetLeftMargin(lM); pt->SetRightMargin(rM); pt->SetTopMargin(0.); pt->SetBottomMargin(0.); pt->SetTicks(1, 1);
        const double ph = yTop - yMid, sz = T/ph;
        TH1F *fr = gPad->DrawFrame(0., 0., xMax, yMax);
        for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); ax->SetNdivisions(505); }
        fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(w == 0 ? 0.85*sz : 0.); fr->GetYaxis()->SetLabelOffset(0.012);
        fr->GetYaxis()->ChangeLabel(1, -1, 0.); if(isCsv) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);   // the top label is clipped
        fr->GetXaxis()->SetTickLength(tickPx/(ph*cv->GetWh())); fr->GetYaxis()->SetTickLength(tickPx/(pw*cv->GetWw()));
        for(int F = C.nC - 1; F >= 0; F--){
          TH1D *h = C.s[F]; h->SetLineColor(colF[F]); h->SetMarkerColor(colF[F]); h->SetMarkerSize(0); h->SetLineWidth(3); h->SetLineStyle(ls[F]);
          h->Draw("HIST SAME");
          TH1D *e = (TH1D*) h->Clone(Form("%s_e", h->GetName())); e->SetLineStyle(1); e->SetLineWidth(2); e->Draw("E1 X0 SAME");
        }
        gPad->RedrawAxis();
        const double xr = 1. - rM - 0.05;
        const bool hasNote = C.note.Length() > 0;
        if(hasNote){ TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextAlign(33); la.SetTextSize(0.78*sz); la.DrawLatex(xr, 0.95, C.note); }
        if(b == 0 && w == 0){   // legend inside the left-most panel, where the shapes are low
          const double yT = hasNote ? 0.82 : 0.95;
          lg = new TLegend(lM + 0.40*(1. - lM - rM), yT - 0.15*C.nC, 0.98, yT); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.95*sz); lg->SetMargin(0.28);
          for(int F = 0; F < C.nC; F++) lg->AddEntry(C.s[F], legLab[F], "l");
          lg->Draw(); }
        // ratios to b
        cv->cd(); TPad *pb = new TPad(Form("tpb_%s_%d_%d", id, b, w), "", x1, TMath::Max(0., yBot - xLabH), x2, yMid); pb->Draw(); pb->cd();
        const double bh = yMid - TMath::Max(0., yBot - xLabH), szb = T/bh;
        pb->SetLeftMargin(lM); pb->SetRightMargin(rM); pb->SetTopMargin(0.); pb->SetBottomMargin(xLabH/bh); pb->SetTicks(1, 1);
        TH1F *fr2 = gPad->DrawFrame(0., rLo, xMax, yHi);
        for(TAxis *ax : {fr2->GetXaxis(), fr2->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); }
        fr2->GetYaxis()->SetNdivisions(503); fr2->GetXaxis()->SetNdivisions(505);
        fr2->GetYaxis()->SetLabelSize(w == 0 ? 0.85*szb : 0.); fr2->GetYaxis()->SetLabelOffset(0.012);
        fr2->GetXaxis()->SetLabelSize(xLab ? 0.85*szb : 0.); fr2->GetXaxis()->SetLabelOffset(0.02);
        if(w != tshape::NG - 1) fr2->GetXaxis()->ChangeLabel(-1, -1, 0.);
        if(w != 0) fr2->GetXaxis()->ChangeLabel(1, -1, 0.);   // the clipped 0 of the inner pads
        fr2->GetXaxis()->SetTickLength(tickPx/(bh*cv->GetWh())); fr2->GetYaxis()->SetTickLength(tickPx/(pw*cv->GetWw()));
        TLine *u = new TLine(0., 1., xMax, 1.); u->SetLineStyle(1); u->SetLineWidth(3); u->SetLineColor(colF[0]); u->Draw();
        for(int F = 1; F < C.nC; F++){ TH1D *q = C.r[F]; q->SetLineColor(colF[F]); q->SetMarkerColor(colF[F]); q->SetMarkerSize(0); q->SetLineWidth(3); q->SetLineStyle(ls[F]); q->Draw("HIST SAME");
          TH1D *e = (TH1D*) q->Clone(Form("%s_e", q->GetName())); e->SetLineStyle(1); e->SetLineWidth(2); e->Draw("E1 X0 SAME"); }
        gPad->RedrawAxis();
      }
      // block label, right of the grid; y titles left
      cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(62); a.SetTextSize(1.20*T); a.SetTextAngle(-90); a.SetTextAlign(22);
      if(!csv && !allOnly) a.DrawLatex(1. - 0.45*rm, yTop - 0.5*blkH, cb == 0 ? "all" : Form("CSVv2 > %s", wpS));
      a.SetTextFont(42); a.SetTextAngle(90); a.SetTextSize((one ? 1.05 : 1.30)*T); a.SetTextAlign(22);
      a.DrawLatex(0.014, 0.5*(yTop + yMid), "fraction");
      a.DrawLatex(0.014, 0.5*(yMid + yBot), ratioTitle);
      if(csv){ a.SetTextAngle(0); a.SetTextSize(1.45*T); a.SetTextAlign(31); a.DrawLatex(1. - rm, yBot - xLabH + 0.004, isCsv ? "CSVv2 discriminant" : "muon #it{p}_{T}^{rel} (GeV)"); }
    }
    cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(62); a.SetTextSize(1.40*T); a.SetTextAlign(21);
    for(int w = 0; w < tshape::NG; w++) a.DrawLatex(lm + (w + 0.5)*iw, 1. - tm + 0.010*f, Form("%.0f#minus%.0f GeV", gLo[w], gHi[w]));
    a.SetTextFont(42); a.SetTextSize(1.45*T); a.SetTextAlign(31); if(!csv) a.DrawLatex(1. - rm, 0.012, "muon #it{p}_{T}^{rel} (GeV)");
    a.SetTextAlign(11);
    a.SetTextFont(61); a.SetTextSize(1.70*T); a.DrawLatex(lm, 1. - tm + 0.064*f, "CMS");
    a.SetTextFont(52); a.SetTextSize(1.35*T); a.DrawLatex(lm + 0.060, 1. - tm + 0.064*f, "Simulation Internal");
    a.SetTextFont(42); a.SetTextAlign(31);
    a.DrawLatex(1. - rm, 1. - tm + 0.064*f, Form("%s,  5.02 TeV,  muon-tagged anti-#it{k}_{T} #it{R} = 0.4 PF jets", sysName));
    savePdfTight(cv, out);
    printf("figure %s\n", out.Data());
}
} // namespace tshape


void plotTemplateShapesByFlavor_PF(double wp = 0.54, TString gsMode = "", bool tagOnly = false){
  using namespace tshape; using namespace plow; using namespace pcut;
  TString gsTag; if(!p2d::setGSMode(gsMode, gsTag)) return;
  const bool csv = !tagOnly;   // lower block: the CSVv2 distribution (2026-12-07); tagOnly keeps the ptRel shapes after the cut
  if(csv){ K = 25; for(int k = 0; k < K; k++) catUp[k] = (k + 1.)/K; catUp[K - 1] = 1.01; }   // the fit's CSVv2 bins
  else setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  const int NR = 1 + NC, NB = 2;   // systems; blocks: all muon-tagged jets, CSVv2-tagged
  const char *rName[NR] = {"PYTHIA 8, pp", "PYTHIA 8 + HYDJET, 50-80%", "PYTHIA 8 + HYDJET, 30-50%", "PYTHIA 8 + HYDJET, 10-30%", "PYTHIA 8 + HYDJET, 0-10%"};
  const char *rFile[NR] = {"pp", "PbPb_C4", "PbPb_C3", "PbPb_C2", "PbPb_C1"};
  const TString wpS = TString::Format("%.2f", wp), wpTag = TString("wp") + TString(wpS).ReplaceAll(".", "p");
  const TString bName[NB] = {"all muon-tagged jets", csv ? TString("CSVv2 distribution, all muon-tagged jets") : TString::Format("CSVv2 > %s", wpS.Data())};
  Cell cell[NR][NB][tshape::NG];
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: pp inputs\n"); return; }
    for(int w = 0; w < tshape::NG; w++){ Win X; if(!buildPP(fD, fM, gLo[w], gHi[w], X)) return;
      for(int b = 0; b < NB; b++) cell[0][b][w] = b == 1 && csv ? makeCsvCell(X, Form("pp_%d", w)) : makeCell(X, b == 0 ? -1 : 1, Form("pp_%d_%d", b, w)); }
  }
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
    for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
    if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
    for(int i = 0; i < NC; i++){
      const int c = NC - 1 - i;   // 50-80% first
      for(int w = 0; w < tshape::NG; w++){ Win X; double nb = 0., nl = 0.; if(!buildPb(fD, c, gLo[w], gHi[w], X, nb, nl)) return;
        for(int b = 0; b < NB; b++) cell[1 + i][b][w] = b == 1 && csv ? makeCsvCell(X, Form("%s_%d", cTag[c], w)) : makeCell(X, b == 0 ? -1 : 1, Form("%s_%d_%d", cTag[c], b, w)); }
    }
  }
  for(int b = 0; b < NB; b++){
    printf("\n%s: mean ptRel (GeV) b / c / light [effective MC entries b / c / light]\n", bName[b].Data());
    for(int r = 0; r < NR; r++){
      printf("  %-26s", rName[r]);
      for(int w = 0; w < tshape::NG; w++){ Cell &C = cell[r][b][w]; printf("  %.2f/%.2f/%.2f [%.0f/%.0f/%.0f]", C.mean[0], C.mean[1], C.mean[2], C.neff[0], C.neff[1], C.neff[2]); }
      printf("\n");
    }
  }

  const int colF[NF] = {TColor::GetColor(okabeHex[1]), TColor::GetColor(okabeHex[5]), TColor::GetColor(okabeHex[2])};   // b orange, c blue, light sky blue, as the fit grid
  const int ls[NF] = {1, 2, 3};   // solid b, dashed c, dotted light: the flavors stay apart without colour
  const char *legLab[NF] = {"b", "c", "light"};
  if(csv){   // ranges for the text: share below the loose point and the ratios to b at the two ends
    printf("\nCSVv2: share below %.2f b / c / light, and c/b, light/b below it and above 0.96\n", wp);
    for(int r = 0; r < NR; r++) for(int w = 0; w < tshape::NG; w++){ Cell &C = cell[r][1][w]; const int nLo = TMath::Nint(wp*K - 0.5), iT = (int)(0.96*K + 0.5) + 1;
      double lo[NF], hi[NF]; for(int F = 0; F < NF; F++){ lo[F] = C.s[F]->Integral(1, nLo); hi[F] = C.s[F]->Integral(iT, K); }
      printf("CSV %d %d  %.3f %.3f %.3f  lo %.2f %.2f  hi %.3f %.3f  bin1 %.1f %.1f  max %.1f %.1f\n", r, w, lo[0], lo[1], lo[2], lo[1]/lo[0], lo[2]/lo[0], hi[1]/hi[0], hi[2]/hi[0],
             C.r[1]->GetBinContent(3), C.r[2]->GetBinContent(3), C.r[1]->GetMaximum(), C.r[2]->GetMaximum()); }
  }
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/templateShapes/", repo); gSystem->mkdir(outDir, true);
  for(int r = 0; r < NR; r++) drawShapeFigure(cell[r], rFile[r], colF, ls, flLabel, legLab, "ratio / b", rName[r], wpS.Data(), 3.9,
                                              outDir + Form("templateShapesByFlavor_%s_", rFile[r]) + (csv ? TString("ptRelCSVv2") : wpTag) + gsTag + (tagOnly ? "_tagOnly" : "") + ".pdf", tagOnly, csv ? 12. : 0.);
}
