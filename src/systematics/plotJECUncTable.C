// JEC uncertainty of ONE uncertainty table vs jet pT, in |eta| slices of a fixed width
// (2026-12-03, user: the 13 TeV Fall15_25nsV2 DATA AK4PFchs table, slices of 0.2).
//
// The uncertainty in each |eta| slice is the uniform average over the slice, both signs of eta, on a
// 0.01 grid (as plotJEUSys_PF.C does for the analysis tables); with 0.2 slices on a table binned at 0.2
// that is the mean of the +eta and -eta bins. Two panels sharing the y axis: |eta| < split (left) and
// split to etaMax (right). pT on a log axis: the table spans 9 GeV to 3.3 TeV. Symmetric tables only
// (the up and down errors of the Fall15 table are equal; the "up" column is drawn).
//
// Usage (from src/systematics/):
//   root -l -b -q 'plotJECUncTable.C("/home/clayton/Downloads/Fall15_25nsV2_DATA_Uncertainty_AK4PFchs.txt")'
//   args: table, eta step (0.2), etaMax (3.0), panel split (1.6, the analysis acceptance), pT range, out name,
//         label drawn in the panel, logX; etaMax <= split = one panel. Analysis-acceptance version (user):
//   root -l -b -q 'plotJECUncTable.C("<table>", 0.2, 1.6, 1.6, 60., 500., "JECUnc_Fall15_25nsV2_DATA_AK4PFchs_eta1p6", "Fall15_25nsV2 DATA, AK4PFchs", false)'
// Figure: figures/systematics/JEU/<outName>.pdf
#include "../../headers/plotting/plotStyle.h"
#include "../../JetEnergyCorrections/JetUncertainty.h"

void plotJECUncTable(const char *table = "/home/clayton/Downloads/Fall15_25nsV2_DATA_Uncertainty_AK4PFchs.txt",
                     double etaStep = 0.2, double etaMax = 3.0, double split = 1.6,
                     double ptLo = 15., double ptHi = 3000.,
                     const char *outName = "JECUnc_Fall15_25nsV2_DATA_AK4PFchs",
                     const char *tableLabel = "Fall15_25nsV2 DATA, AK4PFchs", bool logX = true){
  if(gSystem->AccessPathName(table)){ printf("ERROR: %s not found\n", table); return; }
  initPlotStyle();
  const char *figDir = "../../figures/systematics/JEU";
  gSystem->mkdir(figDir, true);
  JetUncertainty U(table);

  std::vector<double> eLo, eHi;
  for(double x = 0.; x < etaMax - 1e-6; x += etaStep){ eLo.push_back(x); eHi.push_back(std::min(etaMax, x + etaStep)); }
  const int nE = eLo.size();

  // pT grid (log- or linear-spaced)
  const int nPt = 200;
  std::vector<TGraph*> g(nE); double yMax = 0.;
  printf("\n  JEC uncertainty (%%), %s, slice mean\n  %-14s", table, "|eta|");
  const double ptPr[] = {20., 30., 50., 80., 100., 150., 200., 300., 500., 1000.};
  for(double p : ptPr) printf(" %7.0f", p);
  printf("  (GeV)\n");
  auto unc = [&](double pt, double lo, double hi){
    double s = 0.; int n = 0;
    for(int sg = -1; sg <= 1; sg += 2) for(double x = lo + 0.005; x < hi; x += 0.01){
      U.SetJetPT(pt); U.SetJetEta(sg*x); U.SetJetPhi(0.);
      s += 100.*U.GetUncertainty().second; n++;
    }
    return s/n;
  };
  for(int e = 0; e < nE; e++){
    g[e] = new TGraph();
    for(int i = 0; i <= nPt; i++){
      const double pt = logX ? ptLo*std::pow(ptHi/ptLo, double(i)/nPt) : ptLo + (ptHi - ptLo)*i/nPt;
      const double v = unc(pt, eLo[e], eHi[e]);
      g[e]->SetPoint(i, pt, v); yMax = std::max(yMax, v);
    }
    printf("  %.1f-%.1f      ", eLo[e], eHi[e]);
    for(double p : ptPr) printf(" %7.2f", unc(p, eLo[e], eHi[e]));
    printf("\n");
  }

  // colors: kViridis within each panel, so neighbouring slices stay distinguishable
  gStyle->SetPalette(kViridis);
  const int nc = TColor::GetNumberOfColors();
  std::vector<int> panelOf(nE), idxIn(nE); int nIn[2] = {0, 0};
  for(int e = 0; e < nE; e++){ panelOf[e] = eLo[e] < split - 1e-6 ? 0 : 1; idxIn[e] = nIn[panelOf[e]]++; }
  const int lsty[2] = {1, 1};
  for(int e = 0; e < nE; e++){
    const int k = panelOf[e];
    const int col = TColor::GetColorPalette(int((0.92*idxIn[e]/std::max(1, nIn[k] - 1))*(nc - 1)));
    g[e]->SetLineColor(col); g[e]->SetLineWidth(3); g[e]->SetLineStyle(lsty[k]);
  }

  const int nPan = nIn[1] > 0 ? 2 : 1;
  TCanvas *c = new TCanvas("cJECUnc", "", nPan == 2 ? 1500 : 900, nPan == 2 ? 720 : 750);
  const double lm = nPan == 2 ? 0.09 : 0.13, rm = nPan == 2 ? 0.02 : 0.03, tm = 0.085, bm = 0.14,
               xs = nPan == 2 ? lm + (1. - lm - rm)/2. : 1.;
  const double yTop = nIn[1] > 0 ? std::ceil(yMax*1.35) : std::ceil(yMax*1.9*2.)/2.;
  for(int k = 0; k < nPan; k++){
    c->cd();
    TPad *pd = new TPad(Form("pJECUnc%d", k), "", k == 0 ? 0. : xs, 0., k == 0 ? xs : 1., 1.);
    const double pw = k == 0 ? xs : 1. - xs;
    pd->SetMargin(k == 0 ? lm/pw : 0., k == 0 && nPan == 2 ? 0. : rm/pw, bm, tm); pd->SetTicks(1, 1); pd->SetLogx(logX); pd->Draw(); pd->cd();
    TH1F *fr = pd->DrawFrame(ptLo, 0., (k == 0 && nPan == 2) ? ptHi - 1e-3*(ptHi - ptLo) : ptHi, yTop);
    fr->GetXaxis()->SetTitle("Jet #it{p}_{T} (GeV)"); fr->GetYaxis()->SetTitle(k == 0 ? "JEC uncertainty (%)" : "");
    const double ts = 0.052;
    fr->GetXaxis()->SetTitleSize(ts); fr->GetXaxis()->SetLabelSize(ts*0.9); fr->GetXaxis()->SetTitleOffset(1.1);
    if(logX){ fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); }
    fr->GetYaxis()->SetTitleSize(ts); fr->GetYaxis()->SetLabelSize(k == 0 ? ts*0.9 : 0.); fr->GetYaxis()->SetTitleOffset(1.0);
    fr->GetXaxis()->SetTickLength(0.02); fr->GetYaxis()->SetTickLength(0.015);
    for(int e = 0; e < nE; e++) if(panelOf[e] == k) g[e]->Draw("l same");
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(ts*0.95);
    const double xL = pd->GetLeftMargin() + 0.04, xR = 1. - pd->GetRightMargin() - 0.04, yT = 1. - tm - 0.075;
    t.SetTextAlign(11);
    t.DrawLatex(xL, yT, k == 0 ? tableLabel : "anti-#it{k}_{T} #it{R} = 0.4");
    if(nPan == 1) t.DrawLatex(xL, yT - 0.065, "anti-#it{k}_{T} #it{R} = 0.4");
    const int nCol = 2, nRow = (nIn[k] + nCol - 1)/nCol;
    const double rowH = nPan == 2 ? 0.066 : 0.060;
    const double lgW = nPan == 2 ? 0.62 : 0.70;
    TLegend *lg = makeLegend(xR - lgW, yT - (nPan == 1 ? 0.10 : 0.04) - rowH*nRow, xR, yT - (nPan == 1 ? 0.10 : 0.04), ts*(nPan == 2 ? 0.82 : 0.72));
    lg->SetNColumns(nCol);
    for(int e = 0; e < nE; e++) if(panelOf[e] == k)
      lg->AddEntry(g[e], eLo[e] < 1e-6 ? Form("|#it{#eta}| < %.1f", eHi[e]) : Form("%.1f < |#it{#eta}| < %.1f", eLo[e], eHi[e]), "l");
    lg->Draw();
  }
  c->cd();
  TLatex t; t.SetNDC(); t.SetTextAlign(11);
  const double sc = nPan == 2 ? 1.15 : 1.;
  const double y = 1. - tm + 0.018*sc;
  t.SetTextFont(61); t.SetTextSize(0.055*sc); t.DrawLatex(lm, y, "CMS");
  t.SetTextFont(52); t.SetTextSize(0.042*sc); t.DrawLatex(lm + 0.135*sc*(double(c->GetWh())/c->GetWw()), y, "Internal");
  savePdfTight(c, Form("%s/%s.pdf", figDir, outName));
}
