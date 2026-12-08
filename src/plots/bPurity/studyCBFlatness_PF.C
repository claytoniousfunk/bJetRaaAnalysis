// FLATNESS of the c / b muon ptRel template ratio above a ptRel threshold, per jet-pT window, pp and the four PbPb
// classes (2026-11-10, user: first step of Olga's high-pT proposal from the 2026-11-03 meeting -- "find where the
// templates stop separating ... where the ratio to b becomes flat, which indicates no distinguishing power. Quantify
// the flatness above some muon pTrel for the c/b. Ignore light for now").
//
// Templates: exactly those of the nominal CSVv2-cut fit and of the AN template-shape figures (Figs. templateShapes_*),
// built by buildPP / buildPb of fitPtRelCSVv2Cut_lowPt_PF.C and makeCell of plotTemplateShapesByFlavor_PF.C (included):
// unit area over ptRel 0-5 GeV in 0.5 GeV bins, b = FC + g->bb at the natural share x 1.175. Nothing is fitted to data.
// Two samples: CSVv2 > wp (the fit templates) and all muon-tagged jets (same physics, ~10-100 x the MC statistics,
// to tell a flat ratio from an unconstrained one).
//
// Per cell and threshold x0 (bins with ptRel > x0, up to 5 GeV), see flatness() below:
//   * fractional c / b slope per GeV from the conditional means above x0, k = (<x>_c - <x>_b) / Var_b(x); flat = 0
//   * shape chi2 of b and c renormalized above x0, with p-value
//   * plateau level T_c / T_b (tail fractions of the 0-5 GeV unit-area shapes): the normalization lever the tail keeps
//     even when its SHAPES are equal; 1 = none
//   * the b - c separation <S^2> = 1/2 sum (b - c)^2 / (b + c) over 0-5 GeV, and the part from the bins above x0
// MC statistical errors only, bins treated as independent.
//
// Figure (figures/bPurity/PFJets_PbPb/csvV2/cbFlatness/cbFlatness_wp<cut>.pdf): columns pp, 50-80 ... 0-10%; rows
// c / b slope above 1.0 and 1.5 GeV, tail c / b above 1.5 GeV, separation over 0-5 GeV; CSVv2 > wp only (orange, since
// 2026-11-10; the all-jets numbers are in the printout and file). Output: rootFiles/bPurityResults/cbFlatness_PF_wp<cut>.root (h_slope_, h_pConst_ (shape-chi2 p), h_sepFrac_,
// h_cbTail_ (T_c / T_b) _<all|tag>_x<x0>_<sys>, h_sep_<all|tag>_<sys>).
// 2nd argument: g->bb mode of the b template (setGSMode: "" nominal x 1.175, "abs" natural + 0.175 -> _gsAbs, "nat" -> _gsNat).
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyCBFlatness_PF.C(0.54)'
#define TSHAPE_OLD_WINDOWS   // this study is on the 60-300 GeV windows
#include "plotTemplateShapesByFlavor_PF.C"

namespace cbf {
const int NX = 5;
const double x0s[NX] = {0.5, 1.0, 1.5, 2.0, 2.5};
struct Flat { double slope = 0., eSlope = 0., r0 = 0., eR0 = 0., chi2c = 0., pc = 0., sepFrac = 0., sepTot = 0., Tb = 0., Tc = 0.; int ndf = 0; };
// c/b of the unit-area shapes in cell C (curve 1 over curve 0) above x0 (bins with low edge >= x0):
//   slope  = fractional c/b slope per GeV, first order: c = b (1 + k (x - <x>_b))  =>  k = (<x>_c - <x>_b) / Var_b(x),
//            from the conditional means above x0 (integrals: robust against lumpy weighted bins, unlike a weighted fit
//            to bin-by-bin ratios, which is pulled low where the ratio fluctuates low)
//   r0     = plateau level T_c / T_b (tail fractions of the unit-area shapes): 1 = the tail carries no normalization lever
//   chi2c  = shape test of b and c renormalized above x0, sum (b^ - c^)^2 / (e_b^2 + e_c^2), ndf = n - 1
//   sepTot = <S^2> = 1/2 sum (b - c)^2 / (b + c) over 0-5 GeV; sepFrac = part from the bins above x0
Flat flatness(const tshape::Cell &C, double x0){
  Flat R; const TH1D *b = C.s[0], *c = C.s[1];
  const int N = b->GetNbinsX();
  double sepA = 0., sepT = 0., eTb2 = 0., eTc2 = 0.;
  for(int j = 1; j <= N; j++){
    const double bb = b->GetBinContent(j), cc = c->GetBinContent(j);
    const bool above = b->GetXaxis()->GetBinLowEdge(j) >= x0 - 1e-9;
    if(bb + cc > 0.){ const double s = 0.5*pow(bb - cc, 2)/(bb + cc); sepT += s; if(above) sepA += s; }
    if(above){ R.Tb += bb; R.Tc += cc; eTb2 += pow(b->GetBinError(j), 2); eTc2 += pow(c->GetBinError(j), 2); }
  }
  R.sepTot = sepT; R.sepFrac = sepT > 0. ? sepA/sepT : 0.;
  if(R.Tb <= 0. || R.Tc <= 0.) return R;
  R.r0 = R.Tc/R.Tb; R.eR0 = R.r0*sqrt(eTb2/(R.Tb*R.Tb) + eTc2/(R.Tc*R.Tc));
  double mb = 0., mc = 0.;
  for(int j = 1; j <= N; j++) if(b->GetXaxis()->GetBinLowEdge(j) >= x0 - 1e-9){ const double x = b->GetBinCenter(j); mb += x*b->GetBinContent(j); mc += x*c->GetBinContent(j); }
  mb /= R.Tb; mc /= R.Tc;
  double vb = 0., emb2 = 0., emc2 = 0.; int n = 0;
  for(int j = 1; j <= N; j++) if(b->GetXaxis()->GetBinLowEdge(j) >= x0 - 1e-9){
    const double x = b->GetBinCenter(j);
    vb += pow(x - mb, 2)*b->GetBinContent(j)/R.Tb;
    emb2 += pow((x - mb)*b->GetBinError(j)/R.Tb, 2); emc2 += pow((x - mc)*c->GetBinError(j)/R.Tc, 2);
    const double bh = b->GetBinContent(j)/R.Tb, ch = c->GetBinContent(j)/R.Tc, e2 = pow(b->GetBinError(j)/R.Tb, 2) + pow(c->GetBinError(j)/R.Tc, 2);
    if(e2 > 0.){ R.chi2c += pow(bh - ch, 2)/e2; n++; }
  }
  if(vb <= 0.) return R;
  R.slope = (mc - mb)/vb; R.eSlope = sqrt(emb2 + emc2)/vb;
  R.ndf = n - 1; R.pc = R.ndf > 0 ? TMath::Prob(R.chi2c, R.ndf) : 0.;
  return R;
}
} // namespace cbf

void studyCBFlatness_PF(double wp = 0.54, TString gsMode = ""){
  using namespace tshape; using namespace plow; using namespace pcut; using namespace cbf;
  TString gsTag; if(!p2d::setGSMode(gsMode, gsTag)) return;
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  const int NR = 1 + NC, NB = 2;   // systems; blocks: 0 all muon-tagged jets, 1 CSVv2-tagged
  const char *rName[NR] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const char *rTag[NR] = {"pp", "C4", "C3", "C2", "C1"};
  const TString wpS = TString::Format("%.2f", wp), wpTag = TString("wp") + TString(wpS).ReplaceAll(".", "p");
  const char *bName[NB] = {"all muon-tagged jets", "CSVv2-tagged"};
  Cell cell[NR][NB][tshape::NG];
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: pp inputs\n"); return; }
    for(int w = 0; w < tshape::NG; w++){ Win X; if(!buildPP(fD, fM, gLo[w], gHi[w], X)) return;
      for(int b = 0; b < NB; b++) cell[0][b][w] = makeCell(X, b == 0 ? -1 : 1, Form("pp_%d_%d", b, w), 2); }
  }
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
    for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
    if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
    for(int i = 0; i < NC; i++){
      const int c = NC - 1 - i;   // 50-80% first
      for(int w = 0; w < tshape::NG; w++){ Win X; double nb = 0., nl = 0.; if(!buildPb(fD, c, gLo[w], gHi[w], X, nb, nl)) return;
        for(int b = 0; b < NB; b++) cell[1 + i][b][w] = makeCell(X, b == 0 ? -1 : 1, Form("%s_%d_%d", cTag[c], b, w), 2); }
    }
  }
  Flat F[NR][NB][tshape::NG][NX];
  for(int r = 0; r < NR; r++) for(int b = 0; b < NB; b++) for(int w = 0; w < tshape::NG; w++) for(int x = 0; x < NX; x++) F[r][b][w][x] = flatness(cell[r][b][w], x0s[x]);

  // ---- printout
  for(int b = NB - 1; b >= 0; b--){
    printf("\n================ %s (%s) ================\n", bName[b], b == 1 ? Form("CSVv2 > %s, the fit templates", wpS.Data()) : "no CSVv2 requirement");
    printf("effective MC entries b / c and mean ptRel b / c (GeV) per window\n");
    for(int r = 0; r < NR; r++){ printf("  %-7s", rName[r]);
      for(int w = 0; w < tshape::NG; w++){ const Cell &C = cell[r][b][w]; printf(" | %5.0f/%5.0f %.2f/%.2f", C.neff[0], C.neff[1], C.mean[0], C.mean[1]); }
      printf("\n"); }
    printf("separation <S^2> over 0-5 GeV per window (0 = identical shapes)\n");
    for(int r = 0; r < NR; r++){ printf("  %-7s", rName[r]); for(int w = 0; w < tshape::NG; w++) printf("  %.3f", F[r][b][w][0].sepTot); printf("\n"); }
    for(int x = 0; x < NX; x++){
      printf("-- above ptRel %.1f GeV: fractional c/b slope (%%/GeV) +- err [pull] ; shape chi2/ndf (p) ; plateau T_c/T_b ; sep. frac. above ; T_b / T_c\n", x0s[x]);
      printf("  %-7s", ""); for(int w = 0; w < tshape::NG; w++) printf(" | %-46s", Form("%.0f-%.0f GeV", gLo[w], gHi[w])); printf("\n");
      for(int r = 0; r < NR; r++){ printf("  %-7s", rName[r]);
        for(int w = 0; w < tshape::NG; w++){ const Flat &q = F[r][b][w][x];
          printf(" | %+6.1f+-%4.1f [%+4.1f] %4.1f/%d(%.2f) %.2f %.2f %.2f/%.2f", 100.*q.slope, 100.*q.eSlope, q.eSlope > 0. ? q.slope/q.eSlope : 0., q.chi2c, q.ndf, q.pc, q.r0, q.sepFrac, q.Tb, q.Tc); }
        printf("\n"); }
    }
  }

  // ---- output file
  const TString outF = Form("%s/rootFiles/bPurityResults/cbFlatness_PF_%s%s.root", repo, wpTag.Data(), gsTag.Data());
  TFile *fo = TFile::Open(outF, "RECREATE");
  double edges[tshape::NG + 1]; for(int w = 0; w < tshape::NG; w++) edges[w] = gLo[w]; edges[tshape::NG] = gHi[tshape::NG - 1];
  for(int r = 0; r < NR; r++) for(int b = 0; b < NB; b++){
    const char *bt = b == 0 ? "all" : "tag";
    TH1D *hs = new TH1D(Form("h_sep_%s_%s", bt, rTag[r]), "b-c separation <S^2> over 0-5 GeV;jet p_{T} (GeV)", tshape::NG, edges);
    for(int w = 0; w < tshape::NG; w++) hs->SetBinContent(w + 1, F[r][b][w][0].sepTot);
    hs->Write();
    for(int x = 0; x < NX; x++){
      const TString xt = TString::Format("%.1f", x0s[x]).ReplaceAll(".", "p");
      TH1D *h1 = new TH1D(Form("h_slope_%s_x%s_%s", bt, xt.Data(), rTag[r]), Form("fractional c/b slope above %.1f GeV (1/GeV);jet p_{T} (GeV)", x0s[x]), tshape::NG, edges);
      TH1D *h2 = new TH1D(Form("h_pConst_%s_x%s_%s", bt, xt.Data(), rTag[r]), Form("p-value of a constant c/b above %.1f GeV;jet p_{T} (GeV)", x0s[x]), tshape::NG, edges);
      TH1D *h3 = new TH1D(Form("h_sepFrac_%s_x%s_%s", bt, xt.Data(), rTag[r]), Form("fraction of the b-c separation above %.1f GeV;jet p_{T} (GeV)", x0s[x]), tshape::NG, edges);
      TH1D *h4 = new TH1D(Form("h_cbTail_%s_x%s_%s", bt, xt.Data(), rTag[r]), Form("mean c/b above %.1f GeV;jet p_{T} (GeV)", x0s[x]), tshape::NG, edges);
      for(int w = 0; w < tshape::NG; w++){ const Flat &q = F[r][b][w][x];
        h1->SetBinContent(w + 1, q.slope); h1->SetBinError(w + 1, q.eSlope); h2->SetBinContent(w + 1, q.pc);
        h3->SetBinContent(w + 1, q.sepFrac); h4->SetBinContent(w + 1, q.r0); h4->SetBinError(w + 1, q.eR0); }
      for(TH1D *h : {h1, h2, h3, h4}) h->Write();
    }
  }
  TNamed info("info", Form("c/b muon ptRel template ratio flatness, CSVv2 > %s templates (tag) and all muon-tagged jets (all), templates of the nominal CSVv2-cut fit (b natural g->bb x %.3f)", wpS.Data(), gsMult));
  info.Write(); fo->Close(); printf("\nwrote %s\n", outF.Data());

  // ---- figure: columns systems; rows (0) fractional c/b slope above 1.0 GeV, (1) above 1.5 GeV, (2) plateau level
  //      T_c / T_b above 1.5 GeV, (3) b - c separation <S^2> over 0-5 GeV
  const int xRow[2] = {1, 2}, NROW = 4;
  const double lm = 0.075, rm = 0.015, bm = 0.085, tm = 0.075, T = 0.024;
  const double iw = (1. - lm - rm)/NR, ih = (1. - bm - tm)/NROW;
  TCanvas *cv = new TCanvas("cvCBF", "", 2600, 2000);
  const int colT = TColor::GetColor(okabeHex[5]), colA = TColor::GetColor(okabeHex[1]);
  TLegend *lg = nullptr;
  for(int row = 0; row < NROW; row++) for(int r = 0; r < NR; r++){
    const double x1 = r == 0 ? 0. : lm + r*iw, x2 = r == NR - 1 ? 1. : lm + (r + 1)*iw, y2 = row == 0 ? 1. : 1. - tm - row*ih, y1 = row == NROW - 1 ? 0. : 1. - tm - (row + 1)*ih;
    const double pw = x2 - x1, ph = y2 - y1;
    cv->cd(); TPad *p = new TPad(Form("pf_%d_%d", row, r), "", x1, y1, x2, y2); p->Draw(); p->cd();
    p->SetLeftMargin(r == 0 ? lm/pw : 0.); p->SetRightMargin(r == NR - 1 ? rm/pw : 0.);
    p->SetTopMargin(row == 0 ? tm/ph : 0.); p->SetBottomMargin(row == NROW - 1 ? bm/ph : 0.); p->SetTicks(1, 1);
    const bool sepRow = row == NROW - 1, levRow = row == 2;
    const double yLo = (sepRow || levRow) ? 0. : -85., yHi = sepRow ? 0.27 : levRow ? 1.15 : 45.;
    TH1F *fr = gPad->DrawFrame(55., yLo, 320., yHi); p->SetLogx();
    const double sz = T/ph;
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); }
    fr->GetYaxis()->SetLabelSize(r == 0 ? 0.85*sz : 0.); fr->GetXaxis()->SetLabelSize(sepRow ? 0.85*sz : 0.);
    fr->GetYaxis()->SetNdivisions(505); fr->GetXaxis()->SetNdivisions(506); fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); if(r != NR - 1) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);
    if(row > 0) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);
    fr->GetXaxis()->SetTickLength(16./(ph*cv->GetWh())); fr->GetYaxis()->SetTickLength(16./(pw*cv->GetWw()));
    TLine *z = new TLine(55., levRow ? 1. : 0., 320., levRow ? 1. : 0.); z->SetLineStyle(2); z->SetLineWidth(2); if(!sepRow) z->Draw();
    for(int b = 1; b < NB; b++){   // 2026-11-10 (user): CSVv2-tagged only, in orange; the all-jets numbers stay in the printout and file
      TGraphErrors *g = new TGraphErrors();
      for(int w = 0; w < tshape::NG; w++){
        const double xc = sqrt(gLo[w]*gHi[w]);
        if(sepRow){ g->SetPoint(w, xc, F[r][b][w][2].sepTot); g->SetPointError(w, 0., 0.); }
        else if(levRow){ const Flat &q = F[r][b][w][2]; g->SetPoint(w, xc, q.r0); g->SetPointError(w, 0., q.eR0); }
        else { const Flat &q = F[r][b][w][xRow[row]]; g->SetPoint(w, xc, 100.*q.slope); g->SetPointError(w, 0., 100.*q.eSlope); }
      }
      const int col = b == 1 ? colA : colT;
      g->SetMarkerStyle(b == 1 ? 20 : 24); g->SetMarkerSize(3.6); g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(3);
      g->Draw("P SAME");
      if(row == 0 && r == 0 && b == 1){ lg = new TLegend(0.55, 1. - 0.75*tm, 0.99, 1. - 0.15*tm); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(T);
        lg->AddEntry(g, Form("CSVv2 > %s (fit templates)", wpS.Data()), "pe"); }
    }
    gPad->RedrawAxis();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.85*sz); la.SetTextAlign(13);
    const double xl = (r == 0 ? lm/pw : 0.) + 0.05, yt = 1. - (row == 0 ? tm/ph : 0.) - 0.05;
    if(row == 0) la.DrawLatex(xl, yt, rName[r]);
    if(r == NR - 1){ const double yb = (row == NROW - 1 ? bm/ph : 0.) + 0.06; la.SetTextAlign(sepRow ? 33 : 31); la.DrawLatex(1. - rm/pw - 0.04, sepRow ? yt : yb, sepRow ? "0 < #it{p}_{T}^{rel} < 5 GeV" : Form("#it{p}_{T}^{rel} > %.1f GeV", levRow ? 1.5 : x0s[xRow[row]])); }
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(T); a.SetTextAngle(90); a.SetTextAlign(22);
  a.DrawLatex(0.018, 1. - tm - 1.0*ih, "c / b slope above #it{p}_{T}^{rel} cut (% per GeV)");
  a.DrawLatex(0.018, 1. - tm - 2.5*ih, "tail c / b");
  a.DrawLatex(0.018, 1. - tm - 3.5*ih + 0.3*bm, "#LTS^{2}#GT_{bc}");
  a.SetTextAngle(0); a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.012, "jet #it{p}_{T} (GeV)");
  a.SetTextAlign(11); a.SetTextFont(61); a.SetTextSize(1.2*T); a.DrawLatex(lm, 1. - 0.60*tm, "CMS");
  a.SetTextFont(52); a.SetTextSize(T); a.DrawLatex(lm + 0.058, 1. - 0.60*tm, "Simulation Internal");
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/cbFlatness/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + "cbFlatness_" + wpTag + gsTag + ".pdf");
  printf("figure %scbFlatness_%s%s.pdf\n", outDir.Data(), wpTag.Data(), gsTag.Data());
}
