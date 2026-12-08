// MC TRUTH flavor fractions of muon-tagged jets AFTER the CSVv2 cut vs jet pT, pp and the four PbPb classes
// (2026-11-10, user: step 2 of Olga's 2026-11-03 proposal to fix c / b in the high jet-pT windows -- "get the MC truth
// fractions after the cut, before any fit; c/b and light/b vs jet pT; she expects a smooth, slowly changing trend").
//
// The truth is exactly what the nominal CSVv2-cut fit treats as MC truth (h_truth of fitPtRelCSVv2Cut_*), built by
// buildPP / buildPb of fitPtRelCSVv2Cut_lowPt_PF.C, but with the NATURAL g->bb share (gsMult = 0, gsShift = 0), so the
// b yield is the generator's:
//   pp:   PYTHIA DiJet, muon-tagged jets with ptRel 0-5 GeV, flavor yield in the CSVv2 > wp category
//   PbPb: PYTHIA+HYDJET, flavor yield = DiJet yield (all categories) x CSVv2 efficiency of the combined
//         DiJet + BJet + MuJet shape (the fit's construction: shapes by effective entries, yields from DiJet)
// Errors: pp from the tagged-category MC sums; PbPb = DiJet yield statistics (+) binomial efficiency error on the
// combined effective entries. Also printed: the same ratios before the cut (all muon-tagged jets) and DiJet alone.
//
// Figure figures/bPurity/PFJets_PbPb/csvV2/truthFractions/truthFlavorFractions_wp<cut>.pdf: columns pp, 50-80 ... 0-10%,
// rows b / all, c / b, light / b after the cut (the a + s ln(pT / 100 GeV) fit is printed only, not drawn, since 2026-11-10); output rootFiles/bPurityResults/truthFlavorFractions_PF_wp<cut>.root
// (h_<bAll|cb|lb>_<tag|all>_<sys>).
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyMCTruthFlavorFractions_CSVv2_PF.C(0.54)'
#include "fitPtRelCSVv2Cut_lowPt_PF.C"

namespace mtf {
const int NWT = 7;
const double wL[NWT] = {60., 70., 80., 100., 120., 150., 200.}, wH[NWT] = {70., 80., 100., 120., 150., 200., 300.};
// a flavor yield and its relative error
struct Y { double y = 0., rel = 0.; };
}

void studyMCTruthFlavorFractions_CSVv2_PF(double wp = 0.54){
  using namespace plow; using namespace pcut; using namespace mtf;
  p2d::gsMult = 0.; p2d::gsShift = 0.;   // natural g->bb share: the generator's b yield
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  const int NR = 1 + NC, NB = 2;   // blocks: 0 all muon-tagged jets, 1 CSVv2-tagged
  const char *rName[NR] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *rTag[NR] = {"pp", "C4", "C3", "C2", "C1"};
  const TString wpS = TString::Format("%.2f", wp), wpTag = TString("wp") + TString(wpS).ReplaceAll(".", "p");
  Y yv[NR][NB][NWT][NF];
  double djRat[NR][NWT][2] = {};   // DiJet-only tagged c/b, light/b (PbPb cross-check)
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: pp inputs\n"); return; }
    for(int w = 0; w < NWT; w++){ Win X; if(!buildPP(fD, fM, wL[w], wH[w], X)) return;
      for(int b = 0; b < NB; b++) for(int F = 0; F < NF; F++){
        double s = 0., v = 0.; for(int k = 0; k < K; k++) if(b == 0 || k == 1) for(int j = 0; j < nPR; j++){ s += X.t[F].n[k][j]; v += X.t[F].e2[k][j]; }
        yv[0][b][w][F].y = s; yv[0][b][w][F].rel = s > 0. ? sqrt(v)/s : 0.; }
    }
  }
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
    for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
    if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
    const int gOf[NF][2] = {{0, 1}, {2, -1}, {3, -1}};   // flavor -> groups (b = FC + GS)
    for(int i = 0; i < NC; i++){
      const int c = NC - 1 - i, r = 1 + i;   // 50-80% first
      for(int w = 0; w < NWT; w++){
        Win X; double nb = 0., nl = 0.; if(!buildPb(fD, c, wL[w], wH[w], X, nb, nl)) return;
        Arr dj[NG], sh[NG];
        for(int G = 0; G < NG; G++){ fillArr(fS[0], names(h3, gMembers[G], c), wL[w], wH[w], dj[G]); combined(G, c, wL[w], wH[w], sh[G]); }
        double djT[NF] = {};
        for(int F = 0; F < NF; F++){
          // DiJet yield and its error (all categories); effective entries of the combined shape in the tagged category
          double yD = 0., vD = 0., djTag = 0., ne = 0.;
          for(int g : gOf[F]){ if(g < 0) continue; Arr &a = dj[g];
            for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ yD += a.n[k][j]; vD += a.e2[k][j]; if(k == 1) djTag += a.n[k][j]; } }
          djT[F] = djTag;
          for(int g : gOf[F]){ if(g < 0) continue;   // combined-shape effective entries over all samples
            for(int s : gSamples[g]){ Arr a; fillArr(fS[s], names(h3, gMembers[g], c), wL[w], wH[w], a); ne += a.neff(); } }
          const double eps = X.t[F].eps[1], relY = yD > 0. ? sqrt(vD)/yD : 0.;
          const double relE = (eps > 0. && ne > 0.) ? sqrt(eps*(1. - eps)/ne)/eps : 0.;
          yv[r][0][w][F].y = X.t[F].tot; yv[r][0][w][F].rel = relY;
          yv[r][1][w][F].y = X.t[F].tot*eps; yv[r][1][w][F].rel = sqrt(relY*relY + relE*relE);
        }
        djRat[r][w][0] = djT[0] > 0. ? djT[1]/djT[0] : 0.; djRat[r][w][1] = djT[0] > 0. ? djT[2]/djT[0] : 0.;
      }
    }
  }
  // ratios
  auto rat = [&](const Y &a, const Y &b, double &e){ const double q = b.y > 0. ? a.y/b.y : 0.; e = q*sqrt(a.rel*a.rel + b.rel*b.rel); return q; };
  auto frac = [&](int r, int b, int w, int F, double &e){
    double t = 0.; for(int G = 0; G < NF; G++) t += yv[r][b][w][G].y;
    const double f = t > 0. ? yv[r][b][w][F].y/t : 0.;
    double v = 0.; for(int G = 0; G < NF; G++){ const double d = (G == F ? (1. - f) : -f)*yv[r][b][w][G].y/t; v += pow(d*yv[r][b][w][G].rel, 2); }
    e = sqrt(v); return f; };

  for(int b = NB - 1; b >= 0; b--){
    printf("\n================ %s ================\n", b == 1 ? Form("CSVv2 > %s (after the cut)", wpS.Data()) : "all muon-tagged jets (before the cut)");
    const char *qn[3] = {"b / all", "c / b", "light / b"};
    for(int q = 0; q < 3; q++){
      printf("-- %s\n  %-7s", qn[q], ""); for(int w = 0; w < NWT; w++) printf(" %13s", Form("%.0f-%.0f", wL[w], wH[w])); printf("\n");
      for(int r = 0; r < NR; r++){ printf("  %-7s", rName[r]);
        for(int w = 0; w < NWT; w++){ double e = 0., v = q == 0 ? frac(r, b, w, 0, e) : rat(yv[r][b][w][q], yv[r][b][w][0], e); printf(" %6.3f+-%.3f", v, e); }
        printf("\n"); }
    }
  }
  printf("\nPbPb DiJet ALONE, after the cut: c / b | light / b\n");
  for(int r = 1; r < NR; r++){ printf("  %-7s", rName[r]); for(int w = 0; w < NWT; w++) printf(" %.3f", djRat[r][w][0]); printf("  |"); for(int w = 0; w < NWT; w++) printf(" %.3f", djRat[r][w][1]); printf("\n"); }

  // ---- output file
  const TString outF = Form("%s/rootFiles/bPurityResults/truthFlavorFractions_PF_%s.root", repo, wpTag.Data());
  TFile *fo = TFile::Open(outF, "RECREATE");
  double edges[NWT + 1]; for(int w = 0; w < NWT; w++) edges[w] = wL[w]; edges[NWT] = wH[NWT - 1];
  TH1D *hq[3][NB][NR];
  for(int r = 0; r < NR; r++) for(int b = 0; b < NB; b++){
    const char *bt = b == 0 ? "all" : "tag", *qt[3] = {"bAll", "cb", "lb"};
    for(int q = 0; q < 3; q++){
      TH1D *h = new TH1D(Form("h_%s_%s_%s", qt[q], bt, rTag[r]), Form("MC truth %s, %s;jet p_{T} (GeV)", qt[q], bt), NWT, edges); h->SetDirectory(nullptr);
      for(int w = 0; w < NWT; w++){ double e = 0., v = q == 0 ? frac(r, b, w, 0, e) : rat(yv[r][b][w][q], yv[r][b][w][0], e); h->SetBinContent(w + 1, v); h->SetBinError(w + 1, e); }
      h->Write(); hq[q][b][r] = h;
    }
  }
  // c / b after the cut vs ln(pT / 100 GeV): straight-line fit over 60-300 GeV, and the extrapolation test of step 4
  // done in MC itself: fit 80-150 GeV (the three "first" windows of the 80-300 GeV set), extrapolate to 150-200, 200-300
  printf("\nc / b after the cut vs ln(pT/100): fit 60-300 [a, slope per unit ln pT, chi2/ndf]; fit 80-150 extrapolated vs truth at 150-200, 200-300\n");
  double fitA[NR] = {}, fitS[NR] = {};
  for(int r = 0; r < NR; r++){
    TH1D *h = hq[1][1][r];
    auto lfit = [&](int w1, int w2, double &a, double &sl, double &ea, double &es, double &cov, double &chi2, int &ndf){
      double S = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
      for(int w = w1; w <= w2; w++){ const double x = log(sqrt(wL[w]*wH[w])/100.), y = h->GetBinContent(w + 1), e = h->GetBinError(w + 1), q = 1./(e*e);
        S += q; Sx += q*x; Sy += q*y; Sxx += q*x*x; Sxy += q*x*y; }
      const double D = S*Sxx - Sx*Sx; sl = (S*Sxy - Sx*Sy)/D; a = (Sxx*Sy - Sx*Sxy)/D; es = sqrt(S/D); ea = sqrt(Sxx/D); cov = -Sx/D;
      chi2 = 0.; for(int w = w1; w <= w2; w++){ const double x = log(sqrt(wL[w]*wH[w])/100.); chi2 += pow((h->GetBinContent(w + 1) - a - sl*x)/h->GetBinError(w + 1), 2); }
      ndf = w2 - w1 - 1; };
    double a, sl, ea, es, cov, chi2; int ndf;
    lfit(0, NWT - 1, a, sl, ea, es, cov, chi2, ndf); fitA[r] = a; fitS[r] = sl;
    printf("  %-7s full: a %.3f+-%.3f  slope %.3f+-%.3f  chi2 %.1f/%d |", rName[r], a, ea, sl, es, chi2, ndf);
    lfit(2, 4, a, sl, ea, es, cov, chi2, ndf);
    for(int w = 5; w < NWT; w++){ const double x = log(sqrt(wL[w]*wH[w])/100.), p = a + sl*x, ep = sqrt(ea*ea + x*x*es*es + 2.*x*cov);
      printf("  %.0f-%.0f: extrap %.3f+-%.3f truth %.3f+-%.3f (%+.1f sigma)", wL[w], wH[w], p, ep, h->GetBinContent(w + 1), h->GetBinError(w + 1), (h->GetBinContent(w + 1) - p)/sqrt(ep*ep + pow(h->GetBinError(w + 1), 2))); }
    printf("\n");
  }
  fo->cd();
  TNamed info("info", Form("MC truth flavor fractions of muon-tagged jets, ptRel 0-5 GeV, natural g->bb share; tag = CSVv2 > %s. pp PYTHIA DiJet (%s); PbPb PYTHIA+HYDJET DiJet yields x combined DiJet/BJet/MuJet CSVv2 efficiency (%s)", wpS.Data(), mcName, phFmt));
  info.Write(); fo->Close(); printf("\nwrote %s\n", outF.Data());

  // ---- figure: columns systems, rows b / all, c / b, light / b after the cut
  const int NROW = 3;
  const char *yT[NROW] = {"b / all", "c / b", "light / b"};
  const double yMax[NROW] = {1.0, 0.6, 0.12};
  const double lm = 0.075, rm = 0.015, bm = 0.10, tm = 0.075, T = 0.030;
  const double iw = (1. - lm - rm)/NR, ih = (1. - bm - tm)/NROW;
  TCanvas *cv = new TCanvas("cvMTF", "", 2600, 1600);
  const int col = TColor::GetColor(okabeHex[5]);
  for(int row = 0; row < NROW; row++) for(int r = 0; r < NR; r++){
    const double x1 = r == 0 ? 0. : lm + r*iw, x2 = r == NR - 1 ? 1. : lm + (r + 1)*iw, y2 = row == 0 ? 1. : 1. - tm - row*ih, y1 = row == NROW - 1 ? 0. : 1. - tm - (row + 1)*ih;
    const double pw = x2 - x1, ph = y2 - y1, sz = T/ph;
    cv->cd(); TPad *p = new TPad(Form("pm_%d_%d", row, r), "", x1, y1, x2, y2); p->Draw(); p->cd();
    p->SetLeftMargin(r == 0 ? lm/pw : 0.); p->SetRightMargin(r == NR - 1 ? rm/pw : 0.);
    p->SetTopMargin(row == 0 ? tm/ph : 0.); p->SetBottomMargin(row == NROW - 1 ? bm/ph : 0.); p->SetTicks(1, 1);   // linear jet-pT axis (2026-11-10, user)
    TH1F *fr = gPad->DrawFrame(50., 0., 310., yMax[row]);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); }
    fr->GetYaxis()->SetLabelSize(r == 0 ? 0.85*sz : 0.); fr->GetXaxis()->SetLabelSize(row == NROW - 1 ? 0.85*sz : 0.);
    fr->GetYaxis()->SetNdivisions(505); fr->GetXaxis()->SetNdivisions(503); if(r != NR - 1) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);
    if(row > 0) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);
    fr->GetXaxis()->SetTickLength(16./(ph*cv->GetWh())); fr->GetYaxis()->SetTickLength(16./(pw*cv->GetWw()));
    TGraphErrors *g = new TGraphErrors();
    for(int w = 0; w < NWT; w++){ g->SetPoint(w, 0.5*(wL[w] + wH[w]), hq[row][1][r]->GetBinContent(w + 1)); g->SetPointError(w, 0.5*(wH[w] - wL[w]), hq[row][1][r]->GetBinError(w + 1)); }
    g->SetMarkerStyle(20); g->SetMarkerSize(3.6); g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(3); g->Draw("P SAME");
    gPad->RedrawAxis();
    if(row == 0){ TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.85*sz); la.SetTextAlign(13); la.DrawLatex((r == 0 ? lm/pw : 0.) + 0.05, 1. - tm/ph - 0.05, rName[r]); }

  }
  cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(T); a.SetTextAngle(90); a.SetTextAlign(22);
  for(int row = 0; row < NROW; row++) a.DrawLatex(0.018, 1. - tm - (row + 0.5)*ih + (row == NROW - 1 ? 0.5*bm : 0.), yT[row]);
  a.SetTextAngle(0); a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.012, "jet #it{p}_{T} (GeV)");
  a.SetTextAlign(11); a.SetTextFont(61); a.SetTextSize(1.2*T); a.DrawLatex(lm, 1. - 0.60*tm, "CMS");
  a.SetTextFont(52); a.SetTextSize(T); a.DrawLatex(lm + 0.058, 1. - 0.60*tm, "Simulation Internal");
  a.SetTextFont(42); a.SetTextAlign(31); a.DrawLatex(1. - rm, 1. - 0.60*tm, Form("MC truth, muon-tagged jets, CSVv2 > %s", wpS.Data()));
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/truthFractions/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + "truthFlavorFractions_" + wpTag + ".pdf");
  printf("figure %struthFlavorFractions_%s.pdf\n", outDir.Data(), wpTag.Data());
}
