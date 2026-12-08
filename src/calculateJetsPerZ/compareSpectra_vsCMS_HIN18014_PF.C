// Our nominal inclusive-jet SPECTRA against CMS HIN-18-014 (JHEP 05 (2021) 284, 2015 PbPb and pp
// data -- NOT our 2018 / 2017 data sets, corrected 2026-12-01 -- R = 0.4, |eta| < 2), one side at a time: the pp cross section
// d2sigma/dpT deta and the PbPb yields per T_AA, (1 / <T_AA> N_evt) d2N/dpT deta, both nb/GeV
// (2026-11-19, user; step 1 of the R_AA deficit checks). If ours agrees in pp and falls short
// in PbPb, the deficit is in our PbPb yields (same detector; but a different year, centrality calibration
// and reconstruction: 2015 vs our 2018 PbPb).
//
// Ours: the deck file's jets per Z per bin (h_nom_<sys>_incl, unfolded, published N_Z) times
//   pp    N_Z^pp / L_pp = sigma_Z f_y (510 pb)                       -> pb, / 1000 -> nb
//   PbPb  N_Z / (N_MB <T_AA>) = the class's published Z yield per T_AA (pubZ, as
//         inclusiveJetRAA_PF.C's K)                                  -> pb, / 1000 -> nb
//   divided by the bin width and by 3.2 (|eta| < 1.6). Checked 2026-11-19: the pp nominal
//   gives 1107 pb/GeV at 110-130 GeV, the MinBias-only cross section 1117.
// CMS bins (200-250-300-400-500-1000) differ from ours (200-240-280-350-500): ours is
// moved onto them with a fit ln(dN/dpT) = a + b x + c x^2, x = ln(pT / 200 GeV), to our
// 150-500 GeV bins as bin integrals (integrated over each CMS bin; the fit's bin-average check
// against each of our bins is printed).
// Ours |eta| < 1.6, CMS |eta| < 2: per unit eta the wider range is a few percent lower at these
// pT (ATLAS pp y-shape), so expect ours / CMS slightly ABOVE 1 for an exact match; it cancels in
// PbPb / pp. CMS 50-90% is compared with our 50-80%.
// Errors: ours stat. (+) total syst. of the deck file (normalization apart), CMS stat. (+) syst.
//
// Usage (from src/calculateJetsPerZ/):  root -l -b -q compareSpectra_vsCMS_HIN18014_PF.C+
// Output: figures/JetsPerZ/RAA_MBonly/spectra_vsCMS_HIN18014.pdf (printout has the table)
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include <vector>
#include <string>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/publishedData/CMS_ZYield_5p02TeV.h"

#include "../../headers/publishedData/CMS_inclJetSpectra_HIN18014.h"
namespace cmsSp {
const int NB = cmsHIN18014::nPt;
const double *edges = cmsHIN18014::ptEdges;
double val[5][5], err[5][5];
const char *lab[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-90%"};
}

void compareSpectra_vsCMS_HIN18014_PF(TString fileTag = "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch"){
  using namespace cmsSp;
  for(int c = 0; c < 5; c++) for(int b = 0; b < NB; b++){ val[c][b] = cmsHIN18014::val[c][b]; err[c][b] = hypot(cmsHIN18014::stat[c][b], cmsHIN18014::sys[c][b]); }
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fz = TFile::Open(Form("%s/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr%s.root", repo, fileTag.Data()));
  if(!fz){ printf("ERROR: deck file\n"); return; }

  // our class index: pp = 0, C1..C4 = 0-10 ... 50-80%; HIN-18-014 order matches
  const double sigZ = pubZ::nzPP()/pubZ::lumiPP;               // pb
  double scale[5];
  scale[0] = sigZ;
  for(int c = 1; c <= 4; c++){
    const int ci = c - 1, nSl = coarseSliceHi[ci] - coarseSliceLo[ci] + 1;
    double nc = 0.; for(int s = coarseSliceLo[ci]; s <= coarseSliceHi[ci]; s++) nc += pubZ::ncollSlice[s-1]; nc /= nSl;
    const double nMB = pubZ::nMB100()*0.05*nSl, taa = nc/pubZ::sigmaNNTaa;
    scale[c] = pubZ::nzSlices(coarseSliceLo[ci], coarseSliceHi[ci])/(nMB*taa)*1e9;   // pb
  }
  printf("conversion per Z -> pb: pp %.1f, 0-10%% %.1f, 10-30%% %.1f, 30-50%% %.1f, 50-80%% %.1f\n", scale[0], scale[1], scale[2], scale[3], scale[4]);

  double ours[5][NB], oursE[5][NB];
  const char *nm[5] = {"pp", "C1", "C2", "C3", "C4"};
  for(int c = 0; c < 5; c++){
    TH1D *h = (TH1D*) fz->Get(Form("h_nom_%s_incl", nm[c])), *hs = (TH1D*) fz->Get(Form("h_sysRel_total_%s_incl", nm[c]));
    if(!h){ printf("ERROR: h_nom_%s_incl\n", nm[c]); return; }
    TGraphErrors *g = new TGraphErrors();
    printf("\n%s: ours (nb/GeV, |eta| < 1.6) per our bin\n", lab[c]);
    for(int b = 1; b <= h->GetNbinsX(); b++){
      const double lo = h->GetBinLowEdge(b), hi = h->GetXaxis()->GetBinUpEdge(b);
      if(lo < 150. - 1e-6 || h->GetBinContent(b) <= 0.) continue;
      const double y = h->GetBinContent(b)*scale[c]/1000./(hi - lo)/3.2;
      const double sy = hs ? hs->GetBinContent(b) : 0., st = h->GetBinError(b)/h->GetBinContent(b);
      g->SetPoint(g->GetN(), 0.5*(lo + hi), y); g->SetPointError(g->GetN() - 1, 0., y*sqrt(st*st + sy*sy));
      printf("  %3.0f-%3.0f  %.4g  (stat %.1f%%, syst %.1f%%)\n", lo, hi, y, 100*st, 100*sy);
    }
    // fit ln(dN/dpT) = quadratic in ln(pT/200) to our 150-500 GeV bins as BIN INTEGRALS (TH1 fit option "I")
    std::vector<double> ed; for(int b = 1; b <= h->GetNbinsX() + 1; b++) ed.push_back(h->GetXaxis()->GetBinLowEdge(b));
    TH1D *hd = new TH1D(Form("hd%d", c), "", (int) ed.size() - 1, ed.data());
    for(int k = 0; k < g->GetN(); k++){ const int b = hd->FindBin(g->GetX()[k]); hd->SetBinContent(b, g->GetY()[k]); hd->SetBinError(b, g->GetEY()[k]); }
    TF1 *fl = new TF1(Form("fl%d", c), "exp([0]+[1]*log(x/200.)+[2]*log(x/200.)^2)", 150, 500);
    fl->SetParameters(log(g->GetY()[0]) - 0.5, -5., 0.);
    hd->Fit(fl, "Q0IR");
    printf("  fit check, fit bin average / ours:");
    for(int b = 1; b <= h->GetNbinsX(); b++){
      const double lo = h->GetBinLowEdge(b), hi = h->GetXaxis()->GetBinUpEdge(b);
      if(lo < 150. - 1e-6 || h->GetBinContent(b) <= 0.) continue;
      const double y = h->GetBinContent(b)*scale[c]/1000./(hi - lo)/3.2;
      printf(" %.3f", fl->Integral(lo, hi)/(hi - lo)/y);
    }
    printf("\n");
    for(int b = 0; b < NB; b++){
      const double lo = edges[b], hi = TMath::Min(edges[b+1], 500.);
      if(hi <= lo){ ours[c][b] = -1; oursE[c][b] = 0; continue; }
      ours[c][b] = fl->Integral(lo, hi)/(hi - lo);
      // relative error: that of our bins overlapping the CMS bin, averaged
      double se = 0.; int n = 0;
      for(int k = 0; k < g->GetN(); k++){ const double x = g->GetX()[k]; if(x > lo && x < hi){ se += g->GetEY()[k]/g->GetY()[k]; n++; } }
      if(n == 0){ double best = 1e9; for(int k = 0; k < g->GetN(); k++){ const double d = fabs(g->GetX()[k] - 0.5*(lo + hi)); if(d < best){ best = d; se = g->GetEY()[k]/g->GetY()[k]; } } n = 1; }
      oursE[c][b] = se/n;
    }
  }

  printf("\nours / CMS HIN-18-014 (CMS stat. (+) syst.; ours stat. (+) syst., normalization apart; last CMS bin 500-1000 compared over 500 GeV only where ours exists)\n");
  printf("  bin       ");
  for(int c = 0; c < 5; c++) printf("  %-22s", c == 4 ? "50-80 / CMS 50-90%" : lab[c]);
  printf("\n");
  for(int b = 0; b < NB - 1; b++){
    printf("  %3.0f-%3.0f ", edges[b], edges[b+1]);
    for(int c = 0; c < 5; c++){
      if(val[c][b] <= 0 || ours[c][b] <= 0){ printf("  %-22s", "-"); continue; }
      const double r = ours[c][b]/val[c][b], e = r*hypot(oursE[c][b], err[c][b]/val[c][b]);
      printf("  %.3f +- %.3f         ", r, e);
    }
    printf("\n");
  }
  printf("\nR_AA = PbPb / pp, ours (from the same fits) vs CMS:\n");
  for(int b = 0; b < NB - 1; b++){
    printf("  %3.0f-%3.0f ", edges[b], edges[b+1]);
    for(int c = 1; c < 5; c++){
      if(val[c][b] <= 0 || val[0][b] <= 0){ printf("  %-18s", "-"); continue; }
      printf("  %s %.3f / %.3f", lab[c], ours[c][b]/ours[0][b], val[c][b]/val[0][b]);
    }
    printf("\n");
  }

  // figure: ours / CMS per system, 1 x 5 row (pp, 50-80, 30-50, 10-30, 0-10%)
  initPlotStyle(); gStyle->SetOptStat(0);
  const int order[5] = {0, 4, 3, 2, 1};
  TCanvas *cv = new TCanvas("cv", "", 2000, 560);
  const double L = 0.06, R = 0.01, T = 0.10, B = 0.17, w = (1 - L - R)/5;
  for(int p = 0; p < 5; p++){
    const int c = order[p];
    const double x1 = p == 0 ? 0 : L + p*w, x2 = L + (p+1)*w + (p == 4 ? R : 0);
    cv->cd(); TPad *pd = new TPad(Form("p%d", p), "", x1, 0, x2, 1);
    pd->SetLeftMargin(p == 0 ? L/(x2 - x1) : 0); pd->SetRightMargin(p == 4 ? R/(x2 - x1) : 0); pd->SetTopMargin(T); pd->SetBottomMargin(B); pd->SetTicks(1, 1); pd->Draw(); pd->cd();
    TH1F *fr = pd->DrawFrame(200, 0.5, 499, 1.5);
    fr->GetXaxis()->SetTitle("jet p_{T} (GeV)"); fr->GetYaxis()->SetTitle("ours / CMS HIN-18-014");
    fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTitleSize(0.07); fr->GetXaxis()->SetLabelSize(0.06);
    fr->GetYaxis()->SetTitleSize(p == 0 ? 0.07 : 0); fr->GetYaxis()->SetLabelSize(p == 0 ? 0.06 : 0); fr->GetYaxis()->SetTitleOffset(1.0);
    TLine *l = new TLine(200, 1, 499, 1); l->SetLineStyle(2); l->SetLineColor(kGray+2); l->Draw();
    TH1D *r = new TH1D(Form("r%d", c), "", NB, edges);   // edges from the header
    for(int b = 0; b < NB - 1; b++){ if(val[c][b] <= 0 || ours[c][b] <= 0) continue;
      const double v = ours[c][b]/val[c][b]; r->SetBinContent(b+1, v); r->SetBinError(b+1, v*hypot(oursE[c][b], err[c][b]/val[c][b])); }
    styleH(r, c == 0 ? "#000000" : "#0072B2", c == 0 ? markFilledSquare : markFilledCircle, 1.8); r->SetLineWidth(2); r->Draw("E1 X0 same");
    TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.07); tx.DrawLatex(p == 0 ? 0.30 : 0.08, 0.80, c == 0 ? "pp" : (c == 4 ? "PbPb 50-80% (CMS 50-90%)" : Form("PbPb %s", lab[c])));
  }
  cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(62); t.SetTextSize(0.06); t.DrawLatex(L, 0.93, "CMS");
  t.SetTextFont(52); t.SetTextSize(0.05); t.DrawLatex(L + 0.045, 0.93, "Internal");
  t.SetTextFont(42); t.SetTextAlign(31); t.DrawLatex(1 - R, 0.93, "pp: d^{2}#sigma/dp_{T}d#eta;  PbPb: per #LTT_{AA}#GT N_{evt};  ours |#eta| < 1.6, CMS |#eta| < 2");
  gSystem->mkdir(Form("%s/figures/JetsPerZ/RAA_MBonly", repo), true);
  cv->SaveAs(Form("%s/figures/JetsPerZ/RAA_MBonly/spectra_vsCMS_HIN18014.pdf", repo));
}
