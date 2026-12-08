// Jet ACCEPTANCE HOLES, data vs simulation: the phi and eta distributions of PF jets above the
// jet-trigger plateau, PbPb data per class against PYTHIA+HYDJET and pp data against PYTHIA,
// shapes normalized to unit area, data / MC below (2026-11-19, user; step 2 of the R_AA deficit
// checks). A region that is dead (or low) in PbPb data but not in the simulated response is an
// uncorrected yield loss: "lost" = sum over bins of max(0, 1 - r) x the MC share of the bin, with
// r = data / MC normalized to its MEDIAN bin (so a localized hole is counted, a flat offset is not).
// Inputs (scans, pT x phi and pT x eta maps; data Jet100 above its plateau):
//   PbPb data  2026-10-06 HardProbes Jet100, calo-matched PF, ultraFine slices summed per class
//   P+H        2026-11-17 DiJet pThat-30 template scan (plain PF, hiBin - 10)
//   pp data    2026-10-06 HighEGJet Jet100, calo-matched PF;  PYTHIA 2026-11-17 DiJet
// The calo match is on the data side only; it removes no region of the detector at these pT
// (efficiency ~1 above 120 GeV, plotCaloMatchEff_MinBias_PF.C).
// Usage (from src/plots/jetPt/):  root -l -b -q 'plotJetEtaPhi_dataVsMC_PF.C(180., 300.)'
// Figure: figures/jetKinematics/etaPhi/jetEtaPhi_dataVsMC_<lo>to<hi>.pdf
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TLine.h"
#include "TLegend.h"
#include "TSystem.h"
#include <algorithm>
#include <vector>
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/coarseCent.h"

namespace jep {
const char *dir = "../../../rootFiles/scanningOuput/";
const char *fAA = "PbPb/PbPb_HardProbes_manualJEC_caloJetMatched_Jet100HLT_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
const char *fPH = "PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_DiJet_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-11-17_ultraFineCentBins.root";
const char *fpp = "pp/pp_HighEGJet_manualJEC_caloJetMatched_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-10-6.root";
const char *fPY = "PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-11-17.root";

// pT x (phi | eta) map -> 1D over [lo, hi), unit area, rebinned by nr
TH1D* proj(TH2D *h, double lo, double hi, int nr, const char *name){
  if(!h) return nullptr;
  TH1D *p = h->ProjectionY(name, h->GetXaxis()->FindBin(lo + 1e-6), h->GetXaxis()->FindBin(hi - 1e-6), "e");
  p->SetDirectory(nullptr); p->Rebin(nr);
  if(p->Integral() > 0) p->Scale(1./p->Integral());
  return p;
}
TH2D* get2(TFile *f, const char *base, int c, const char *tag){   // c = 0 pp / MC without classes, 1-4 coarse class
  TH2D *h = nullptr;
  if(c == 0){ f->GetObject(base, h); if(!h) f->GetObject(Form("%s_C0", base), h); return h ? (TH2D*) h->Clone(tag) : nullptr; }
  return coarseSum2(f, base, c - 1, tag);
}
// data / MC normalized to the median bin; lost fraction; worst bin
TH1D* holeRatio(TH1D *d, TH1D *m, double &lost, double &worst, double &worstX, const char *name){
  TH1D *r = (TH1D*) d->Clone(name); r->Divide(m);
  std::vector<double> v; for(int b = 1; b <= r->GetNbinsX(); b++) if(m->GetBinContent(b) > 0) v.push_back(r->GetBinContent(b));
  std::sort(v.begin(), v.end()); const double med = v.empty() ? 1. : v[v.size()/2];
  r->Scale(1./med);
  lost = 0.; worst = 9.; worstX = 0.;
  for(int b = 1; b <= r->GetNbinsX(); b++){
    if(m->GetBinContent(b) <= 0) continue;
    const double x = r->GetBinContent(b);
    lost += TMath::Max(0., 1. - x)*m->GetBinContent(b);
    if(x < worst){ worst = x; worstX = r->GetBinCenter(b); }
  }
  return r;
}
}

void plotJetEtaPhi_dataVsMC_PF(double lo = 180., double hi = 300.){
  using namespace jep;
  TFile *aa = TFile::Open(Form("%s%s", dir, fAA)), *ph = TFile::Open(Form("%s%s", dir, fPH)), *pp = TFile::Open(Form("%s%s", dir, fpp)), *py = TFile::Open(Form("%s%s", dir, fPY));
  if(!aa || !ph || !pp || !py){ printf("ERROR: an input did not open\n"); return; }
  initPlotStyle(); gStyle->SetOptStat(0);
  const int order[5] = {0, 4, 3, 2, 1};
  const char *lab[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const char *var[2] = {"Phi", "Eta"}, *xt[2] = {"jet #phi", "jet #eta"};
  const int nr[2] = {4, 4};
  TCanvas *cv = new TCanvas("cv", "", 2000, 1300);
  const double L = 0.06, R = 0.01, T = 0.06, B = 0.08, w = (1 - L - R)/5, hh = (1 - T - B)/4;
  printf("pT %.0f-%.0f GeV: data / MC normalized to the median bin\n  system        phi: lost   worst (at)        eta: lost   worst (at)     jets data\n", lo, hi);
  for(int col = 0; col < 5; col++){
    const int c = order[col];
    TFile *fd = c == 0 ? pp : aa, *fm = c == 0 ? py : ph;
    double lostV[2], worstV[2], worstX[2]; double nData = 0.;
    for(int iv = 0; iv < 2; iv++){
      TH2D *hd = get2(fd, Form("h_inclRecoJetPt_inclRecoJet%s", var[iv]), c, Form("d%d_%d", iv, c));
      TH2D *hm = get2(fm, Form("h_inclRecoJetPt_inclRecoJet%s", var[iv]), c, Form("m%d_%d", iv, c));
      if(!hd || !hm){ printf("ERROR: %s maps missing for %s\n", var[iv], lab[c]); return; }
      if(iv == 0) nData = hd->Integral(hd->GetXaxis()->FindBin(lo + 1e-6), hd->GetXaxis()->FindBin(hi - 1e-6), 1, hd->GetNbinsY());
      TH1D *d = proj(hd, lo, hi, nr[iv], Form("pd%d_%d", iv, c)), *m = proj(hm, lo, hi, nr[iv], Form("pm%d_%d", iv, c));
      TH1D *r = holeRatio(d, m, lostV[iv], worstV[iv], worstX[iv], Form("r%d_%d", iv, c));
      for(int row = 2*iv; row < 2*iv + 2; row++){
        const double x1 = col == 0 ? 0 : L + col*w, x2 = L + (col+1)*w + (col == 4 ? R : 0);
        const double y2 = 1 - T - row*hh + (row == 0 ? T : 0), y1 = 1 - T - (row+1)*hh - (row == 3 ? B : 0);
        cv->cd(); TPad *pd = new TPad(Form("p%d_%d", row, col), "", x1, TMath::Max(0., y1), x2, y2);
        pd->SetLeftMargin(col == 0 ? L/(x2 - x1) : 0); pd->SetRightMargin(col == 4 ? R/(x2 - x1) : 0);
        pd->SetTopMargin(row == 0 ? T/(y2 - y1) : 0); pd->SetBottomMargin(row == 3 ? B/(y2 - y1) : (row == 1 ? 0.12 : 0)); pd->SetTicks(1, 1); pd->Draw(); pd->cd();
        const bool shape = (row % 2 == 0);
        const double xl = d->GetXaxis()->GetXmin(), xh = d->GetXaxis()->GetXmax();
        TH1F *fr = pd->DrawFrame(xl, shape ? 0. : 0.6, xh, shape ? 1.6*m->GetMaximum() : 1.4);
        const double ts = 0.075*(hh/(y2 - y1));
        fr->GetXaxis()->SetNdivisions(505); fr->GetYaxis()->SetNdivisions(505);
        fr->GetXaxis()->SetLabelSize(shape ? 0 : 1.1*ts); fr->GetXaxis()->SetTitleSize(1.2*ts); fr->GetXaxis()->SetTitle(shape ? "" : xt[iv]); fr->GetXaxis()->SetTitleOffset(0.8);
        fr->GetYaxis()->SetLabelSize(col == 0 ? ts : 0); fr->GetYaxis()->SetTitleSize(col == 0 ? ts : 0); fr->GetYaxis()->SetTitle(shape ? "jets (unit area)" : "data / MC (median 1)"); fr->GetYaxis()->SetTitleOffset(1.0);
        if(shape){
          styleH(m, "#D55E00", markOpenSquare, 1.0); m->SetLineWidth(2); m->Draw("E1 X0 same");
          styleH(d, "#0072B2", markFilledCircle, 1.0); d->SetLineWidth(2); d->Draw("E1 X0 same");
          TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(1.1*ts); tx.DrawLatex(col == 0 ? 0.30 : 0.06, 0.82, lab[c]);
          if(col == 0 && iv == 0){ TLegend *lg = makeLegend(0.30, 0.08, 0.95, 0.30, 0.9*ts); lg->AddEntry(d, "data", "lp"); lg->AddEntry(m, "PYTHIA / P+H", "lp"); lg->Draw(); }
        } else {
          TLine *l = new TLine(xl, 1, xh, 1); l->SetLineStyle(2); l->SetLineColor(kGray+2); l->Draw();
          styleH(r, "#000000", markFilledCircle, 1.0); r->SetLineWidth(2); r->Draw("E1 X0 same");
        }
      }
    }
    printf("  %-12s  %6.1f%%  %.2f (%+.2f)     %6.1f%%  %.2f (%+.2f)     %.0f\n", lab[c], 100*lostV[0], worstV[0], worstX[0], 100*lostV[1], worstV[1], worstX[1], nData);
  }
  cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(62); t.SetTextSize(0.03); t.DrawLatex(L, 1 - 0.7*T, "CMS");
  t.SetTextFont(52); t.SetTextSize(0.026); t.DrawLatex(L + 0.045, 1 - 0.7*T, "Internal");
  t.SetTextFont(42); t.SetTextAlign(31); t.DrawLatex(1 - R, 1 - 0.7*T, Form("PF jets, %.0f < p_{T} < %.0f GeV, |#eta| < 1.6, 5.02 TeV", lo, hi));
  gSystem->mkdir("../../../figures/jetKinematics/etaPhi", true);
  cv->SaveAs(Form("../../../figures/jetKinematics/etaPhi/jetEtaPhi_dataVsMC_%.0fto%.0f.pdf", lo, hi));
}
