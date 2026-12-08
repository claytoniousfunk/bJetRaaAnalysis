// Check of the PbPb b-jet chain WITHOUT unfolding: the b-jet fraction and the
// PbPb/pp ratios built entirely at reco jet pT, overlaid on the unfolded results
// of bJetChain_caloJets_PbPb.C.
//
// Reco-level ingredients, each the reco-axis counterpart of the unfolded chain:
//   b       measured b jets (purity x muon-tagged, trigger-on; PbPb from
//           bJetChain_caloJets_PbPb.C's output, pp from
//           constructBJetSpectrum_caloJets_pp.C incl. its turn-on correction)
//           / the RECO-axis tag frequency: muon-tagged / all b jets at reco
//           jet pT (PYTHIA+HYDJET DiJet per class; PYTHIA for pp), times the
//           muon SF (PbPb 1, pp 0.9663/0.9708) / N_Z. The reco-axis fraction is
//           much smaller than the gen-axis one for calo jets: a muon-tagged b
//           jet reconstructs at ~0.7 of its gen pT, so at fixed reco pT the
//           tagged jets come from a higher, rarer gen pT.
//   incl    calculateJetsPerZ.cc's not-unfolded jets per Z (stitched, fake-jet
//           subtracted, same N_Z definition): jetsPerZ_fine_<sys>.
// Statistical errors only on the reco-level points; the unfolded points carry
// their full systematics as boxes.
//
// Output  figures/bJetSpectra/PbPb/noUnfold_{bJetFraction,bJetsPerZ_PbPbOverPP,bJetFraction_PbPbOverPP}.pdf
// Usage: root -l -b -q checkNoUnfold_caloJets_PbPb.C        Run from: src/calculateBJetsPerZ/

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TSystem.h"
#include "TColor.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/caloJetBPurityFit_PbPb.h"

namespace cnu {
const TString base = "/home/clayton/Analysis/code/bJetRaaAnalysis/";
const TString fChain = base + "rootFiles/CorrectedBJetSpectra/Data/bJetChain_caloJets_PbPb.root";
const TString fInclReco = base + "src/calculateJetsPerZ/rootFiles/JetsPerZ/jetsPerZSpectra_caloJets_coarseMuEff.root";
const TString fPPmeas = base + "rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_caloJets_pp.root";
const TString fPPmc = base + "rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_caloJets_PFflavor_PFbHadNum_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-5.root";   // = pp mcPath
const TString fPPfrac = base + "rootFiles/CorrectedBJetSpectra/Data/bJetFraction_caloJets_pp.root";
const TString figDir = base + "figures/bJetSpectra/PbPb";
const double sfPP = 0.9663/0.9708, nzPP_b = 112955.8;
const double muEff[NCls] = {0.8627, 0.9069, 0.9856, 0.9778};
int uid = 0;

TH1D* book(const char *n){ TH1D *h = new TH1D(n, "", NPt, ptEdges); h->SetDirectory(nullptr); return h; }
TH1D* toEdges(TH1D *h, const char *n){ TH1D *o = book(n);
  for(int i = 0; i < NPt; i++){ double e; double v = h->IntegralAndError(h->FindBin(ptEdges[i] + 1e-6), h->FindBin(ptEdges[i+1] - 1e-6), e); o->SetBinContent(i+1, v); o->SetBinError(i+1, e); }
  return o; }
TH1D* bOf(TH2D *H, const char *n){ TH1D *o = nullptr;
  for(int fl : {-5, 5, 17}){ int b = H->GetYaxis()->FindBin(fl + 0.1); TH1D *p = H->ProjectionX(Form("%s%d", n, fl), b, b); p->SetDirectory(nullptr); if(!o) o = p; else { o->Add(p); delete p; } }
  TH1D *r = toEdges(o, n); delete o; return r; }
template <class H> H* sumSlices(TFile *f, const char *fmt, int c, const char *n){ H *s = nullptr;
  for(int sl = clsSlice[c][0]; sl <= clsSlice[c][1]; sl++){ H *h = nullptr; f->GetObject(Form(fmt, sl), h); if(!h) return nullptr;
    if(!s){ s = (H*) h->Clone(n); s->SetDirectory(nullptr); } else s->Add(h); }
  return s; }
// reco-axis tag frequency (b jets with the analysis reco-muon tag / all b jets, reco pT)
TH1D* recoTagFreq(TH2D *all, TH2D *tag, const char *n){ TH1D *a = bOf(all, Form("%sA", n)), *t = bOf(tag, Form("%sT", n));
  TH1D *f = (TH1D*) t->Clone(n); f->SetDirectory(nullptr); f->Divide(t, a, 1., 1., "B"); return f; }
bool shown(int i){ return ptEdges[i-1] >= ptReportMin - 1e-6 && ptEdges[i] <= 300. + 1e-6; }
}
using namespace cnu;

void checkNoUnfold_caloJets_PbPb()
{
  initPlotStyle();
  TFile *fC = TFile::Open(fChain), *fI = TFile::Open(fInclReco), *fPm = TFile::Open(fPPmeas), *fPc = TFile::Open(fPPmc), *fPf = TFile::Open(fPPfrac);
  TFile *fD = TFile::Open(dataPathPbPb);
  PHFiles ph;
  for(TFile *f : {fC, fI, fPm, fPc, fPf, fD}) if(!f || f->IsZombie()){ printf("ERROR: cannot open an input\n"); return; }
  if(!openPH(ph)) return;

  // ---- pp, reco level -----------------------------------------------------------
  TH1D *ppMeas = nullptr; fPm->GetObject("h_bJetPt", ppMeas);   // dN/dpT
  TH2D *ppA = nullptr, *ppT = nullptr; fPc->GetObject("h_inclRecoJetPt_flavor", ppA); fPc->GetObject("h_inclRecoJetPt_inclRecoMuonTag_flavor", ppT);
  TH1D *ppI5 = nullptr; fI->GetObject("jetsPerZ_fine_pp", ppI5);
  if(!ppMeas || !ppA || !ppT || !ppI5){ printf("ERROR: missing pp inputs\n"); return; }
  TH1D *ppF = recoTagFreq(ppA, ppT, "ppF");
  TH1D *ppB = book("ppBreco"), *ppI = toEdges(ppI5, "ppIreco"), *ppFr = book("ppFrReco");
  for(int i = 1; i <= NPt; i++){
    double f = ppF->GetBinContent(i)*sfPP, w = ppMeas->GetBinWidth(i);
    if(f <= 0. || ppMeas->GetBinContent(i) <= 0.) continue;
    ppB->SetBinContent(i, ppMeas->GetBinContent(i)*w/f/nzPP_b); ppB->SetBinError(i, ppMeas->GetBinError(i)*w/f/nzPP_b);
    if(ppI->GetBinContent(i) > 0.){ double r = ppB->GetBinContent(i)/ppI->GetBinContent(i);
      ppFr->SetBinContent(i, r); ppFr->SetBinError(i, r*sqrt(pow(ppB->GetBinError(i)/ppB->GetBinContent(i), 2) + pow(ppI->GetBinError(i)/ppI->GetBinContent(i), 2))); }
  }
  TH1D *ppFrU = nullptr, *ppFrUsys = nullptr; fPf->GetObject("h_bJetFraction", ppFrU); fPf->GetObject("h_bJetFraction_sysRel", ppFrUsys);

  // ---- PbPb, reco level, per class -----------------------------------------------
  TH1D *fr[NCls], *rB[NCls], *rF[NCls], *frU[NCls], *frUs[NCls], *rBU[NCls], *rBUs[NCls], *rFU[NCls], *rFUs[NCls], *rI[NCls];
  printf("\n%-7s %-9s | %8s %8s | %8s %8s | %8s %8s | %8s\n", "class", "jet pT", "frac reco", "unfold", "bRatio reco", "unfold", "fRatio reco", "unfold", "incl reco");
  for(int c = 0; c < NCls; c++){
    const char *C = clsTag[c];
    TH1D *meas = nullptr; fC->GetObject(Form("h_bJetPt_measured_%s", C), meas);
    TH2D *a = sumSlices<TH2D>(ph.f[kDiJet], "h_inclRecoJetPt_flavor_C%d", c, Form("a%s", C));
    TH2D *t = sumSlices<TH2D>(ph.f[kDiJet], "h_inclRecoJetPt_inclRecoMuonTag_flavor_C%d", c, Form("t%s", C));
    TH1D *i5 = nullptr; fI->GetObject(Form("jetsPerZ_fine_%s", C), i5);
    if(!meas || !a || !t || !i5){ printf("ERROR: missing inputs for %s\n", C); return; }
    TH1D *f = recoTagFreq(a, t, Form("f%s", C)), *in = toEdges(i5, Form("in%s", C));
    double nz = 0.;
    for(int sl = clsSlice[c][0]; sl <= clsSlice[c][1]; sl++){ TH1D *h = nullptr; fD->GetObject(Form("h_dimuonMass_C%d", sl), h);
      nz += h->Integral(h->FindBin(60. + 1e-6), h->FindBin(120. - 1e-6))/(muEff[c]*muEff[c]); }
    fr[c] = book(Form("fr%s", C)); rB[c] = book(Form("rB%s", C)); rF[c] = book(Form("rF%s", C)); rI[c] = book(Form("rI%s", C));
    for(int i = 1; i <= NPt; i++){
      double m = meas->GetBinContent(i), fv = f->GetBinContent(i);
      if(m <= 0. || fv <= 0.) continue;
      double b = m/fv/nz, eb = meas->GetBinError(i)/fv/nz, iv = in->GetBinContent(i);
      if(iv > 0.){ double r = b/iv; fr[c]->SetBinContent(i, r); fr[c]->SetBinError(i, r*sqrt(pow(eb/b, 2) + pow(in->GetBinError(i)/iv, 2))); }
      if(ppB->GetBinContent(i) > 0.){ double r = b/ppB->GetBinContent(i); rB[c]->SetBinContent(i, r); rB[c]->SetBinError(i, r*sqrt(pow(eb/b, 2) + pow(ppB->GetBinError(i)/ppB->GetBinContent(i), 2))); }
      if(fr[c]->GetBinContent(i) > 0. && ppFr->GetBinContent(i) > 0.){ double r = fr[c]->GetBinContent(i)/ppFr->GetBinContent(i);
        rF[c]->SetBinContent(i, r); rF[c]->SetBinError(i, r*sqrt(pow(fr[c]->GetBinError(i)/fr[c]->GetBinContent(i), 2) + pow(ppFr->GetBinError(i)/ppFr->GetBinContent(i), 2))); }
      if(ppI->GetBinContent(i) > 0. && iv > 0.) rI[c]->SetBinContent(i, iv/ppI->GetBinContent(i));
    }
    fC->GetObject(Form("h_bJetFraction_%s", C), frU[c]); fC->GetObject(Form("h_bJetFraction_sysRel_%s", C), frUs[c]);
    fC->GetObject(Form("h_bJetsPerZ_PbPbOverPP_%s", C), rBU[c]); fC->GetObject(Form("h_bJetsPerZ_PbPbOverPP_sysRel_%s", C), rBUs[c]);
    fC->GetObject(Form("h_bJetFraction_PbPbOverPP_%s", C), rFU[c]); fC->GetObject(Form("h_bJetFraction_PbPbOverPP_sysRel_%s", C), rFUs[c]);
    for(int i = 1; i <= NPt; i++) if(shown(i) && fr[c]->GetBinContent(i) > 0.)
      printf("%-7s %3.0f-%-5.0f | %7.2f%% %7.2f%% | %8.3f %8.3f | %8.3f %8.3f | %8.3f\n", clsName[c], ptEdges[i-1], ptEdges[i],
             100*fr[c]->GetBinContent(i), 100*frU[c]->GetBinContent(i), rB[c]->GetBinContent(i), rBU[c]->GetBinContent(i),
             rF[c]->GetBinContent(i), rFU[c]->GetBinContent(i), rI[c]->GetBinContent(i));
  }
  printf("pp reco-level fraction:"); for(int i = 1; i <= NPt; i++) if(shown(i)) printf("  %.0f: %.2f%% (unfolded %.2f%%)", ptEdges[i-1], 100*ppFr->GetBinContent(i), 100*ppFrU->GetBinContent(i)); printf("\n");

  // ---- figures ------------------------------------------------------------------------
  std::vector<TObject*> keep;
  const double xlo = ptReportMin, xhi = 300.;
  auto boxes = [&](TH1D *h, TH1D *rel, const char *hex, double s){ for(int i = 1; i <= NPt; i++){ if(!shown(i)) continue; double v = h->GetBinContent(i)*s; if(v <= 0.) continue;
    double e = rel->GetBinContent(i)*v; TBox *b = new TBox(ptEdges[i-1], v - e, ptEdges[i], v + e); b->SetFillColorAlpha(TColor::GetColor(hex), 0.30); b->SetLineColor(TColor::GetColor(hex)); b->Draw("l"); b->Draw(); keep.push_back(b); } };
  auto pts = [&](TH1D *h, const char *hex, int mk, double s){ TH1D *d = (TH1D*) h->Clone(Form("p%d", uid++)); d->SetDirectory(nullptr); d->Scale(s);
    for(int i = 0; i <= NPt+1; i++) if(i < 1 || i > NPt || !shown(i) || d->GetBinContent(i) <= 0.){ d->SetBinContent(i, -999.); d->SetBinError(i, 0.); }
    styleH(d, hex, mk, 1.2); d->Draw("E1 X0 same"); keep.push_back(d); return d; };
  struct Fig { const char *name, *ytitle; double ymax, scale; TH1D **reco, **unf, **unfSys; TH1D *ppReco, *ppUnf, *ppUnfSys; };
  std::vector<Fig> figs = {
    {"noUnfold_bJetFraction", "b jets / inclusive jets [%]", 12., 100., fr, frU, frUs, ppFr, ppFrU, ppFrUsys},
    {"noUnfold_bJetsPerZ_PbPbOverPP", "b jets per Z, PbPb / pp", 2.0, 1., rB, rBU, rBUs, nullptr, nullptr, nullptr},
    {"noUnfold_bJetFraction_PbPbOverPP", "b-jet fraction, PbPb / pp", 3.0, 1., rF, rFU, rFUs, nullptr, nullptr, nullptr}};
  for(auto &F : figs){
    TCanvas *cv = new TCanvas(F.name, "", 1200, 1000); cv->Divide(2, 2, 0.001, 0.001);
    for(int c = 0; c < NCls; c++){
      cv->cd(c+1); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
      TH1F *frm = gPad->DrawFrame(xlo, 0., xhi, F.ymax);
      frm->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); frm->GetYaxis()->SetTitle(F.ytitle);
      frm->GetXaxis()->SetTitleSize(0.050); frm->GetYaxis()->SetTitleSize(0.050); frm->GetXaxis()->SetLabelSize(0.042); frm->GetYaxis()->SetLabelSize(0.042); frm->GetYaxis()->SetTitleOffset(1.4);
      if(!F.ppReco){ TLine *l = new TLine(xlo, 1., xhi, 1.); l->SetLineStyle(2); l->SetLineColor(kGray+2); l->Draw(); keep.push_back(l); }
      boxes(F.unf[c], F.unfSys[c], "#D55E00", F.scale);
      TH1D *du = pts(F.unf[c], "#D55E00", markFilledCircle, F.scale), *dr = pts(F.reco[c], "#0072B2", markOpenSquare, F.scale);
      TH1D *dpu = nullptr, *dpr = nullptr;
      if(F.ppReco){ dpu = pts(F.ppUnf, "#000000", markFilledDiamond, F.scale); dpr = pts(F.ppReco, "#000000", markOpenDiamond, F.scale); }
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050); la.DrawLatex(0.20, 0.88, Form("PbPb %s, calo jets", clsName[c]));
      if(c == 0){ TLegend *l = makeLegend(0.40, F.ppReco ? 0.58 : 0.66, 0.95, 0.84, 0.038);
        l->AddEntry(du, "PbPb, unfolded (syst. box)", "pe"); l->AddEntry(dr, "PbPb, not unfolded (stat.)", "pe");
        if(dpu){ l->AddEntry(dpu, "pp, unfolded", "pe"); l->AddEntry(dpr, "pp, not unfolded", "pe"); }
        l->Draw(); keep.push_back(l); }
    }
    savePdfTight(cv, Form("%s/%s.pdf", figDir.Data(), F.name));
  }
  printf("figures written to %s\n", figDir.Data());
}
