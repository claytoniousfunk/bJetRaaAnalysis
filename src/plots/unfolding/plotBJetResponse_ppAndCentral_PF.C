// plotBJetResponse_ppAndCentral_PF.C  (2026-12-04)
//
// The muon-tagged b-jet response of the plain-PF chain as P(reco | gen), pp (PYTHIA) next to
// 0-10% PbPb (PYTHIA+HYDJET), one shared colour scale. Same definition and style as the
// single pp figure of unfoldBJetSpectrum_caloJets_pp.C (figure 1): rows normalized to every
// matched gen b jet of the bin INCLUDING those reconstructed below the 60 GeV floor (so a row
// sums to the fraction kept above the floor), reco columns below the floor empty (they are not
// used), one equal-size cell per bin with the bin ranges as labels, kViridis, numbers white on
// the dark lower part of the palette.
//
// Inputs (the 7-bin nominal, tag _csvV2_2D7bins_nIterOpt):
//   pp   h_response (floor-truncated) and h_response_truthMC (gen totals before the floor) of
//        unfoldedBJetSpectrum_PFJets_pp<tag>.root (h_response_truthMC written since 2026-12-04)
//   PbPb resp_C1 of bJetChain_PFJets_PbPb_dedicatedPurity<tag>.root (full, below-floor column
//        included: its row sums are the gen totals)
// Output: figures/unfolding/bJetResponse_ppAndCentral_PF<tag>.pdf (AN fig:bResponse)
//
// Run from src/plots/unfolding/:  root -l -b -q plotBJetResponse_ppAndCentral_PF.C

#include "../../../headers/plotting/plotStyle.h"

void plotBJetResponse_ppAndCentral_PF(TString tag = "_csvV2_2D7bins_nIterOpt", double recoFloor = 60.)
{
  gStyle->SetOptStat(0);
  const TString base = "../../../";
  TFile *fpp = TFile::Open(base + "rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp" + tag + ".root");
  TFile *fAA = TFile::Open(base + "rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity" + tag + ".root");
  if(!fpp || !fAA){ printf("ERROR: input missing\n"); return; }
  TH2D *rPP = (TH2D*) fpp->Get("h_response"); TH1D *tPP = (TH1D*) fpp->Get("h_response_truthMC");
  TH2D *rAA = (TH2D*) fAA->Get("resp_C1");
  if(!rPP || !tPP || !rAA){ printf("ERROR: h_response / h_response_truthMC (pp) or resp_C1 missing\n"); return; }
  const int n = rPP->GetNbinsX();
  if(rAA->GetNbinsX() != n){ printf("ERROR: pp and PbPb axes differ\n"); return; }
  for(int i = 1; i <= n + 1; i++)
    if(fabs(rPP->GetXaxis()->GetBinLowEdge(i) - rAA->GetXaxis()->GetBinLowEdge(i)) > 1e-6){ printf("ERROR: pp and PbPb edges differ\n"); return; }

  auto prob = [&](TH2D *r, TH1D *truth, const char *name){
    TH2D *p = new TH2D(name, "", n, 0, n, n, 0, n); p->SetDirectory(nullptr);
    for(int iy = 1; iy <= n; iy++){
      const double tot = truth ? truth->GetBinContent(iy) : r->Integral(1, n, iy, iy);
      for(int ix = 1; ix <= n; ix++){
        const bool below = r->GetXaxis()->GetBinUpEdge(ix) <= recoFloor + 1e-6;
        p->SetBinContent(ix, iy, (tot > 0. && !below) ? TMath::Max(r->GetBinContent(ix, iy)/tot, 1e-9) : 0.);   // empty cells drawn as 0, not left white
      }
    }
    for(int i = 1; i <= n; i++){
      TString lab = Form("%.0f-%.0f", r->GetXaxis()->GetBinLowEdge(i), r->GetXaxis()->GetBinUpEdge(i));
      p->GetXaxis()->SetBinLabel(i, lab); p->GetYaxis()->SetBinLabel(i, lab);
    }
    return p; };
  TH2D *pPP = prob(rPP, tPP, "prob_pp"), *pAA = prob(rAA, nullptr, "prob_C1");
  const double zMax = TMath::Max(0.1, 0.1*TMath::Ceil(10.*TMath::Max(pPP->GetMaximum(), pAA->GetMaximum()) + 1e-6));
  printf("diagonal P(reco | gen), pp / 0-10%%:\n");
  for(int i = 1; i <= n; i++) printf("  %s  %.3f / %.3f\n", pPP->GetXaxis()->GetBinLabel(i), pPP->GetBinContent(i, i), pAA->GetBinContent(i, i));

  // equal frames: left pad carries the y labels, right pad the palette
  const int H = 820, mL = 185, fW = 640, gap = 18, mR = 175;
  const int wL = mL + fW + gap, wR = gap + fW + mR, W = wL + wR;
  const int mT = 70, mB = 165;
  gStyle->SetPalette(kViridis);
  gStyle->SetPaintTextFormat(".2f");
  TCanvas *c = new TCanvas("cResp2", "", W, H);
  TPad *pl = new TPad("pl", "", 0., 0., double(wL)/W, 1.), *pr = new TPad("pr", "", double(wL)/W, 0., 1., 1.);
  pl->SetMargin(double(mL)/wL, double(gap)/wL, double(mB)/H, double(mT)/H);
  pr->SetMargin(double(gap)/wR, double(mR)/wR, double(mB)/H, double(mT)/H);
  c->cd(); pl->Draw(); pr->Draw();
  const int TXT = 26, LAB = 22, TTL = 30;
  auto style = [&](TH2D *p, bool yLab){
    p->SetMinimum(0.); p->SetMaximum(zMax);
    for(TAxis *a : {p->GetXaxis(), p->GetYaxis(), p->GetZaxis()}){
      a->SetLabelFont(43); a->SetLabelSize(LAB); a->SetTitleFont(43); a->SetTitleSize(TTL);
    }
    p->GetXaxis()->SetTitle("reco #it{p}_{T}^{jet} [GeV]"); p->GetXaxis()->SetTitleOffset(2.7);
    p->GetXaxis()->LabelsOption("v");
    p->GetYaxis()->SetTitle(yLab ? "gen #it{p}_{T}^{jet} [GeV]" : ""); p->GetYaxis()->SetTitleOffset(3.2);
    if(!yLab) p->GetYaxis()->SetLabelSize(0);
    p->GetZaxis()->SetTitle("P(reco | gen)"); p->GetZaxis()->SetTitleOffset(1.8);
  };
  auto drawText = [&](TH2D *p){
    TH2D *lo = (TH2D*) p->Clone(Form("%s_lo", p->GetName())), *hi = (TH2D*) p->Clone(Form("%s_hi", p->GetName()));
    for(int ix = 1; ix <= n; ix++) for(int iy = 1; iy <= n; iy++){
      const double v = p->GetBinContent(ix, iy);
      if(v < 0.45*zMax) hi->SetBinContent(ix, iy, 0.); else lo->SetBinContent(ix, iy, 0.);
    }
    lo->SetMarkerSize(1.25); lo->SetMarkerColor(kWhite); hi->SetMarkerSize(1.25); hi->SetMarkerColor(kBlack);
    lo->Draw("TEXT SAME"); hi->Draw("TEXT SAME"); };
  TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(TXT);

  pl->cd(); style(pPP, true); pPP->Draw("COL"); drawText(pPP);
  la.SetTextAlign(11); la.DrawLatex(double(mL)/wL, 1. - (mT - 18.)/H, "pp, PYTHIA");
  la.SetTextAlign(31); la.DrawLatex(1. - double(gap)/wL, 1. - (mT - 18.)/H, "muon-tagged #it{b} jets");
  pr->cd(); style(pAA, false); pAA->Draw("COLZ"); drawText(pAA);
  pr->Update();
  if(auto *pal = (TPaletteAxis*) pAA->GetListOfFunctions()->FindObject("palette")){
    pal->SetX1NDC(1. - double(mR)/wR + 0.02); pal->SetX2NDC(1. - double(mR)/wR + 0.055);
    pal->SetY1NDC(double(mB)/H); pal->SetY2NDC(1. - double(mT)/H);
  }
  la.SetTextAlign(11); la.DrawLatex(double(gap)/wR, 1. - (mT - 18.)/H, "PbPb 0-10%, PYTHIA+HYDJET");
  pr->Modified();

  gSystem->mkdir(base + "figures/unfolding", true);
  savePdfTight(c, base + "figures/unfolding/bJetResponse_ppAndCentral_PF" + tag + ".pdf");
}
