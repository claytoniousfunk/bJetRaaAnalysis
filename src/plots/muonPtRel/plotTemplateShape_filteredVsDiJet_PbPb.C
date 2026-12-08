// PYTHIA+HYDJET calo-jet ptRel template SHAPES: a filtered sample (MuJet:
// generator muon; BJet: b quark) against the unfiltered dijet sample, per coarse
// centrality class.
//
// The MuJet sample gives 5-14x the b and c template statistics but requires a
// generator-level muon, so before its heavy-flavor shapes are used in the
// b-purity fits they must be shown to agree with the dijet shapes where the
// dijet sample has statistics. Flavor FRACTIONS from MuJet are biased by the
// filter by construction and are not compared here.
//
// Shapes: reco jet pT window [ptLo, ptHi], muon-tagged, trigger on, normalised
// to unit area over 0 < ptRel < 5 GeV (the fit range), drawn as density.
// All three samples are the 2026-10-05 _PFflavor_PFbHadNum_genMuTagFix scans, so
// the comparison is like for like. flavor "b" = |5| + gluon splitting (17)
// summed; "bFC" and "bGS" separately.
//
// Usage: root -l -b -q 'plotTemplateShape_filteredVsDiJet_PbPb.C("b", "MuJet")'
//        flavor "b" or "c"; sample "MuJet" or "BJet"
// Run from: src/plots/muonPtRel/

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TMath.h"
#include "../../../headers/plotting/plotStyle.h"

const char *dirPH     = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/";
const char *filtFile  = "PYTHIAHYDJET_manualJEC_%s_caloJets_PFflavor_PFbHadNum_pThat-15_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-5_ultraFineCentBins.root";
const char *dijetFile = "PYTHIAHYDJET_manualJEC_DiJet_caloJets_PFflavor_PFbHadNum_pThat-15_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-5_ultraFineCentBins.root";
const char *hBase     = "h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn";
const char *figDir    = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/muonPtRel";

const double ptLo = 80., ptHi = 500.;
const int NCls = 4;
const int clsSlice[NCls][2] = {{1, 2}, {3, 6}, {7, 10}, {11, 16}};   // ultraFine 5% slices
const char *clsName[NCls] = {"0-10%", "10-30%", "30-50%", "50-80%"};

int uid = 0;

// summed slices and flavors, ptRel projection in the jet-pT window, 0-5 GeV,
// rebinned to edge_ptRel_0to5; nEnt returns the raw entries
TH1D* shape(TFile *f, std::vector<const char*> flavors, int c, double &nEnt, double &meanPtRel)
{
  TH1D *s = nullptr; nEnt = 0.;
  for(const char *fl : flavors) for(int sl = clsSlice[c][0]; sl <= clsSlice[c][1]; sl++){
    TH2D *h = nullptr; f->GetObject(Form("%s_%s_C%dT0", hBase, fl, sl), h);
    if(!h) continue;
    TH1D *p = h->ProjectionX(Form("p%d", uid++), h->GetYaxis()->FindBin(ptLo + 1e-6), h->GetYaxis()->FindBin(ptHi - 1e-6));
    p->SetDirectory(nullptr);
    nEnt += p->GetEntries();
    if(!s){ s = p; } else { s->Add(p); delete p; }
  }
  if(!s) return nullptr;
  for(int i = 0; i <= s->GetNbinsX()+1; i++) if(s->GetBinContent(i) < 0.) s->SetBinContent(i, 0.);
  // mean over the fit range, from the fine bins
  double sw = 0., swx = 0.;
  for(int i = 1; i <= s->GetNbinsX(); i++){ double x = s->GetBinCenter(i); if(x > 5.) break; sw += s->GetBinContent(i); swx += s->GetBinContent(i)*x; }
  meanPtRel = sw > 0. ? swx/sw : 0.;
  TH1D *r = rebinTo(s, nEdge_ptRel_0to5, edge_ptRel_0to5, Form("r%d", uid++));
  delete s;
  double I = r->Integral();
  if(I > 0.) r->Scale(1./I, "width");   // unit area, then density
  return r;
}

void plotTemplateShape_filteredVsDiJet_PbPb(TString flavor = "b", TString sample = "MuJet")
{
  initPlotStyle();
  gSystem->mkdir(figDir, kTRUE);
  std::vector<const char*> fls;
  if(flavor == "b") fls = {"bJets", "bGSJets"};
  else if(flavor == "bFC") fls = {"bJets"};
  else if(flavor == "bGS") fls = {"bGSJets"};
  else if(flavor == "c") fls = {"cJets"};
  else { printf("ERROR: flavor must be b, bFC, bGS or c\n"); return; }

  if(sample != "MuJet" && sample != "BJet"){ printf("ERROR: sample must be MuJet or BJet\n"); return; }
  TFile *fM = TFile::Open(Form("%s%s", dirPH, Form(filtFile, sample.Data()))), *fD = TFile::Open(Form("%s%s", dirPH, dijetFile));
  if(!fM || fM->IsZombie() || !fD || fD->IsZombie()){ printf("ERROR: cannot open the input files\n"); return; }

  TCanvas *cv = new TCanvas("cv", "", 1600, 700);
  const char *hexM = "#D55E00", *hexD = "#000000";
  printf("\n%s-jet ptRel shape, reco jet %.0f-%.0f GeV, 0 < ptRel < 5 GeV\n", flavor.Data(), ptLo, ptHi);
  printf("%s vs DiJet\n%-7s %10s %10s | %9s %9s | %10s\n", sample.Data(), "class", "filt. N", "DiJet N", "<filt.>", "<DiJet>", "chi2/ndf");
  for(int c = 0; c < NCls; c++){
    double nM, nD, mM, mD;
    TH1D *hM = shape(fM, fls, c, nM, mM), *hD = shape(fD, fls, c, nD, mD);
    if(!hM || !hD){ printf("ERROR: missing templates for class %d\n", c); return; }

    // chi2 between the two normalised shapes, bin by bin with both errors
    double chi2 = 0.; int ndf = 0;
    for(int i = 1; i <= hM->GetNbinsX(); i++){
      double e2 = pow(hM->GetBinError(i), 2) + pow(hD->GetBinError(i), 2);
      if(e2 <= 0.) continue;
      chi2 += pow(hM->GetBinContent(i) - hD->GetBinContent(i), 2)/e2; ndf++;
    }
    ndf -= 1;   // both normalised to unit area
    printf("%-7s %10.0f %10.0f | %9.3f %9.3f | %6.1f/%d\n", clsName[c], nM, nD, mM, mD, chi2, ndf);

    double x0 = 0.02 + c*0.245, x1 = x0 + 0.245;
    TPad *pu = new TPad(Form("pu%d", c), "", x0, 0.33, x1, 1.0), *pl = new TPad(Form("pl%d", c), "", x0, 0.0, x1, 0.33);
    for(TPad *p : {pu, pl}){ p->SetLeftMargin(c == 0 ? 0.20 : 0.06); p->SetRightMargin(0.02); }
    pu->SetTopMargin(0.08); pu->SetBottomMargin(0.015); pl->SetTopMargin(0.03); pl->SetBottomMargin(0.30);
    cv->cd(); pu->Draw(); pl->Draw();

    pu->cd();
    double ymax = TMath::Max(hM->GetMaximum(), hD->GetMaximum());
    TH1D *fr = (TH1D*) hM->Clone(Form("fr%d", c)); fr->Reset(); fr->SetTitle("");
    fr->SetMinimum(0.); fr->SetMaximum(1.45*ymax);   // headroom for the header
    fr->GetXaxis()->SetLabelSize(0);
    fr->GetYaxis()->SetTitle(c == 0 ? "normalized, 1/N dN/dp_{T}^{rel} [GeV^{-1}]" : "");
    fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetLabelSize(c == 0 ? 0.050 : 0.); fr->GetYaxis()->SetTitleOffset(1.75);
    fr->Draw("axis");
    styleH(hD, hexD, markFilledCircle, 1.0); styleH(hM, hexM, markOpenSquare, 1.1);
    hD->Draw("E1 X0 same"); hM->Draw("E1 X0 same");
    TLatex t; t.SetNDC(); t.SetTextFont(42);
    t.SetTextSize(0.060); t.DrawLatex(c == 0 ? 0.25 : 0.11, 0.84, Form("%s, %s jets", clsName[c], flavor.Data()));
    t.SetTextSize(0.045);
    t.DrawLatex(c == 0 ? 0.25 : 0.11, 0.77, Form("#chi^{2}/ndf = %.1f/%d", chi2, ndf));
    t.DrawLatex(c == 0 ? 0.25 : 0.11, 0.71, Form("#LTp_{T}^{rel}#GT  %.2f / %.2f GeV", mM, mD));
    if(c == NCls - 1){
      TLegend *leg = makeLegend(0.45, 0.48, 0.97, 0.66, 0.045);
      leg->AddEntry(hM, Form("%s (PF flavor)", sample.Data()), "pe");
      leg->AddEntry(hD, "DiJet (PF flavor)", "pe");
      leg->Draw();
    }

    pl->cd();
    TH1D *r = (TH1D*) hM->Clone(Form("ratio%d", c)); r->SetDirectory(nullptr); r->Divide(hD);
    styleH(r, hexM, markOpenSquare, 1.0);
    r->SetMinimum(0.4); r->SetMaximum(1.6); r->SetTitle("");
    r->GetXaxis()->SetTitle("p_{T}^{rel} [GeV]"); r->GetYaxis()->SetTitle(c == 0 ? Form("%s / DiJet", sample.Data()) : "");
    r->GetXaxis()->SetTitleSize(0.11); r->GetXaxis()->SetLabelSize(0.10); r->GetXaxis()->SetTitleOffset(1.1);
    r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(c == 0 ? 0.095 : 0.); r->GetYaxis()->SetTitleOffset(0.95); r->GetYaxis()->SetNdivisions(505);
    r->Draw("E1 X0");
    TLine *l = new TLine(0., 1., 5., 1.); l->SetLineStyle(7); l->Draw();
  }
  cv->cd();
  TLatex h; h.SetNDC(); h.SetTextFont(42); h.SetTextSize(0.030);
  h.DrawLatex(0.03, 0.965, Form("PYTHIA+HYDJET, calo jets, muon-tagged, %.0f < p_{T}^{jet} < %.0f GeV%s",
                                ptLo, ptHi, flavor == "b" ? "  (b = b + g#rightarrowb#bar{b})" : ""));
  savePdfTight(cv, Form("%s/templateShape_%sVsDiJet_%sJets_PbPb.pdf", figDir, sample.Data(), flavor.Data()));
}
