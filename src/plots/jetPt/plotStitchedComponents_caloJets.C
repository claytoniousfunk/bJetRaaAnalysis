// The three samples that calculateJetsPerZ.cc stitches into one calo-jet
// spectrum, drawn per class with the stitch boundaries it uses
// (stitchSamples): Jet80 scaled to Jet100 over 200-500 GeV, MinBias (per
// event) scaled to Jet80 over 130-170 GeV (PbPb) or, in pp, to Jet60 which is
// itself scaled to Jet80 over 150-200 GeV. Spectrum = MinBias below 150, Jet80
// 150-200, Jet100 above 200 GeV, all in Jet100-sample units. No fake-jet
// subtraction here: this shows the splice, not the correction.
// Files are the calo ones openScanFiles() uses; keep them in step with it.
// Output: figures/JetsPerZ/stitchedComponents_caloJets.pdf
// Usage: root -l -b -q plotStitchedComponents_caloJets.C   (from src/plots/jetPt/)
#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/plotting/plotStyle.h"

static TH1D* get(TFile *f, const char *base, int ci){   // ci = -1: pp (no suffix)
  TH1D *h = nullptr;
  if(ci < 0){ f->GetObject(base, h); if(h){ h = (TH1D*) h->Clone(Form("%s_pp", base)); h->SetDirectory(nullptr); } }
  else if(TString(f->GetName()).Contains("ultraFineCentBins")) h = coarseSum1(f, base, ci, "stitch");
  else { f->GetObject(Form("%s_C%d", base, ci+1), h); if(h){ h = (TH1D*) h->Clone(Form("%s_C%d_cl", base, ci+1)); h->SetDirectory(nullptr); } }
  return h;
}
static double win(TH1D *h, double lo, double hi){ return h->Integral(h->FindBin(lo+0.01), h->FindBin(hi-0.01)); }

void plotStitchedComponents_caloJets(){
  const char *d = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/";
  TFile *ppMB  = TFile::Open(Form("%spp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-29.root", d));
  TFile *pp60  = TFile::Open(Form("%spp/pp_HighEGJet_caloJets_manualJEC_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root", d));
  TFile *pp80  = TFile::Open(Form("%spp/pp_HighEGJet_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root", d));
  TFile *pp100 = TFile::Open(Form("%spp/pp_HighEGJet_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root", d));
  TFile *aaMB  = TFile::Open(Form("%sPbPb/PbPb_MinBias_Part1_caloJets_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-29_ultraFineCentBins.root", d));
  TFile *aa80  = TFile::Open(Form("%sPbPb/PbPb_HardProbes_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-19.root", d));
  TFile *aa100 = TFile::Open(Form("%sPbPb/PbPb_HardProbes_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-20.root", d));
  if(!ppMB || !pp60 || !pp80 || !pp100 || !aaMB || !aa80 || !aa100){ printf("ERROR: input missing\n"); return; }

  const double mbLo = 130., mbHi = 170., j80lo = 150., j100lo = 200., hi = 500.;
  gStyle->SetOptStat(0);
  // 3x2 grid of systems; each cell split into a spectrum pad and a ratio pad
  TCanvas *c = new TCanvas("cStitch", "", 1500, 1000);
  c->Divide(3, 2, 0.002, 0.002);
  TPad *pTop[5], *pBot[5];
  for(int i = 0; i < 5; i++){
    c->cd(i+1);
    pTop[i] = new TPad(Form("pTop_%d", i), "", 0., 0.36, 1., 1.); pTop[i]->Draw();
    pBot[i] = new TPad(Form("pBot_%d", i), "", 0., 0., 1., 0.36); pBot[i]->Draw();
  }
  const char *lab[5] = {"pp", coarseLabel[0], coarseLabel[1], coarseLabel[2], coarseLabel[3]};
  TLegend *leg = nullptr;

  for(int i = 0; i < 5; i++){
    bool pp = (i == 0); int ci = i-1;
    TH1D *mb = get(pp ? ppMB : aaMB, "h_inclRecoJetPt", ci);
    TH1D *vz = get(pp ? ppMB : aaMB, "h_vz", ci);
    TH1D *j80 = get(pp ? pp80 : aa80, "h_inclRecoJetPt", ci);
    TH1D *j100 = get(pp ? pp100 : aa100, "h_inclRecoJetPt", ci);
    TH1D *j60 = pp ? get(pp60, "h_inclRecoJetPt", -1) : nullptr;
    if(!mb || !vz || !j80 || !j100 || (pp && !j60)){ printf("ERROR: histogram missing, %s\n", lab[i]); return; }
    mb->Scale(1./vz->Integral());
    j80->Scale(win(j100, j100lo, hi)/win(j80, j100lo, hi));
    if(pp){ j60->Scale(win(j80, j80lo, j100lo)/win(j60, j80lo, j100lo)); mb->Scale(win(j60, mbLo, mbHi)/win(mb, mbLo, mbHi)); }
    else    mb->Scale(win(j80, mbLo, mbHi)/win(mb, mbLo, mbHi));
    TH1D *st = (TH1D*) j100->Clone(Form("st_%d", i)); st->SetDirectory(nullptr);
    for(int b = 1; b <= st->GetNbinsX(); b++){
      double x = st->GetBinCenter(b); TH1D *src = x < j80lo ? mb : (x < j100lo ? j80 : j100);
      st->SetBinContent(b, src->GetBinContent(b)); st->SetBinError(b, src->GetBinError(b));
    }
    TH1D *hs[4] = {mb, j80, j100, st};
    const char *hx[4] = {okabeHex[1], okabeHex[5], okabeHex[0], hexData};
    for(int k = 0; k < 4; k++){ hs[k]->SetLineColor(TColor::GetColor(hx[k])); hs[k]->SetMarkerColor(TColor::GetColor(hx[k])); hs[k]->SetMarkerStyle(k==3 ? markFilledCircle : markOpenCircle); hs[k]->SetMarkerSize(0.6); hs[k]->SetLineWidth(1); }

    // top: spectra
    pTop[i]->cd(); gPad->SetLogy(); gPad->SetLeftMargin(0.17); gPad->SetBottomMargin(0.02); gPad->SetTopMargin(0.08); gPad->SetRightMargin(0.03);
    TH1D *fr = (TH1D*) st->Clone(Form("fr_%d", i)); fr->Reset(); fr->SetTitle("");
    fr->GetXaxis()->SetRangeUser(50., hi); fr->GetYaxis()->SetRangeUser(0.3*st->GetBinContent(st->FindBin(hi-1)), 30.*st->GetBinContent(st->FindBin(60.)));
    fr->GetYaxis()->SetTitle("d#it{N}/d#it{p}_{T}  [Jet100 units]"); fr->GetYaxis()->SetTitleSize(0.06); fr->GetYaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetTitleOffset(1.3);
    fr->GetXaxis()->SetLabelSize(0.); fr->Draw();
    { const double dlo[3] = {50., 80., 120.}, dhi[3] = {250., hi, hi};
      for(int k = 0; k < 3; k++){ TH1D *dcl = (TH1D*) hs[k]->Clone(Form("d_%d_%d", i, k)); dcl->SetDirectory(nullptr);
        for(int b = 1; b <= dcl->GetNbinsX(); b++){ double x = dcl->GetBinCenter(b); if(x < dlo[k] || x > dhi[k]){ dcl->SetBinContent(b, 0.); dcl->SetBinError(b, 0.); } }
        dcl->Draw("e same"); } }
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.065); t.DrawLatex(0.22, 0.85, pp ? "pp" : Form("PbPb %s", lab[i]));
    TLine *l = new TLine(); l->SetLineStyle(7); l->SetLineColor(kGray+2);
    double y0 = fr->GetMinimum(), y1 = fr->GetMaximum();
    l->DrawLine(j80lo, y0, j80lo, y1); l->DrawLine(j100lo, y0, j100lo, y1);
    if(i == 0){
      // legend entries from larger-marker clones so they are legible in the spare cell
      const char *ll[3] = {"MinBias, per event, scaled", "Jet80, scaled", "Jet100"};
      leg = makeLegend(0.04, 0.42, 0.96, 0.92, 0.055);
      for(int k = 0; k < 3; k++){ TH1D *lc = (TH1D*) hs[k]->Clone(Form("leg_%d", k)); lc->SetDirectory(nullptr); lc->SetMarkerSize(1.3); lc->SetLineWidth(2); leg->AddEntry(lc, ll[k], "pe"); }
      leg->AddEntry(l, "stitch boundaries", "l");
    }

    // bottom: the two normalization ratios, 10 GeV bins: MinBias/Jet80 over 100-200
    // (flat where the window sits) and Jet80/Jet100 over 150-350, 20 GeV bins
    pBot[i]->cd(); gPad->SetLeftMargin(0.17); gPad->SetBottomMargin(0.3); gPad->SetTopMargin(0.02); gPad->SetRightMargin(0.03);
    TH1D *fr2 = (TH1D*) fr->Clone(Form("fr2_%d", i)); fr2->GetYaxis()->SetRangeUser(0.5, 1.5); fr2->GetXaxis()->SetLabelSize(0.08); fr2->GetXaxis()->SetTitleSize(0.09); fr2->GetXaxis()->SetTitle("jet #it{p}_{T} [GeV]");
    fr2->GetYaxis()->SetTitle("ratio"); fr2->GetYaxis()->SetTitleSize(0.075); fr2->GetYaxis()->SetLabelSize(0.065); fr2->GetYaxis()->SetTitleOffset(1.0); fr2->GetYaxis()->SetNdivisions(505);
    gPad->SetLogy(0); fr2->Draw();
    TH1D *num[2] = {mb, j80}, *den[2] = {j80, j100}; const double rlo[2] = {100., 150.}, rhi[2] = {200., 350.};
    const char *rhx[2] = {okabeHex[1], okabeHex[5]}; const char *rlab[2] = {"MinBias / Jet80", "Jet80 / Jet100"};
    for(int k = 0; k < 2; k++){
      TH1D *n = (TH1D*) num[k]->Clone(Form("rn_%d_%d", i, k)); n->SetDirectory(nullptr); n->Rebin(4);
      TH1D *dd = (TH1D*) den[k]->Clone(Form("rd_%d_%d", i, k)); dd->SetDirectory(nullptr); dd->Rebin(4);
      n->Divide(dd);
      for(int b = 1; b <= n->GetNbinsX(); b++){ double x = n->GetBinCenter(b); if(x < rlo[k] || x > rhi[k]){ n->SetBinContent(b, -9.); n->SetBinError(b, 0.); } }
      n->SetLineColor(TColor::GetColor(rhx[k])); n->SetMarkerColor(TColor::GetColor(rhx[k])); n->SetMarkerStyle(k == 0 ? markFilledCircle : markFilledSquare); n->SetMarkerSize(0.7);
      n->Draw("e same");
      if(i == 0){ TH1D *lc = (TH1D*) n->Clone(Form("legr_%d", k)); lc->SetDirectory(nullptr); lc->SetMarkerSize(1.3); lc->SetLineWidth(2); leg->AddEntry(lc, Form("ratio: %s", rlab[k]), "pe"); }
    }
    TLine *one = new TLine(50., 1., hi, 1.); one->SetLineStyle(2); one->Draw();
  }
  c->cd(6);
  leg->Draw();
  TLatex tl; tl.SetNDC(); tl.SetTextFont(42); tl.SetTextSize(0.05);
  tl.SetTextSize(0.045); tl.DrawLatex(0.04, 0.32, "calo jets, anti-#it{k}_{T} #it{R} = 0.4, |#eta| < 1.6");
  savePdfTight(c, "../../../figures/JetsPerZ/stitchedComponents_caloJets.pdf");
  return;
}
