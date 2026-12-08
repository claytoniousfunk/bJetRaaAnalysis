// PF-jet copy of plotStitchedComponents_caloJets.C (2026-10-07): the samples
// calculateJetsPerZ.cc stitches in its "MBcaloMatched" PF mode
// (calculateJetsPerZ(false,-1,-1.,false,true); see inclusiveJetsPerZSys_PF.C):
// pp plain ak4PF (MinBias 2026-07-06, Jet60 sibling repo 2026-03-10,
// Jet80 / Jet100 2026-07-27); PbPb MinBias = the calo-matched 2026-10-06
// scan, Jet80 / Jet100 = the sibling repo's plain akCs4PF 2026-05-05 scans.
// Per-class turn-on stitch edges (2026-10-08) instead of the calo macro's fixed windows; since 2026-11-01 a 1x5 shared-border row, each panel normalized to the stitched spectrum over 50-300 GeV.  2026-11-05: ratios only above their switch points, legends moved off the data. Keep the file list in
// step with openScanFiles() there.
// Output: figures/JetsPerZ/stitchedComponents_PFJets.pdf
// Usage: root -l -b -q plotStitchedComponents_PFJets.C   (from src/plots/jetPt/)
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

void plotStitchedComponents_PFJets(){
  const char *d = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/";
  TFile *ppMB = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_MinBias_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-6.root");
  TFile *pp60 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_HighEGJet_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_2026-3-10.root");
  TFile *pp80 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root");
  TFile *pp100 = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root");
  TFile *aaMB = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root");
  TFile *aa80 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-5-5.root");
  TFile *aa100 = TFile::Open("/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PbPb/latest/PbPb_HardProbes_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-5-5.root");
  if(!ppMB || !pp60 || !pp80 || !pp100 || !aaMB || !aa80 || !aa100){ printf("ERROR: input missing\n"); return; }

  // per-class stitch edges from the PF trigger turn-ons (deriveTriggerThresholds_PFJets.C;
  // turnOnJ80Lo / turnOnJ100Lo in calculateJetsPerZ.cc, 2026-10-08): index 0 = pp, 1-4 = classes.
  // MinBias is normalized to Jet80 over [edge80, edge80 + 40]; no Jet60 segment.
  const double edge80[5]  = {115., 140., 145., 115., 120.};
  const double edge100[5] = {140., 155., 155., 140., 140.};
  const double hi = 500.;
  gStyle->SetOptStat(0);
  // 1x5 row, pp then peripheral to central, spectrum over ratio, panels sharing
  // borders (2026-11-01). Text in font 43 (pixels), so every pad matches.
  const int nP = 5;
  const int sysIdx[nP] = {0, 4, 3, 2, 1};   // index into the edge arrays and histogram classes
  const double xLo = 50., xHi = 300.;
  const double displayEdges[] = {50,60,70,80,90,100,110,120,130,140,150,160,170,180,190,200,220,240,260,280,300};
  const int nDisplay = sizeof(displayEdges)/sizeof(double) - 1;
  TCanvas *c = new TCanvas("cStitch", "", 1600, 680);
  const double lm = 0.065, rm = 0.012, bm = 0.145, tm = 0.075;
  const double padW = (1. - lm - rm)/nP, yBreak = bm + (1. - bm - tm)*0.30;
  const int txt = 27, lbl = 25;
  const char *lab[5] = {"pp", coarseLabel[0], coarseLabel[1], coarseLabel[2], coarseLabel[3]};
  const char *hx[3] = {okabeHex[1], okabeHex[5], hexData};
  const int mk[3] = {markFilledCircle, markFilledSquare, markFilledDiamond};
  const double msz[3] = {1.4, 1.3, 2.1};
  const double yMin = 5e-7, yMax = 0.6;

  for(int ip = 0; ip < nP; ip++){
    const int i = sysIdx[ip]; bool pp = (i == 0); int ci = i-1;
    TH1D *mb = get(pp ? ppMB : aaMB, "h_inclRecoJetPt", ci);
    TH1D *vz = get(pp ? ppMB : aaMB, "h_vz", ci);
    TH1D *j80 = get(pp ? pp80 : aa80, "h_inclRecoJetPt", ci);
    TH1D *j100 = get(pp ? pp100 : aa100, "h_inclRecoJetPt", ci);
    if(!mb || !vz || !j80 || !j100){ printf("ERROR: histogram missing, %s\n", lab[i]); return; }
    if(ip == 0) printf("jet pT axis: %d bins, [%g, %g]\n", mb->GetNbinsX(), mb->GetXaxis()->GetXmin(), mb->GetXaxis()->GetXmax());
    const double j80lo = edge80[i], j100lo = edge100[i], mbLo = j80lo, mbHi = j80lo + 40.;
    mb->Scale(1./vz->Integral());
    j80->Scale(win(j100, j100lo, hi)/win(j80, j100lo, hi));
    mb->Scale(win(j80, mbLo, mbHi)/win(mb, mbLo, mbHi));   // pp too: no Jet60 segment in the PF chain
    TH1D *st = (TH1D*) j100->Clone(Form("st_%d", i)); st->SetDirectory(nullptr);
    for(int b = 1; b <= st->GetNbinsX(); b++){
      double x = st->GetBinCenter(b); TH1D *src = x < j80lo ? mb : (x < j100lo ? j80 : j100);
      st->SetBinContent(b, src->GetBinContent(b)); st->SetBinError(b, src->GetBinError(b));
    }
    // common y axis: every component scaled so the stitched spectrum has unit area over the panel
    const double norm = win(st, xLo, xHi);
    TH1D *hs[3] = {mb, j80, j100};
    for(TH1D *h : hs) h->Scale(1./norm);

    for(int row = 0; row < 2; row++){
      c->cd();
      const double y1 = row == 0 ? yBreak : 0., y2 = row == 0 ? 1. : yBreak;
      const double x1 = ip == 0 ? 0. : lm + ip*padW, x2 = ip == nP-1 ? 1. : lm + (ip+1)*padW;
      TPad *p = new TPad(Form("pad_%d_%d", ip, row), "", x1, y1, x2, y2); p->Draw(); p->cd();
      p->SetLeftMargin(ip == 0 ? lm/(x2 - x1) : 0.); p->SetRightMargin(ip == nP-1 ? rm/(x2 - x1) : 0.);
      p->SetTopMargin(row == 0 ? tm/(y2 - y1) : 0.); p->SetBottomMargin(row == 1 ? bm/(y2 - y1) : 0.);
      p->SetTicks(1, 1); p->SetLogy(row == 0);
      TH1F *fr = row == 0 ? p->DrawFrame(xLo, yMin, xHi, yMax) : p->DrawFrame(xLo, 0.6, xHi, 1.4);
      for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(lbl); ax->SetTitle(""); ax->SetTickLength(0.03); }
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetLabelOffset(0.03);
      if(row == 0) fr->GetXaxis()->SetLabelSize(0);
      if(ip > 0){ fr->GetYaxis()->SetLabelSize(0); fr->GetXaxis()->ChangeLabel(1, -1, 0.); }   // the first label would be cut by the pad edge
      if(row == 1 && ip < nP-1) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);   // "300" against the next pad's first label
      if(row == 1){ fr->GetYaxis()->SetNdivisions(504); if(ip == 0) fr->GetYaxis()->ChangeLabel(-1, -1, 0.); }

      if(row == 0){
        const double dlo[3] = {50., 80., 120.}, dhi[3] = {250., xHi, xHi};   // where each sample is worth showing
        TH1D *lc[3];
        for(int k = 0; k < 3; k++){
          TH1D *d = (TH1D*) hs[k]->Rebin(nDisplay, Form("d_%d_%d", ip, k), displayEdges);
          d->SetDirectory(nullptr); d->Scale(1., "width");
          for(int b = 1; b <= d->GetNbinsX(); b++){ if(d->GetBinLowEdge(b) < dlo[k] - 1e-6 || d->GetXaxis()->GetBinUpEdge(b) > dhi[k] + 1e-6){ d->SetBinContent(b, 0.); d->SetBinError(b, 0.); } }
          styleH(d, hx[k], mk[k], msz[k]); d->SetLineWidth(3); d->Draw("E1 X0 same"); lc[k] = d;
        }
        TLine *l = new TLine(); l->SetLineStyle(7); l->SetLineWidth(2); l->SetLineColor(kGray+2);
        l->DrawLine(j80lo, yMin, j80lo, 0.1); l->DrawLine(j100lo, yMin, j100lo, 0.1);   // stop below the class label
        TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(txt); t.SetTextAlign(33);
        t.DrawLatex(ip == nP-1 ? 0.95*(1. - p->GetRightMargin()) : 0.95, 1. - p->GetTopMargin() - 0.03, pp ? "pp" : Form("PbPb %s", lab[i]));
        // upper right of the frame, clear of the falling spectrum and the stitch points
        const double fL = p->GetLeftMargin(), fW = 1. - fL - p->GetRightMargin(), fT = 1. - p->GetTopMargin();
        // legend in the empty upper right of the pp panel, right of the switch points and above the spectrum (2026-11-05)
        if(ip == 0){
          TLegend *lg = new TLegend(fL + 0.38*fW, fT - 0.48, fL + 0.99*fW, fT - 0.12); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(lbl-3);
          lg->AddEntry(lc[0], "Minimum bias", "pe"); lg->AddEntry(lc[1], "Jet80", "pe"); lg->AddEntry(lc[2], "Jet100", "pe"); lg->AddEntry(l, "Switch point", "l");
          lg->Draw();
        }
      } else {
        // the two normalization ratios, each from its switch point up (the trigger
        // plateau, where the samples are matched; 2026-11-05: below it the ratio
        // only showed the turn-on)
        TH1D *num[2] = {mb, j80}, *den[2] = {j80, j100}; const double rlo[2] = {j80lo, j100lo}, rhi[2] = {200., xHi};
        TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray+2); one->Draw();
        TH1D *lc[2];
        for(int k = 0; k < 2; k++){
          TH1D *n = (TH1D*) num[k]->Clone(Form("rn_%d_%d", ip, k)); n->SetDirectory(nullptr); n->Rebin(4);
          TH1D *dd = (TH1D*) den[k]->Clone(Form("rd_%d_%d", ip, k)); dd->SetDirectory(nullptr); dd->Rebin(4);
          n->Divide(dd);
          for(int b = 1; b <= n->GetNbinsX(); b++){ double x = n->GetBinCenter(b); if(x < rlo[k] || x > rhi[k]){ n->SetBinContent(b, -9.); n->SetBinError(b, 0.); } }
          styleH(n, hx[k], mk[k], msz[k]); n->SetLineWidth(3); n->Draw("E1 X0 same"); lc[k] = n;
        }
        if(ip == 1){   // the 50-80% ratio pad, above the points at unity
          TLegend *lg = new TLegend(0.03, 0.74, 0.99, 0.97); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(lbl-4); lg->SetNColumns(2);
          lg->AddEntry(lc[0], "MB / Jet80", "pe"); lg->AddEntry(lc[1], "Jet80 / Jet100", "pe"); lg->Draw();
        }
      }
      p->RedrawAxis();
    }
  }
  c->cd();
  TLatex tl; tl.SetNDC(); tl.SetTextFont(43); tl.SetTextSize(txt+2);
  tl.SetTextAlign(21); tl.DrawLatex(lm + (1. - lm - rm)/2., 0.022, "#it{p}_{T}^{jet} (GeV)");
  tl.SetTextAngle(90); tl.SetTextAlign(21);
  tl.DrawLatex(0.019, yBreak + (1. - tm - yBreak)/2., "(1/#it{N}) d#it{N}/d#it{p}_{T}^{jet} (GeV^{-1})");
  tl.DrawLatex(0.019, bm + (yBreak - bm)/2., "Ratio");
  tl.SetTextAngle(0); tl.SetTextAlign(11); tl.SetTextFont(63); tl.DrawLatex(lm, 1. - tm + 0.018, "CMS Internal");
  tl.SetTextFont(43); tl.SetTextSize(lbl); tl.SetTextAlign(31);
  tl.DrawLatex(1. - rm, 1. - tm + 0.018, "#sqrt{#it{s}_{NN}} = 5.02 TeV   anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
  savePdfTight(c, "../../../figures/JetsPerZ/stitchedComponents_PFJets.pdf");

  // ---- one class, compact, for the talk (2026-10-12): the three components and
  // the stitched spectrum of PbPb 0-10%, no ratio pad, "CMS Internal" label.
  // Output: figures/JetsPerZ/stitchedComponents_PFJets_C1_simple.pdf
  {
    const int i = 1, ci = 0;
    TH1D *mb = get(aaMB, "h_inclRecoJetPt", ci), *vz = get(aaMB, "h_vz", ci), *j80 = get(aa80, "h_inclRecoJetPt", ci), *j100 = get(aa100, "h_inclRecoJetPt", ci);
    const double j80lo = edge80[i], j100lo = edge100[i], mbLo = j80lo, mbHi = j80lo + 40.;
    mb->Scale(1./vz->Integral());
    j80->Scale(win(j100, j100lo, hi)/win(j80, j100lo, hi));
    mb->Scale(win(j80, mbLo, mbHi)/win(mb, mbLo, mbHi));
    TH1D *st = (TH1D*) j100->Clone("st_simple"); st->SetDirectory(nullptr);
    for(int b = 1; b <= st->GetNbinsX(); b++){ double x = st->GetBinCenter(b); TH1D *src = x < j80lo ? mb : (x < j100lo ? j80 : j100); st->SetBinContent(b, src->GetBinContent(b)); st->SetBinError(b, src->GetBinError(b)); }
    TH1D *hs[4] = {mb, j80, j100, st}; const char *hx[4] = {okabeHex[1], okabeHex[5], okabeHex[0], hexData};
    for(int k = 0; k < 4; k++){ hs[k]->Rebin(2); hs[k]->SetLineColor(TColor::GetColor(hx[k])); hs[k]->SetMarkerColor(TColor::GetColor(hx[k])); hs[k]->SetMarkerStyle(k == 3 ? markFilledCircle : markOpenCircle); hs[k]->SetMarkerSize(k == 3 ? 0.9 : 0.8); hs[k]->SetLineWidth(1); }
    TCanvas *cs = new TCanvas("cStitchSimple", "", 700, 640);
    cs->SetLeftMargin(0.16); cs->SetRightMargin(0.04); cs->SetTopMargin(0.08); cs->SetBottomMargin(0.14); cs->SetTicks(1, 1); cs->SetLogy();
    TH1D *fr = (TH1D*) st->Clone("fr_simple"); fr->Reset(); fr->SetTitle("");
    fr->GetXaxis()->SetRangeUser(50., hi); fr->GetYaxis()->SetRangeUser(0.3*st->GetBinContent(st->FindBin(hi-1)), 30.*st->GetBinContent(st->FindBin(60.)));
    fr->GetYaxis()->SetTitle("d#it{N}/d#it{p}_{T} (arb. units)"); fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)");
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); ax->SetTitleSize(0.055); ax->SetLabelSize(0.048); }
    fr->GetYaxis()->SetTitleOffset(1.35); fr->GetXaxis()->SetTitleOffset(1.1); fr->Draw();
    const double dlo[3] = {50., 80., 120.}, dhi[3] = {250., hi, hi};
    for(int k = 0; k < 3; k++){ TH1D *dcl = (TH1D*) hs[k]->Clone(Form("ds_%d", k)); dcl->SetDirectory(nullptr);
      for(int b = 1; b <= dcl->GetNbinsX(); b++){ double x = dcl->GetBinCenter(b); if(x < dlo[k] || x > dhi[k]){ dcl->SetBinContent(b, 0.); dcl->SetBinError(b, 0.); } }
      dcl->Draw("e same"); }
    TLine *l = new TLine(); l->SetLineStyle(7); l->SetLineColor(kGray+2);
    l->DrawLine(j80lo, fr->GetMinimum(), j80lo, fr->GetMaximum()); l->DrawLine(j100lo, fr->GetMinimum(), j100lo, fr->GetMaximum());
    TLatex t; t.SetNDC(); t.SetTextAlign(11);
    t.SetTextFont(62); t.SetTextSize(0.046); t.DrawLatex(0.16, 0.935, "CMS Internal");
    t.SetTextFont(42); t.SetTextSize(0.048); t.DrawLatex(0.20, 0.86, "PbPb 0-10%");
    t.SetTextSize(0.040); t.DrawLatex(0.20, 0.80, "anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6");
    TLegend *lg = makeLegend(0.50, 0.58, 0.95, 0.78, 0.042);
    const char *ll[3] = {"minimum bias", "Jet80", "Jet100"};
    for(int k = 0; k < 3; k++){ TH1D *lc = (TH1D*) hs[k]->Clone(Form("legs_%d", k)); lc->SetDirectory(nullptr); lc->SetMarkerSize(1.2); lg->AddEntry(lc, ll[k], "pe"); }
    lg->AddEntry(l, "stitch boundaries", "l"); lg->Draw();
    savePdfTight(cs, "../../../figures/JetsPerZ/stitchedComponents_PFJets_C1_simple.pdf");
  }
  return;
}
