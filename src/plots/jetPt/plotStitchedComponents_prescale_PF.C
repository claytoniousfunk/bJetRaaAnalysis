// The inclusive trigger stitch AS THE CHAIN DOES IT since 2026-11-17 (prescale stitch,
// nominal): copy of plotStitchedComponents_PFJets.C (which draws the old spectrum-matched
// stitch and is kept), with the components taken from inclusiveJetsPerZSys_PF.C itself:
// MinBias x k_MB (effective MinBias prescale relative to the unprescaled Jet100 bit, from
// event counts) x (1 - forest-CS fake fraction) (fake subtraction before 2026-12-10), Jet80 x its mean recorded HLT prescale, Jet100
// unscaled, switch points cntJ80Lo / cntJ100Lo. Nothing is matched, so the ratio panels
// (each from its switch point up) test the normalization. pp, then 50-80% ... 0-10%,
// each panel scaled to the stitched spectrum over 50-300 GeV (AN fig:stitch, 2026-12-04).
// Output: figures/JetsPerZ/stitchedComponents_prescale_PFJets.pdf
// Usage (from src/plots/jetPt/): root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' plotStitchedComponents_prescale_PF.C
#include "/home/clayton/Analysis/code/bJetRaaAnalysis/src/calculateJetsPerZ/inclusiveJetsPerZSys_PF.C"
#include "/home/clayton/Analysis/code/bJetRaaAnalysis/headers/plotting/plotStyle.h"
static double win(TH1D *h, double lo, double hi){ return h->Integral(h->FindBin(lo+0.01), h->FindBin(hi-0.01)); }

void plotStitchedComponents_prescale_PF(){
  modeMB = true; nomFloor = 60.; centMode = ""; trigAA = "plain"; prescaleK80 = true; evtCountStitch = true;
  if(!loadInputs()) return;
  Opts o;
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
  const char *lab[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};   // chain index: 1 = 0-10%
  const char *hx[3] = {okabeHex[1], okabeHex[5], hexData};
  const int mk[3] = {markFilledCircle, markFilledSquare, markFilledDiamond};
  const double msz[3] = {1.4, 1.3, 2.1};
  const double yMin = 5e-7, yMax = 0.6;

  for(int ip = 0; ip < nP; ip++){
    const int i = sysIdx[ip]; bool pp = (i == 0); int ci = i-1;
    // the chain's own legs: MinBias x k_MB x (1 - the forest-CS fake fraction) (stitch() with mbOnly),
    // Jet80 x <HLT Jet80 prescale>, Jet100 unscaled; switch points cntJ80Lo / cntJ100Lo
    mbOnly = true;  TH1D *mb = stitch(i, o, Form("mbLeg_%d", i)); mbOnly = false;
    TH1D *j80 = (TH1D*) raw[i].j80->Clone(Form("j80Leg_%d", i)); j80->SetDirectory(nullptr); j80->Scale(cntK80[i]);
    TH1D *j100 = (TH1D*) raw[i].j100->Clone(Form("j100Leg_%d", i)); j100->SetDirectory(nullptr);
    TH1D *st = stitch(i, o, Form("st_%d", i));
    if(ip == 0) printf("jet pT axis: %d bins, [%g, %g]\n", mb->GetNbinsX(), mb->GetXaxis()->GetXmin(), mb->GetXaxis()->GetXmax());
    const double j80lo = cntJ80Lo[i], j100lo = cntJ100Lo[i];
    printf("%-12s k_MB %.4g  k_80 %.4f  switches %g / %g GeV\n", sysLabel[i], cntKMB[i], cntK80[i], j80lo, j100lo);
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
          { double a = 0., ea = 0., bb = 0., eb = 0.; a = num[k]->IntegralAndError(num[k]->FindBin(rlo[k] + 1e-3), num[k]->FindBin(rhi[k] - 1e-3), ea);
            bb = den[k]->IntegralAndError(den[k]->FindBin(rlo[k] + 1e-3), den[k]->FindBin(rhi[k] - 1e-3), eb);
            printf("  %-12s %s over %g-%g GeV: %.3f +- %.3f\n", sysLabel[i], k == 0 ? "MB / Jet80" : "Jet80 / Jet100", rlo[k], rhi[k], a/bb, a/bb*sqrt(pow(ea/a, 2) + pow(eb/bb, 2))); }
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
  savePdfTight(c, "../../../figures/JetsPerZ/stitchedComponents_prescale_PFJets.pdf");
}
