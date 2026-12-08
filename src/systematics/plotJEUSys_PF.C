// Extraction of the jet energy scale (JEU) systematic of the inclusive jets per Z,
// PF MBcaloMatched deck chain (2026-10-21, systematics walkthrough, item B1).
//
// The systematic (inclusiveJetsPerZSys_PF.C): the reconstructed pT of the simulated
// jets is shifted by +/- the AK4PF JEC uncertainty (pp: Spring18_ppRef5TeV_V6_MC,
// PbPb: Autumn18_HI_V8_MC), the shifted and unshifted reco spectra are unfolded with
// the nominal response and N_iter of each system, and shifted / unshifted at particle
// level is the JEU per system. In PbPb / pp the two shifts are applied together
// (correlated): ratio per variation, then the envelope.
//
// Figures (figures/systematics/JEU/, CMS Internal):
//   JEUSys_input_PF.pdf     the JEC uncertainty vs jet pT averaged over |eta| slices up to 1.6, PbPb
//                           and pp panels: 2nd arg etaStep = 0.2 (default) = slices of 0.2; other > 0 =
//                           uniform slices of that width (JEUSys_input_step<w>_PF.pdf); < 0 = the
//                           uncertainty tables' own eta bins (0.087 wide, = the HCAL towers; last slice
//                           1.566-1.6; JEUSys_input_native_PF.pdf); etaStep = 0 =
//                           JEUSys_input_coarse_PF.pdf, slices < 0.5, 0.5-1.0, 1.0-1.6 on one panel
//   JEUSys_shifts_PF.pdf    per system: shifted / nominal after unfolding (the systematic),
//                           up and down, 3x2 shared borders (no reco-level lines since 2026-12-07, user);
//                           shaded: 1 +- the assigned (smoothed) value from 80 GeV (_smoothSys file)
//   JEUSys_RZ_PF.pdf        on R_Z = PbPb / pp per class: PbPb and pp JEU alone and their quadrature sum
//                           (pp and PbPb uncorrelated); shaded: the assigned (smoothed) value from 80 GeV.
//                           The correlated value is not drawn since 2026-12-07 (user)
//   JEUSys_dataShape_PF.pdf cross-check: the JEU from the measured reco spectrum shifted analytically
//                           (jeuDataShape) against the nominal, per system and on R_Z
//
// Inputs: rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root
//           (inclusiveJetsPerZSys_PF.C with saveVariations: h_var_JEU_<k>_<sys>, h_jeuReco_<k>_<sys>,
//            k = 0 nominal, 1 up, 2 down; native 5 GeV)
//         the deck-chain inclusive systematics file (the JEU actually assigned, reporting axis)
//         JetEnergyCorrections/*_Uncertainty_AK4PF.txt
// Usage: root -l -b -q plotJEUSys_PF.C      (from src/systematics/; 'plotJEUSys_PF.C(true)' = only the input figure)
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../JetEnergyCorrections/JetUncertainty.h"

namespace jeus {
const char *fVar = "../../rootFiles/systematics/inclJetsPerZVariations_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root";
const char *fSys = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
const char *fUncPP = "../../JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_Uncertainty_AK4PF.txt";
const char *fUncAA = "../../JetEnergyCorrections/Autumn18_HI_V8_MC_Uncertainty_AK4PF.txt";
const char *fSmooth = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch_smoothSys.root";
const char *figDir = "../../figures/systematics/JEU";
// cross-check: inclusiveJetsPerZSys_PF.C with jeuDataShape = true (the measured reco spectrum shifted analytically)
const char *fSysXC = "../../rootFiles/systematics/jeuDataShape_crossCheck_2026-10-21/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root";
// peripheral to central
const int N = 5;
const char *sysT[N] = {"pp", "C4", "C3", "C2", "C1"};
const char *lab[N]  = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const double ptLo = 60., ptHi = 500.;

// rebin a native-axis spectrum to the reporting axis of 'ref' (bins by centre), as shifts() does
TH1D* toAxis(TH1D *h, TH1 *ref, const char *name){
  TH1D *o = (TH1D*) ref->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const int j = o->FindBin(h->GetBinCenter(i)); if(j < 1 || j > o->GetNbinsX()) continue;
    o->SetBinContent(j, o->GetBinContent(j) + h->GetBinContent(i));
  }
  return o;
}
TH1D* ratioH(TH1D *a, TH1D *b, const char *name){
  TH1D *r = (TH1D*) a->Clone(name); r->SetDirectory(nullptr);
  for(int i = 1; i <= r->GetNbinsX(); i++){ const double d = b->GetBinContent(i); r->SetBinContent(i, d > 0. ? a->GetBinContent(i)/d : 0.); r->SetBinError(i, 0.); }
  return r;
}
void styleLineH(TH1 *h, int col, int ls, int lw){ h->SetLineColor(col); h->SetLineStyle(ls); h->SetLineWidth(lw); h->SetMarkerSize(0); }
void cmsHead(TCanvas *c, double lm, double rm, double tm, const char *right, double sc = 1.){
  c->cd(); TLatex t; t.SetNDC(); t.SetTextAlign(11);
  const double y = 1. - tm + 0.018*sc;
  t.SetTextFont(61); t.SetTextSize(0.055*sc); t.DrawLatex(lm, y, "CMS");
  t.SetTextFont(52); t.SetTextSize(0.042*sc); t.DrawLatex(lm + 0.135*sc*(double(c->GetWh())/c->GetWw()), y, "Internal");
  t.SetTextFont(42); t.SetTextAlign(31); t.DrawLatex(1. - rm, y, right);
}
} // namespace jeus

void plotJEUSys_PF(bool inputOnly = false, double etaStep = 0.2){
  using namespace jeus;
  TFile *fv = TFile::Open(fVar), *fs = TFile::Open(fSys);
  if(!fv || fv->IsZombie() || !fs || fs->IsZombie()){ printf("ERROR: input missing (run inclusiveJetsPerZSys_PF.C with saveVariations)\n"); return; }
  initPlotStyle();
  gSystem->mkdir(figDir, true);
  const int cUp = TColor::GetColor(okabeHex[6]), cDn = TColor::GetColor(okabeHex[5]);

  // ---- 1. the JEC uncertainty -----------------------------------------------------
  // |eta| slices of the analysis acceptance (etaMax = 1.6), the uncertainty averaged uniformly over each
  // slice, both signs of eta, on a 0.01 grid (the tables are binned in eta at 0.087-0.09).
  // etaStep > 0: uniform slices of that width, PbPb and pp in two panels (0.2: JEUSys_input_PF.pdf, the AN
  // figure; else JEUSys_input_step<w>_PF.pdf); etaStep < 0: the tables' own eta bins up to 1.6 (both tables
  // share them), two panels (JEUSys_input_native_PF.pdf);
  // etaStep = 0: the three slices < 0.5, 0.5-1.0, 1.0-1.6 on one panel (JEUSys_input_coarse_PF.pdf)
  {
    JetUncertainty uPP(fUncPP), uAA(fUncAA);
    std::vector<double> eLo, eHi;
    const bool native = etaStep < 0.;
    if(native){
      const double tb[] = {0., 0.087, 0.174, 0.261, 0.348, 0.435, 0.522, 0.609, 0.696, 0.78525, 0.8745, 0.95925,
                           1.044, 1.131, 1.218, 1.305, 1.392, 1.479, 1.566, 1.6};
      for(int i = 0; i + 1 < int(sizeof(tb)/sizeof(double)); i++){ eLo.push_back(tb[i]); eHi.push_back(tb[i+1]); }
    }
    else if(etaStep > 0.){ for(double x = 0.; x < 1.6 - 1e-6; x += etaStep){ eLo.push_back(x); eHi.push_back(std::min(1.6, x + etaStep)); } }
    else { eLo = {0.0, 0.5, 1.0}; eHi = {0.5, 1.0, 1.6}; }
    const int nE = eLo.size();
    std::vector<TString> etaL(nE);
    for(int e = 0; e < nE; e++){
      if(native) etaL[e] = Form("%.3f#minus%.3f", eLo[e], eHi[e]);
      else etaL[e] = eLo[e] < 1e-6 ? Form("|#it{#eta}| < %.1f", eHi[e]) : Form("%.1f < |#it{#eta}| < %.1f", eLo[e], eHi[e]);
    }
    std::vector<int> etaCol(nE);
    if(nE == 3){ etaCol = {TColor::GetColor(okabeHex[5]), TColor::GetColor(okabeHex[3]), TColor::GetColor(okabeHex[6])}; }
    else { gStyle->SetPalette(kViridis); const int nc = TColor::GetNumberOfColors();
           for(int e = 0; e < nE; e++) etaCol[e] = TColor::GetColorPalette(int((0.92*e/(nE - 1.))*(nc - 1))); }
    // slice means
    std::vector<TGraph*> gA(nE), gP(nE); double yMax = 0.;
    printf("\n  JEC uncertainty (%%), slice mean [min, max over the slice], PbPb | pp\n");
    for(int e = 0; e < nE; e++){
      gA[e] = new TGraph(); gP[e] = new TGraph();
      for(double pt = ptLo; pt <= ptHi + 1e-6; pt += 2.){
        double sA = 0., sP = 0., mnA = 1e9, mxA = -1., mnP = 1e9, mxP = -1.; int n = 0;
        for(int sg = -1; sg <= 1; sg += 2) for(double x = eLo[e] + 0.005; x < eHi[e]; x += 0.01){
          uAA.SetJetPT(pt); uAA.SetJetEta(sg*x); uAA.SetJetPhi(0.);
          uPP.SetJetPT(pt); uPP.SetJetEta(sg*x); uPP.SetJetPhi(0.);
          const double vA = 100.*uAA.GetUncertainty().second, vP = 100.*uPP.GetUncertainty().second;
          sA += vA; sP += vP; n++;
          mnA = std::min(mnA, vA); mxA = std::max(mxA, vA); mnP = std::min(mnP, vP); mxP = std::max(mxP, vP);
        }
        gA[e]->SetPoint(gA[e]->GetN(), pt, sA/n); gP[e]->SetPoint(gP[e]->GetN(), pt, sP/n);
        yMax = std::max(yMax, std::max(sA, sP)/n);
        if(fabs(pt - 80.) < 1e-6 || fabs(pt - 100.) < 1e-6 || fabs(pt - 150.) < 1e-6 || fabs(pt - 200.) < 1e-6 || fabs(pt - 300.) < 1e-6)
          printf("    %-28s pT %3.0f GeV: %.2f [%.2f, %.2f] | %.2f [%.2f, %.2f]\n", etaL[e].Data(), pt, sA/n, mnA, mxA, sP/n, mnP, mxP);
      }
      for(TGraph *g : {gA[e], gP[e]}){ g->SetLineColor(etaCol[e]); g->SetLineWidth(3); }
    }
    if(nE == 3){
      TCanvas *c = new TCanvas("cJEUin", "", 900, 750);
      c->SetMargin(0.13, 0.03, 0.13, 0.075); c->SetTicks(1, 1);
      TH1F *fr = c->DrawFrame(ptLo, 0., ptHi, 9.);
      fr->GetXaxis()->SetTitle("Jet #it{p}_{T} (GeV)"); fr->GetYaxis()->SetTitle("JEC uncertainty (%)");
      fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      TLegend *lg = makeLegend(0.17, 0.62, 0.62, 0.90, 0.036);
      TLegend *ls = makeLegend(0.60, 0.74, 0.95, 0.90, 0.036);
      for(int e = 0; e < nE; e++){
        gA[e]->SetLineStyle(1); gA[e]->Draw("l same"); gP[e]->SetLineStyle(7); gP[e]->Draw("l same");
        lg->AddEntry(gA[e], etaL[e], "l");
      }
      TGraph *dA = (TGraph*) gA[0]->Clone(), *dP = (TGraph*) gP[0]->Clone(); dA->SetLineColor(kBlack); dP->SetLineColor(kBlack);
      ls->AddEntry(dA, "PbPb (Autumn18 HI)", "l"); ls->AddEntry(dP, "pp (Spring18 ppRef)", "l");
      lg->Draw(); ls->Draw();
      TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.036); t.DrawLatex(0.60, 0.68, "anti-#it{k}_{T} #it{R} = 0.4 PF");
      cmsHead(c, 0.13, 0.03, 0.075, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
      savePdfTight(c, Form("%s/JEUSys_input_coarse_PF.pdf", figDir));
    } else {
      // two panels sharing the y axis: PbPb (left), pp (right)
      TCanvas *c = new TCanvas("cJEUin", "", 1500, 720);
      const double lm = 0.09, rm = 0.02, tm = 0.085, bm = 0.14, xs = lm + (1. - lm - rm)/2.;
      const double yTop = std::ceil(yMax*1.15 + 0.5);
      const char *sysL[2] = {"PbPb (Autumn18 HI)", "pp (Spring18 ppRef)"};
      for(int k = 0; k < 2; k++){
        c->cd();
        TPad *pd = new TPad(Form("pJEUin%d", k), "", k == 0 ? 0. : xs, 0., k == 0 ? xs : 1., 1.);
        const double pw = k == 0 ? xs : 1. - xs;
        pd->SetMargin(k == 0 ? lm/pw : 0., k == 0 ? 0. : rm/pw, bm, tm); pd->SetTicks(1, 1); pd->Draw(); pd->cd();
        TH1F *fr = pd->DrawFrame(ptLo, 0., ptHi - (k == 0 ? 1e-3 : 0.), yTop);
        fr->GetXaxis()->SetTitle("Jet #it{p}_{T} (GeV)"); fr->GetYaxis()->SetTitle(k == 0 ? "JEC uncertainty (%)" : "");
        const double ts = 0.052;
        fr->GetXaxis()->SetTitleSize(ts); fr->GetXaxis()->SetLabelSize(ts*0.9); fr->GetXaxis()->SetTitleOffset(1.1);
        fr->GetYaxis()->SetTitleSize(ts); fr->GetYaxis()->SetLabelSize(k == 0 ? ts*0.9 : 0.); fr->GetYaxis()->SetTitleOffset(1.0);
        fr->GetXaxis()->SetTickLength(0.02); fr->GetYaxis()->SetTickLength(0.015);
        for(int e = 0; e < nE; e++){ TGraph *g = k == 0 ? gA[e] : gP[e]; g->SetLineStyle(1); g->Draw("l same"); }
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(ts*0.95);
        const double xL = pd->GetLeftMargin() + 0.04, xR = 1. - pd->GetRightMargin() - 0.04, yT = 1. - tm - 0.075;
        t.SetTextAlign(11); t.DrawLatex(xL, yT, sysL[k]);
        if(k == 0){ t.SetTextAlign(31); t.DrawLatex(xR, yT, "anti-#it{k}_{T} #it{R} = 0.4 PF"); }
        else {
          const int nCol = nE > 8 ? 3 : 2, nRow = (nE + nCol - 1)/nCol;
          const double rowH = nE > 8 ? 0.052 : 0.068;
          TLegend *lg = makeLegend(xL - (nE > 8 ? 0.03 : 0.), yT - 0.03 - rowH*nRow, xR + (nE > 8 ? 0.03 : 0.), yT - 0.03, ts*(nE > 8 ? 0.68 : 0.85));
          lg->SetNColumns(nCol);
          if(native) lg->SetHeader("|#it{#eta}| bins of the uncertainty tables");
          for(int e = 0; e < nE; e++) lg->AddEntry(gA[e], etaL[e], "l");
          lg->Draw();
        }
      }
      cmsHead(c, lm, rm, tm, "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.15);
      TString out = native ? Form("%s/JEUSys_input_native_PF.pdf", figDir)
                  : fabs(etaStep - 0.2) < 1e-9 ? Form("%s/JEUSys_input_PF.pdf", figDir)
                  : Form("%s/JEUSys_input_step%s_PF.pdf", figDir, TString::Format("%g", etaStep).ReplaceAll(".", "p").Data());
      savePdfTight(c, out);
    }
  }
  if(inputOnly) return;

  // ---- 2. shifted / nominal per system, unfolded ------------------------------------
  TH1 *axRef = (TH1*) fs->Get("h_nom_C1_incl");
  if(!axRef){ printf("ERROR: reporting axis missing\n"); return; }
  {
    TCanvas *c = new TCanvas("cJEUsh", "", 1500, 1000);
    GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
    const double yLo = 0.55, yHi = 1.55;
    TH1D *legH[2] = {nullptr};
    TFile *fsm = TFile::Open(fSmooth);
    if(!fsm || fsm->IsZombie()){ printf("ERROR: smoothed-systematics file missing\n"); return; }
    const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
    TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);
    printf("\n  JEU, reported bins: unfolded up / down vs the assigned value (file)\n");
    for(int p = 0; p < 6; p++){
      const int ix = p % 3, iy = p / 3;
      g.at(ix, iy)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, ix, iy, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      if(p == 5){
        auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
        TLegend *lg = makeLegend(g.frameLeft(ix) + 0.05, 0.58, 0.95, 0.88, padSize(26.));
        lg->AddEntry(legH[0], "+JEU, unfolded", "l");
        lg->AddEntry(legH[1], "#minusJEU, unfolded", "l");
        lg->AddEntry(legBand, "assigned uncertainty", "f");
        lg->Draw();
        g.text(ix, iy, 0.58, "simulation, shifted / nominal", 0.050);
        g.text(ix, iy, 0.66, "nominal response and #it{N}_{iter} per system", 0.050);
        g.text(ix, iy, 0.74, "|#it{#eta}^{jet}| < 1.6", 0.050);
        continue;
      }
      const int i = p;
      TH1 *sm = (TH1*) fsm->Get(Form("h_sysRel_JEU_%s_incl", sysT[i]));
      if(!sm){ printf("ERROR: smoothed JEU missing for %s\n", sysT[i]); return; }
      for(int b = 1; b <= sm->GetNbinsX(); b++){
        const double lo = sm->GetXaxis()->GetBinLowEdge(b), hi = sm->GetXaxis()->GetBinUpEdge(b), v = sm->GetBinContent(b);
        if(lo < 80. - 1e-6 || hi > ptHi + 1e-6) continue;
        TBox *bx = new TBox(lo, 1. - v, hi, 1. + v); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
      }
      TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(3); one->SetLineColor(kGray+2); one->Draw();
      TH1D *U[3];
      for(int k = 0; k < 3; k++){
        TH1D *u = (TH1D*) fv->Get(Form("h_var_JEU_%d_%s", k, sysT[i]));
        if(!u){ printf("ERROR: JEU histograms missing for %s\n", sysT[i]); return; }
        U[k] = toAxis(u, axRef, Form("U%d_%d", k, i));
      }
      TH1D *uu = ratioH(U[1], U[0], Form("uu%d", i)), *ud = ratioH(U[2], U[0], Form("ud%d", i));
      styleLineH(uu, cUp, 1, 5); styleLineH(ud, cDn, 1, 5);
      for(TH1D *h : {uu, ud}) h->Draw("hist same");
      if(i == 0){ legH[0] = uu; legH[1] = ud; }
      g.text(ix, iy, 0.10, lab[i], 0.066);
      TH1 *as = (TH1*) fs->Get(i == 0 ? "h_sysRel_JEU_pp_incl" : Form("h_sysRel_JEU_%s_incl", sysT[i]));
      printf("    %-12s", lab[i]);
      for(int b = 1; b <= uu->GetNbinsX(); b++) printf("  %5.1f/%5.1f(%4.1f)", 100.*(uu->GetBinContent(b) - 1.), 100.*(ud->GetBinContent(b) - 1.), as ? 100.*as->GetBinContent(b) : -1.);
      printf("\n");
      gPad->RedrawAxis();
    }
    g.titles(c, "Jet #it{p}_{T} (GeV)", "Shifted / nominal", 0.036, 0.022, 0.025);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(c, Form("%s/JEUSys_shifts_PF.pdf", figDir));
  }

  // ---- 3. on R_Z: each system alone and their quadrature sum -----------------------
  {
    TCanvas *c = new TCanvas("cJEUrz", "", 1800, 800);
    GridPads g = makeGridPads(c, 4, 1, 0.065, 0.012, 0.14, 0.09);
    const int cAA = TColor::GetColor(okabeHex[6]), cPP = TColor::GetColor(okabeHex[5]);
    TFile *fsm = TFile::Open(fSmooth);
    if(!fsm || fsm->IsZombie()){ printf("ERROR: smoothed-systematics file missing\n"); return; }
    const int colBand = TColor::GetColor("#808080"); const double aBand = 0.35;
    TBox *legBand = new TBox(); legBand->SetFillColorAlpha(colBand, aBand); legBand->SetLineWidth(0);
    TH1 *lH[3] = {nullptr};
    TH1 *hpp = (TH1*) fs->Get("h_sysRel_JEU_pp_incl");
    for(int p = 0; p < 4; p++){
      const int i = p + 1;   // C4 .. C1
      g.at(p, 0)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, 50.); g.styleFrame(fr, p, 0, 0.060);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(p > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      TH1 *haa = (TH1*) fs->Get(Form("h_sysRel_JEU_%s_incl", sysT[i])), *hrz = (TH1*) fs->Get(Form("h_sysRel_JEU_PbPbOverPP_%s_incl", sysT[i]));
      TH1D *a = (TH1D*) haa->Clone(Form("a%d", p)), *q = (TH1D*) hpp->Clone(Form("q%d", p)), *r = (TH1D*) hrz->Clone(Form("r%d", p));
      for(TH1D *h : {a, q, r}){ h->SetDirectory(nullptr); }
      for(int b = 1; b <= r->GetNbinsX(); b++)   // the stored R_Z value must be the uncorrelated sum
        if(fabs(r->GetBinContent(b) - hypot(haa->GetBinContent(b), hpp->GetBinContent(b))) > 1e-4){ printf("ERROR: R_Z JEU is not the quadrature sum, %s bin %d\n", sysT[i], b); return; }
      TH1 *sm = (TH1*) fsm->Get(Form("h_sysRel_JEU_PbPbOverPP_%s_incl", sysT[i]));
      if(!sm){ printf("ERROR: smoothed R_Z JEU missing for %s\n", sysT[i]); return; }
      printf("    R_Z JEU %-12s", lab[i]);
      for(int b = 1; b <= sm->GetNbinsX(); b++){
        const double lo = sm->GetXaxis()->GetBinLowEdge(b), hi = sm->GetXaxis()->GetBinUpEdge(b), v = 100.*sm->GetBinContent(b);
        if(lo < 80. - 1e-6 || hi > ptHi + 1e-6) continue;
        TBox *bx = new TBox(lo, 0., hi, v); bx->SetFillColorAlpha(colBand, aBand); bx->SetLineWidth(0); bx->Draw();
        printf("  %4.1f/%4.1f", 100.*r->GetBinContent(b), v);
      }
      printf("\n");
      for(TH1D *h : {a, q, r}) h->Scale(100.);
      styleLineH(a, cAA, 1, 4); styleLineH(q, cPP, 7, 4); styleLineH(r, kBlack, 1, 5);
      for(TH1D *h : {a, q, r}) h->Draw("hist same");
      if(p == 0){ lH[0] = r; lH[1] = a; lH[2] = q; }
      g.text(p, 0, 0.08, Form("%s / pp", lab[i] + 5), 0.060);
      gPad->RedrawAxis();
    }
    // one legend per panel (none crosses a border), same text size in pixels
    auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c->GetWw(), pd->GetAbsHNDC()*c->GetWh()); };
    g.at(0, 0)->cd();
    TLegend *l0 = makeLegend(g.frameLeft(0) + 0.04, 0.64, 0.98, 0.79, padSize(g.at(0, 0), 26.));
    l0->AddEntry(lH[0], "R_{Z} (quadrature sum)", "l");
    l0->AddEntry(legBand, "assigned uncertainty", "f");
    l0->Draw();
    g.at(1, 0)->cd();
    TLegend *l1 = makeLegend(0.06, 0.64, 0.98, 0.79, padSize(g.at(1, 0), 26.));
    l1->AddEntry(lH[1], "PbPb alone", "l");
    l1->AddEntry(lH[2], "pp alone", "l");
    l1->Draw();
    g.titles(c, "Jet #it{p}_{T} (GeV)", "JEU (%)", 0.048, 0.020, 0.030, 0.048);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
    savePdfTight(c, Form("%s/JEUSys_RZ_PF.pdf", figDir));
  }

  // ---- 4. cross-check: the measured reco spectrum shifted analytically ---------------
  {
    TFile *fx = TFile::Open(fSysXC);
    TFile *fn = TFile::Open("../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root");
    if(!fx || fx->IsZombie() || !fn || fn->IsZombie()){ printf("cross-check file missing, figure 4 skipped\n"); return; }
    TCanvas *c = new TCanvas("cJEUxc", "", 2000, 900);
    GridPads g = makeGridPads(c, 5, 2, 0.06, 0.012, 0.11, 0.07);
    // top row: the spectra pp, 50-80 .. 0-10; bottom row: legend, then R_Z 50-80 .. 0-10 / pp
    const char *qT[10] = {"pp_incl", "C4_incl", "C3_incl", "C2_incl", "C1_incl", "", "PbPbOverPP_C4_incl", "PbPbOverPP_C3_incl", "PbPbOverPP_C2_incl", "PbPbOverPP_C1_incl"};
    const char *qL[10] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%", "", "50-80% / pp", "30-50% / pp", "10-30% / pp", "0-10% / pp"};
    TH1 *lN = nullptr, *lX = nullptr;
    for(int p = 0; p < 10; p++){
      const int ix = p % 5, iy = p / 5;
      g.at(ix, iy)->cd();
      const double yMax = iy == 1 ? 25. : 40.;
      TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, yMax); g.styleFrame(fr, ix, iy, 0.075);
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
      if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      if(p == 5){
        auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
        TLegend *lg = makeLegend(g.frameLeft(ix) + 0.05, 0.40, 0.98, 0.85, padSize(24.));
        lg->AddEntry(lN, "nominal: simulated", "l");
        lg->AddEntry((TObject*) nullptr, "reco, jet-by-jet shift", "");
        lg->AddEntry(lX, "cross-check: measured", "l");
        lg->AddEntry((TObject*) nullptr, "reco, analytic shift", "");
        lg->Draw();
        continue;
      }
      TH1D *hn = (TH1D*) ((TH1*) fn->Get(Form("h_sysRel_JEU_%s", qT[p])))->Clone(Form("xn%d", p)), *hx = (TH1D*) ((TH1*) fx->Get(Form("h_sysRel_JEU_%s", qT[p])))->Clone(Form("xx%d", p));
      hn->SetDirectory(nullptr); hx->SetDirectory(nullptr); hn->Scale(100.); hx->Scale(100.);
      styleLineH(hn, kBlack, 1, 4); styleLineH(hx, cUp, 7, 4);
      hn->Draw("hist same"); hx->Draw("hist same");
      if(p == 0){ lN = hn; lX = hx; }
      g.text(ix, iy, 0.10, qL[p], 0.072);
      gPad->RedrawAxis();
    }
    g.titles(c, "Jet #it{p}_{T} (GeV)", "JEU (%)", 0.045, 0.018, 0.025);
    g.cmsLabel(c, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV", 1.1);
    savePdfTight(c, Form("%s/JEUSys_dataShape_PF.pdf", figDir));
  }
}
