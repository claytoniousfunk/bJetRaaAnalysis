// b PURITY WITH c / b FIXED in the high jet-pT windows, and its systematic (2026-11-10, user: step 5 of Olga's
// 2026-11-03 proposal -- "refit the high bins with c/b fixed to the extrapolated value; vary it within a range as a
// systematic, assuming c/b doesn't change much there").
//
// Inputs (run first, same g->bb mode): studyFittedCB_CSVv2_PF.C (fitted c / b, f_b, MC light fraction f_l, MC truth c / b)
// and studyExtrapolateCB_CSVv2_PF.C (c / b = K x shape, K from 80-150 GeV). In the tagged-jet fit with the light
// fraction pinned there is one parameter, so the refit with c / b fixed IS P_tag = (1 - f_l) / (1 + c / b): no free
// parameter is left and the last two windows' ptRel shape does not enter.
//   nominal c / b   = K x pp-MC (PYTHIA) truth shape for every system (2026-11-10, user; own-MC shape until then)
//                     (stat: K and MC statistics, from step 4)
//   range (syst.)   = largest of |own-MC shape - nominal|, |pp-data shape - nominal| (PbPb only) and |FLAT - nominal|,
//                     FLAT = c / b held at its 120-150 GeV value (no pT evolution: "c/b doesn't change much there")
//   delta_cb        = stat (+) range;  cbFix systematic = max |P_tag(c/b +- delta_cb) / P_tag(c/b) - 1|
// Windows 150-200 and 200-300 GeV only; below 150 GeV the free fit is kept.
//
// PURITY FILES (relative g->bb mode "" only, the chain's nominal; 3rd argument true): copies of the nominal
//   rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2<wp>.root and bPuritySys_PFJets_PbPb_csvV2<wp>.root (wp = loose 0.54,
//   medium 0.84, ...) to ..._csvV2<wp>CbFix.root (chain: BJET_PURITY_VARIANT=csvV2_<wp>CbFix) with, in 150-200, 200-300 and the 300-500
//   buffer (= the 200-300 factor): purity x P_tag(fixed) / P_tag(free) (f_pass and eps_b unchanged), stat error from
//   delta_stat; every fit-derived source (bGS, cMult, fitRangeHigh, tplStat, JEU, JER, fakeMuJet and the signed
//   h_varRel_*) set to its 120-150 GeV value -- the fixed purity inherits the fit through K, which comes from 80-150 GeV;
//   new source h_sysRel_cbFix, uncorrelated (added to h_sysRel_uncorr), totals rebuilt in quadrature.
//
// Figure figures/bPurity/PFJets_PbPb/csvV2/truthFractions/fixedCBPurity_wp<cut><gsTag>.pdf: tagged b purity vs jet pT,
// free fit and c / b fixed (bars stat, band cbFix range), pp and the four classes.
// Usage, from src/plots/bPurity/:
//   root -l -b -q 'studyFixedCBPurity_CSVv2_PF.C(0.54, "abs")'        (figure, printout)
//   root -l -b -q 'studyFixedCBPurity_CSVv2_PF.C(0.54, "", true)'     (relative g->bb, also the purity files)
#include "../../../headers/plotting/plotStyle.h"
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";

namespace fxp {
const int NWT = 7, NR = 5, W2 = 4;
const double wL[NWT] = {60., 70., 80., 100., 120., 150., 200.}, wH[NWT] = {70., 80., 100., 120., 150., 200., 300.};
const char *rName[NR] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *rTag[NR] = {"pp", "C4", "C3", "C2", "C1"};
const char *srcs[] = {"bGS", "cMult", "fitRangeHigh", "tplStat", "JEU", "JER", "fakeMuJet"};
const char *vars[] = {"bGS_0", "bGS_1", "cMult_0", "cMult_1", "cMult_2", "cMult_3"};
}

// fitTag (2026-11-11, user: "fixed c/b extrapolation for high pT bins, but with the fixed light at low pT"): the fit variant, e.g.
// "_lightFixMC" or "_lightFixMC_bin0p2": reads fittedCB / extrapolatedCB_PF_<wp><fitTag>.root (studyFittedCB_CSVv2_PF.C with the same
// BJET_PTREL_* switches, studyExtrapolateCB_CSVv2_PF.C with this fitTag), starts from the variant's purity files
// bPuritySys_*_csvV2<wp><fitTag>.root and writes bPuritySys_*_csvV2<wp><fitTag>_cbFix.root (chain: BJET_PURITY_VARIANT=csvV2_<wp><fitTag>_cbFix).
// With the light-fixed fit the free P_tag of the ratio and the base purity come from the SAME fit (light at MC).
void studyFixedCBPurity_CSVv2_PF(double wp = 0.54, TString gsMode = "abs", bool writeFiles = false, TString fitTag = ""){
  using namespace fxp;
  initPlotStyle();
  const TString gsTag = TString(gsMode == "abs" ? "_gsAbs" : gsMode == "nat" ? "_gsNat" : "") + fitTag;
  const TString wpS = TString::Format("%.2f", wp), wpTag = TString("wp") + TString(wpS).ReplaceAll(".", "p");
  TFile *fF = TFile::Open(Form("%s/rootFiles/bPurityResults/fittedCB_PF_%s%s.root", repo, wpTag.Data(), gsTag.Data()));
  TFile *fX = TFile::Open(Form("%s/rootFiles/bPurityResults/extrapolatedCB_PF_%s%s.root", repo, wpTag.Data(), gsTag.Data()));
  if(!fF || fF->IsZombie() || !fX || fX->IsZombie()){ printf("ERROR: run studyFittedCB_CSVv2_PF.C and studyExtrapolateCB_CSVv2_PF.C (%.2f, \"%s\") first\n", wp, gsMode.Data()); return; }
  auto get = [&](TFile *f, TString n){ TH1 *h = (TH1*) f->Get(n); if(!h) printf("ERROR: %s missing\n", n.Data()); return h; };
  double Pfree[NR][NWT], ePfree[NR][NWT], P[NR][NWT], eP[NR][NWT], sysR[NR][NWT], cb0[NR][NWT], dSt[NR][NWT], dRg[NR][NWT], ratio[NR][NWT], kAll[NR][NWT] = {};
  bool haveK = true;   // h_kAll (f_pass / eps_b) in the fittedCB file: the purity is SET to P_tag(fixed) x kAll instead of rescaled (2026-11-11)
  for(int r = 0; r < NR; r++){
    TH1 *fb = get(fF, Form("h_fbData_%s", rTag[r])), *fl = get(fF, Form("h_flMC_%s", rTag[r]));
    TH1 *xO = get(fX, Form("h_cbExtrap_ownMC_%s", rTag[r])), *xP = get(fX, Form("h_cbExtrap_ppMC_%s", rTag[r])), *xD = get(fX, Form("h_cbExtrap_ppData_%s", rTag[r]));
    if(!fb || !fl || !xO || !xP || !xD) return;
    TH1 *hk = (TH1*) fF->Get(Form("h_kAll_%s", rTag[r])); if(!hk) haveK = false; else for(int w = 0; w < NWT; w++) kAll[r][w] = hk->GetBinContent(w + 1);
    for(int w = 0; w < NWT; w++){
      Pfree[r][w] = fb->GetBinContent(w + 1); ePfree[r][w] = fb->GetBinError(w + 1);
      P[r][w] = Pfree[r][w]; eP[r][w] = ePfree[r][w]; sysR[r][w] = 0.; ratio[r][w] = 1.; cb0[r][w] = dSt[r][w] = dRg[r][w] = 0.;
      if(w <= W2) continue;
      const double f = 1. - fl->GetBinContent(w + 1);
      // central: K x pp-MC shape (2026-11-10, user); for pp it is the own MC
      const double c0 = xP->GetBinContent(w + 1), st = xP->GetBinError(w + 1), flat = xP->GetBinContent(W2 + 1);
      double rg = fabs(flat - c0);
      if(r > 0){ rg = TMath::Max(rg, fabs(xO->GetBinContent(w + 1) - c0)); rg = TMath::Max(rg, fabs(xD->GetBinContent(w + 1) - c0)); }
      const double d = sqrt(st*st + rg*rg);
      auto pt = [&](double cb){ return f/(1. + TMath::Max(0., cb)); };
      P[r][w] = pt(c0); eP[r][w] = f*st/pow(1. + c0, 2);
      sysR[r][w] = TMath::Max(fabs(pt(c0 + d)/P[r][w] - 1.), fabs(pt(c0 - d)/P[r][w] - 1.));
      cb0[r][w] = c0; dSt[r][w] = st; dRg[r][w] = rg; ratio[r][w] = Pfree[r][w] > 0. ? P[r][w]/Pfree[r][w] : 0.;
    }
  }
  printf("\nSTEP 5, CSVv2 > %s, b template g->bb %s: c / b fixed in 150-200, 200-300 GeV\n", wpS.Data(), gsMode == "abs" ? "natural + 0.175" : gsMode == "nat" ? "natural" : "natural x 1.175");
  printf("  system  window   | c/b fixed +- stat [range] | P_tag free       | P_tag fixed +- stat  cbFix sys | fixed / free\n");
  for(int r = 0; r < NR; r++) for(int w = W2 + 1; w < NWT; w++)
    printf("  %-7s %3.0f-%3.0f | %.3f +- %.3f [%.3f]     | %.3f +- %.3f    | %.3f +- %.3f   %5.1f%%    | %.3f\n", rName[r], wL[w], wH[w], cb0[r][w], dSt[r][w], dRg[r][w],
           Pfree[r][w], ePfree[r][w], P[r][w], eP[r][w], 100.*sysR[r][w], ratio[r][w]);

  // ---- purity files (relative g->bb mode only: the chain's nominal files are built with it)
  if(writeFiles){
    if(gsMode != ""){ printf("NOT writing purity files: the chain's nominal purity files use the relative g->bb share; run with gsMode \"\"\n"); }
    else {
      const TString wpName = fabs(wp - 0.54) < 1e-3 ? "loose" : fabs(wp - 0.84) < 1e-3 ? "medium" : fabs(wp - 0.90) < 1e-3 ? "shapes" : "tight";
      for(int sys = 0; sys < 2; sys++){
        const TString in = sys == 0 ? Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2%s%s.root", repo, wpName.Data(), fitTag.Data()) : Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2%s%s.root", repo, wpName.Data(), fitTag.Data());
        TString out = in; out.ReplaceAll(".root", fitTag == "" ? "CbFix.root" : "_cbFix.root");
        TFile *fi = TFile::Open(in); if(!fi || fi->IsZombie()){ printf("ERROR: %s\n", in.Data()); return; }
        TFile *fo = TFile::Open(out, "RECREATE");
        TIter nx(fi->GetListOfKeys()); TKey *k;
        std::map<TString, TH1*> H;
        while((k = (TKey*) nx())){ TObject *o = k->ReadObj(); if(o->InheritsFrom(TH1::Class())){ TH1 *h = (TH1*) o->Clone(); h->SetDirectory(nullptr); H[h->GetName()] = h; } }
        const int r0 = sys == 0 ? 0 : 1, r1 = sys == 0 ? 1 : NR;
        for(int r = r0; r < r1; r++){
          const TString sfx = sys == 0 ? TString("") : TString("_") + rTag[r];
          TH1 *nom = H["h_bPurity_nominal" + sfx];
          if(!nom){ printf("ERROR: h_bPurity_nominal%s\n", sfx.Data()); return; }
          const int bEdge = nom->FindBin(135.);   // 120-150 GeV
          TH1 *cb = (TH1*) H["h_sysRel_total" + sfx]->Clone("h_sysRel_cbFix" + sfx); cb->Reset(); cb->SetTitle("c/b fixed in 150-300 GeV: range of the extrapolation"); H[cb->GetName()] = cb;
          for(int b = 1; b <= nom->GetNbinsX(); b++){
            const double lo = nom->GetBinLowEdge(b);
            if(lo < 150. - 1e-6) continue;
            const int w = lo < 200. - 1e-6 ? 5 : 6;   // 150-200; 200-300 and the 300-500 buffer
            // with kAll: set, so a free fit at P_tag = 0 (0.2 GeV bins, 0-10% 200-300 GeV) cannot zero the result; without (the
            // 2026-11-10 CbFix files): the old rescaling, which equals it whenever the base purity is that fit's P_tag x kAll
            nom->SetBinContent(b, haveK && fitTag != "" ? P[r][w]*kAll[r][w] : nom->GetBinContent(b)*ratio[r][w]);
            nom->SetBinError(b, nom->GetBinContent(b)*(P[r][w] > 0. ? eP[r][w]/P[r][w] : 0.));
            for(const char *s : srcs){ TH1 *h = H[TString("h_sysRel_") + s + sfx]; if(h) h->SetBinContent(b, h->GetBinContent(bEdge)); }
            for(const char *s : vars){ TH1 *h = H[TString("h_varRel_") + s + sfx]; if(h) h->SetBinContent(b, h->GetBinContent(bEdge)); }
            cb->SetBinContent(b, sysR[r][w]);
            double t2 = 0.; for(const char *s : srcs){ TH1 *h = H[TString("h_sysRel_") + s + sfx]; if(h) t2 += pow(h->GetBinContent(b), 2); }
            t2 += pow(sysR[r][w], 2);
            H["h_sysRel_total" + sfx]->SetBinContent(b, sqrt(t2));
            double u2 = 0.; for(const char *s : srcs){ if(TString(s) == "bGS" || TString(s) == "cMult") continue; TH1 *h = H[TString("h_sysRel_") + s + sfx]; if(h) u2 += pow(h->GetBinContent(b), 2); }
            u2 += pow(sysR[r][w], 2);
            H["h_sysRel_uncorr" + sfx]->SetBinContent(b, sqrt(u2));
          }
          // absolute totals follow the new purity and relative totals
          TH1 *ab = H["h_sysAbs_total" + sfx], *pa = H["h_bPurity_sysAbs" + sfx], *tr = H["h_sysRel_total" + sfx];
          for(int b = 1; b <= nom->GetNbinsX(); b++){ if(nom->GetBinLowEdge(b) < 150. - 1e-6) continue;
            ab->SetBinContent(b, tr->GetBinContent(b)*nom->GetBinContent(b)); pa->SetBinContent(b, nom->GetBinContent(b)); pa->SetBinError(b, ab->GetBinContent(b)); }
        }
        fo->cd(); for(auto &kv : H) kv.second->Write(kv.first);
        TNamed *oi = (TNamed*) fi->Get("info");
        TNamed info("info", Form("%s || STEP 5 (studyFixedCBPurity_CSVv2_PF.C, 2026-11-10): 150-300 GeV and the 300-500 buffer with c/b FIXED to the 80-150 GeV extrapolation (K x pp-MC shape): purity x P_tag(fixed)/P_tag(free), fit-derived sources at their 120-150 GeV values, new uncorrelated source cbFix (stat (+) range of own-MC / pp-data / flat shapes); c/b = K x pp-MC shape.", oi ? oi->GetTitle() : ""));
        info.Write(); fo->Close(); fi->Close();
        printf("wrote %s\n", out.Data());
      }
    }
  }

  // ---- figure: tagged b purity, free vs fixed
  const double lm = 0.075, rm = 0.015, bm = 0.17, tm = 0.14, T = 0.045;
  const double iw = (1. - lm - rm)/NR;
  TCanvas *cv = new TCanvas("cvFXP", "", 2600, 900);
  const int colD = TColor::GetColor(okabeHex[5]), colO = TColor::GetColor(okabeHex[1]);
  TLegend *lg = nullptr;
  for(int r = 0; r < NR; r++){
    const double x1 = r == 0 ? 0. : lm + r*iw, x2 = r == NR - 1 ? 1. : lm + (r + 1)*iw, pw = x2 - x1, sz = T;
    cv->cd(); TPad *p = new TPad(Form("pf_%d", r), "", x1, 0., x2, 1.); p->Draw(); p->cd();
    p->SetLeftMargin(r == 0 ? lm/pw : 0.); p->SetRightMargin(r == NR - 1 ? rm/pw : 0.); p->SetTopMargin(tm); p->SetBottomMargin(bm); p->SetTicks(1, 1);
    TH1F *fr = gPad->DrawFrame(50., 0., 310., 1.05);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); }
    fr->GetYaxis()->SetLabelSize(r == 0 ? 0.85*sz : 0.); fr->GetXaxis()->SetLabelSize(0.85*sz); fr->GetXaxis()->SetLabelOffset(0.012);
    fr->GetYaxis()->SetNdivisions(505); fr->GetXaxis()->SetNdivisions(503);
    if(r != NR - 1) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);
    fr->GetXaxis()->SetTickLength(16./((1. - tm - bm)*cv->GetWh())); fr->GetYaxis()->SetTickLength(16./(pw*cv->GetWw()));
    TBox *bx = new TBox(150., 0., 300., 1.05); bx->SetFillColorAlpha(kGray, 0.35); bx->SetLineWidth(0); bx->Draw();
    TGraphErrors *gD = new TGraphErrors(), *gF = new TGraphErrors(), *gS = new TGraphErrors();
    for(int w = 0; w < NWT; w++){ const double xc = 0.5*(wL[w] + wH[w]), xe = 0.5*(wH[w] - wL[w]);
      gD->SetPoint(w, xc, Pfree[r][w]); gD->SetPointError(w, xe, ePfree[r][w]);
      if(w > W2){ const int n = gF->GetN(); gF->SetPoint(n, xc, P[r][w]); gF->SetPointError(n, xe, eP[r][w]); gS->SetPoint(n, xc, P[r][w]); gS->SetPointError(n, xe, sysR[r][w]*P[r][w]); } }
    gS->SetFillColorAlpha(colO, 0.35); gS->SetLineWidth(0); gS->Draw("2 SAME");
    gD->SetMarkerStyle(20); gD->SetMarkerSize(3.4); gD->SetMarkerColor(colD); gD->SetLineColor(colD); gD->SetLineWidth(3); gD->Draw("P SAME");
    gF->SetMarkerStyle(21); gF->SetMarkerSize(3.0); gF->SetMarkerColor(colO); gF->SetLineColor(colO); gF->SetLineWidth(3); gF->Draw("P SAME");
    if(r == 0){ lg = new TLegend(0.25, 1. - 0.85*tm, 0.99, 1. - 0.15*tm); lg->SetNColumns(3); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.85*T);
      lg->AddEntry(gD, "free fit", "pe"); lg->AddEntry(gF, "c / b fixed", "pe"); lg->AddEntry(gS, "c / b range (syst.)", "f"); }
    gPad->RedrawAxis();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.85*sz); la.SetTextAlign(13); la.DrawLatex((r == 0 ? lm/pw : 0.) + 0.05, 1. - tm - 0.04, rName[r]);
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.85*T); a.SetTextAngle(90); a.SetTextAlign(22);
  a.DrawLatex(0.018, bm + 0.5*(1. - tm - bm), "tagged b purity");
  a.SetTextAngle(0); a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.02, "jet #it{p}_{T} (GeV)");
  a.SetTextAlign(11); a.SetTextFont(61); a.SetTextSize(T); a.DrawLatex(0.005, 1. - 0.45*tm, "CMS");
  a.SetTextFont(52); a.SetTextSize(0.85*T); a.DrawLatex(0.005, 1. - 0.85*tm, "Internal");
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/truthFractions/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + "fixedCBPurity_" + wpTag + gsTag + ".pdf");
  printf("figure %sfixedCBPurity_%s%s.pdf\n", outDir.Data(), wpTag.Data(), gsTag.Data());
}
