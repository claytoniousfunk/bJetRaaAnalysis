// CSVv2 tagging efficiencies of muon-tagged jets per flavor, working point, jet-pT window and system
// (2026-10-26, user: "show me the csvv2 efficiencies").
//   MC     eps_F = jets of flavor F passing the cut / all, ptRel 0-5 GeV, built exactly as the cut fits build
//          their templates: pp from the 2026-10-24 PYTHIA scan (fitPtRelCSVv2Cut_pp_PF.C: b = flavor creation +
//          g->bb at the natural share, c, light u+d+s+g, nominal-window axis smearing); PbPb from the
//          2026-10-26 PYTHIA+HYDJET DiJet + BJet + MuJet scans combined by effective entries, per class
//          (fitPtRelCSVv2Cut_PF_PbPb.C, included)
//   data   the b efficiency the fits IMPLY: eps_b(data) = eps_b(MC) x P_CSVv2 / P_nominal, i.e.
//          P_tag f_pass / P_nominal (P_CSVv2 from the fitPtRelCSVv2Cut_*.C outputs, P_nominal the chain's
//          ptRel purity). Meaningful only if the nominal purity is right; errors from the CSVv2 fit only.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/efficiency_allWPs.pdf
//   top: eps_b, MC (lines) and data-implied (markers); bottom: eps_c (solid) and eps_light (dashed), MC,
//   LOG y: the mistag rates span 1e-4 to 0.5 and are positive by construction.
// Usage, from src/plots/bPurity/:  root -l -b -q plotCSVv2Efficiency_PF.C
#include "fitPtRelCSVv2Cut_PF_PbPb.C"

void plotCSVv2Efficiency_PF(double fitMax = 5.0){
  using namespace pbc;
  setJetCollection("PFJets"); initPlotStyle();
  const int NWP = 4; const double cutV[NWP] = {0.54, 0.84, 0.90, 0.96}; const char *wpName[NWP] = {"loose", "medium", "shapes", "tight"};
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}; const int colCls[NCOL] = {-1, 3, 2, 1, 0};
  TFile *fDpp = TFile::Open(Form("%s/%s", repo, dataName)), *fMpp = TFile::Open(Form("%s/%s", repo, mcName)), *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  TFile *fPPres = TFile::Open(Form("%s/rootFiles/bPurityResults/ptRelCSVv2Cut_PF_pp_fit%g.root", repo, fitMax));
  TFile *fPPnom = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp.root", repo));
  if(!fDpp || !fMpp || !fDpb || !fS[0] || !fS[1] || !fS[2] || !fPPres || !fPPnom){ printf("ERROR: inputs\n"); return; }
  TFile *fPbRes[NWP];
  for(int p = 0; p < NWP; p++){ fPbRes[p] = TFile::Open(Form("%s/rootFiles/bPurityResults/ptRelCSVv2Cut_PF_PbPb_wp%s_fit%g.root", repo, TString::Format("%.2f", cutV[p]).ReplaceAll(".", "p").Data(), fitMax));
    if(!fPbRes[p]){ printf("ERROR: PbPb results for %.2f\n", cutV[p]); return; } }

  // eps[col][wp][flavor][window], data-implied b efficiency and its error
  double eps[NCOL][NWP][NF][NW] = {}, epsD[NCOL][NWP][NW] = {}, epsDe[NCOL][NWP][NW] = {};
  for(int p = 0; p < NWP; p++){
    setCats(Form("cut%.2f", cutV[p]));
    if(!buildWindows(fDpp, fMpp)) return;
    for(int w = 0; w < NW; w++) for(int F = 0; F < NF; F++) eps[0][p][F][w] = W[w].t[F].eps[1];
    for(int col = 1; col < NCOL; col++) for(int w = 0; w < NW; w++){
      Win X; double ne = 0.; if(!buildCls(fDpb, colCls[col], w, X, ne)) return;
      for(int F = 0; F < NF; F++) eps[col][p][F][w] = X.t[F].eps[1];
    }
    // data-implied b efficiency
    for(int col = 0; col < NCOL; col++){
      TH1 *pc = col == 0 ? (TH1*) fPPres->Get(Form("h_purCorr_%s", wpName[p])) : (TH1*) fPbRes[p]->Get(Form("h_purCorr_%s", cTag[colCls[col]]));
      TH1 *pn = col == 0 ? (TH1*) fPPnom->Get("h_bPurity_nominal") : (TH1*) fPbRes[p]->Get(Form("h_purNominal_%s", cTag[colCls[col]]));
      if(!pc || !pn){ printf("ERROR: purity histograms (%s, %.2f)\n", colName[col], cutV[p]); return; }
      for(int w = 0; w < NW; w++){
        const double x = 0.5*(wLo[w] + wHi[w]), vn = pn->GetBinContent(pn->FindBin(x));
        epsD[col][p][w] = vn > 0. ? eps[col][p][0][w]*pc->GetBinContent(pc->FindBin(x))/vn : 0.;
        epsDe[col][p][w] = vn > 0. ? eps[col][p][0][w]*pc->GetBinError(pc->FindBin(x))/vn : 0.;
      }
    }
  }
  const char *flN[NF] = {"b", "c", "light"};
  printf("\nCSVv2 efficiencies of muon-tagged jets (ptRel 0-5 GeV), windows 80-100 100-120 120-150 150-200 200-300 GeV\n");
  for(int col = 0; col < NCOL; col++){
    printf("  %s\n", colName[col]);
    for(int p = 0; p < NWP; p++){
      printf("   >%.2f", cutV[p]);
      for(int F = 0; F < NF; F++){ printf("  %s MC:", flN[F]); for(int w = 0; w < NW; w++) printf(F == 2 ? " %.4f" : " %.3f", eps[col][p][F][w]); }
      printf("  | b data-implied:"); for(int w = 0; w < NW; w++) printf(" %.2f", epsD[col][p][w]);
      printf("\n");
    }
  }

  TCanvas *cv = new TCanvas("cvE", "", 2300, 1100);
  const double lm = 0.06, rm = 0.01, bm = 0.22, tm = 0.08;
  GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
  const double inner = 1. - bm - tm, yS = bm + 0.50*inner;
  const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  const int markWP[NWP] = {markFilledSquare, markFilledDiamond, markFilledCircle, 34};
  TLegend *lg = nullptr;
  for(int col = 0; col < NCOL; col++){
    TPad *pt = g.at(col, 0), *pb = g.at(col, 1);
    const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
    pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
    pt->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., 1.05);   // the reported range g.styleFrame(fr, col, 0, 0.05);
    fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr->GetYaxis()->SetNdivisions(505);
    pb->cd(); pb->SetLogy();
    TH1F *fr2 = gPad->DrawFrame(80., 1e-4, 200., 0.9); g.styleFrame(fr2, col, 1, 0.05);
    fr2->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr2->GetXaxis()->SetLabelSize(0.06);
    for(int p = 0; p < NWP; p++){
      TH1D *hb = new TH1D(Form("eb%d_%d", col, p), "", NW, ptEdges + 3), *hd = new TH1D(Form("ed%d_%d", col, p), "", NW, ptEdges + 3);
      TH1D *hc = new TH1D(Form("ec%d_%d", col, p), "", NW, ptEdges + 3), *hl = new TH1D(Form("el%d_%d", col, p), "", NW, ptEdges + 3);
      for(TH1D *h : {hb, hd, hc, hl}) h->SetDirectory(nullptr);
      for(int w = 0; w < NW; w++){
        hb->SetBinContent(w + 1, eps[col][p][0][w]); hc->SetBinContent(w + 1, TMath::Max(eps[col][p][1][w], 1.1e-4)); hl->SetBinContent(w + 1, TMath::Max(eps[col][p][2][w], 1.1e-4));
        hd->SetBinContent(w + 1, epsD[col][p][w]); hd->SetBinError(w + 1, epsDe[col][p][w]);
      }
      pt->cd();
      styleLine(hb, hexWP[p], 4); hb->Draw("HIST SAME");
      styleH(hd, hexWP[p], markWP[p], 2.2); hd->SetLineWidth(3); hd->Draw("E1 X0 SAME");
      pb->cd();
      styleLine(hc, hexWP[p], 4); hc->Draw("HIST SAME");
      styleLine(hl, hexWP[p], 4); hl->SetLineStyle(7); hl->Draw("HIST SAME");
      if(col == 0 && p == 0){
        cv->cd(); lg = makeLegend(0.06, 0.005, 0.99, 0.10, 0.032); lg->SetNColumns(4);
      }
      if(col == 0){ TH1D *k = (TH1D*) hd->Clone(Form("lk%d", p)); k->SetDirectory(nullptr); lg->AddEntry(k, Form("CSVv2 > %.2f", cutV[p]), "lp"); }
    }
    pt->cd(); gPad->RedrawAxis(); g.text(col, 0, 0.09, colName[col], 0.075, 62);
    pb->cd(); gPad->RedrawAxis();
  }
  // line-style key, in black
  { TH1D *k1 = new TH1D("key1", "", 1, 0, 1), *k2 = new TH1D("key2", "", 1, 0, 1), *k3 = new TH1D("key3", "", 1, 0, 1), *k4 = new TH1D("key4", "", 1, 0, 1);
    styleLine(k1, hexData, 4); styleH(k2, hexData, markFilledCircle, 2.0); k2->SetLineWidth(3); styleLine(k3, hexData, 4); styleLine(k4, hexData, 4); k4->SetLineStyle(7);
    lg->AddEntry(k1, "b, MC (top)", "l"); lg->AddEntry(k2, "b, data-implied (top)", "pe"); lg->AddEntry(k3, "c, MC (bottom)", "l"); lg->AddEntry(k4, "light, MC (bottom)", "l"); }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.115, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b-tag efficiency"); a.DrawLatex(0.016, yS - 0.01, "mistag rate");
  g.cmsLabel(cv, "Internal", "5.02 TeV,  CSVv2,  muon-tagged jets", 1.2);
  const TString out = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/efficiency_allWPs.pdf", repo);
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
