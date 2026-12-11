// Event-weight check figures: data vs simulation before and after the vz weight
// (pp, PbPb 0-80%) and the centrality (hiBin) weight (PbPb), for muon-triggered
// events with a muon-tagged jet. Unit-area shapes, data / simulation below.
// Remake of plot_and_reweight_{vz,hiBin}.C (which read the sibling repo).
//
// The simulation is histogrammed once; the other curve is obtained offline from
// the scan's own weight polynomial, which depends only on the plotted variable:
//   vz:    the template scans apply it      -> before = after / w(vz)
//   hiBin: the P+H template scan does NOT   -> after  = before * w(hiBin)
//
// Data: the PbPb scan without the per-muon trigger weight. The pp data file is
// the sibling repo's 2026-01-12 scan (read only), because every current pp scan
// has the trigger weight, and the event-level histograms of those are corrupted
// (w_trig left at the value of the last, possibly untagged, jet).

#include "../../../headers/plotting/plotStyle.h"

namespace wPP {
#include "../../../headers/fitParameters/vzFitParams_PYTHIA.h"
}
namespace wPH {
#include "../../../headers/fitParameters/vzFitParams_PYTHIAHYDJET.h"
}
namespace wCent {
#include "../../../headers/fitParameters/hiBinFitParams_PYTHIAHYDJET.h"
}

static double pol3(double x, double a, double b, double c, double d)
{ return a + b*x + c*x*x + d*x*x*x; }

static TH1D* getH(const TString &file, const char *name)
{
  TFile *f = TFile::Open(file);
  if(!f || f->IsZombie()){ printf("cannot open %s\n", file.Data()); exit(1); }
  TH1D *h = (TH1D*) f->Get(name);
  if(!h){ printf("no %s in %s\n", name, file.Data()); exit(1); }
  h = (TH1D*) h->Clone(Form("%s_%d", name, gRandom->Integer(1000000000)));
  h->SetDirectory(0);
  f->Close();
  return h;
}

// sum of the ultraFine slices C1..C16 = 0-80%
static TH1D* get0to80(const TString &file, const char *base)
{
  TH1D *sum = getH(file, Form("%s_C1", base));
  for(int i = 2; i <= 16; i++) sum->Add(getH(file, Form("%s_C%d", base, i)));
  return sum;
}

static TH1D* shape(TH1D *h, const std::vector<double> &e, const char *name)
{
  TH1D *r = (TH1D*) h->Rebin(e.size()-1, name, e.data());
  r->SetDirectory(0);
  r->Scale(1.0 / r->Integral(1, r->GetNbinsX()));
  r->Scale(1.0, "width");
  return r;
}

static void drawOne(TH1D *data, TH1D *before, TH1D *after, const char *xTitle,
                    const char *yTitle, const char *header, const char *dataLab,
                    const char *mcLab, const char *weightLab,
                    double yMax, double rLo, double rHi, bool logRatioHeadroom,
                    const char *out)
{
  TCanvas *c = new TCanvas(out, "", 600, 650);
  TPad *top = new TPad("top", "", 0, 0.34, 1, 1);
  TPad *bot = new TPad("bot", "", 0, 0, 1, 0.34);
  for(TPad *p : {top, bot}){ p->SetLeftMargin(0.17); p->SetRightMargin(0.04); p->SetTicks(1,1); }
  top->SetBottomMargin(0.015); top->SetTopMargin(0.085);
  bot->SetTopMargin(0.02);     bot->SetBottomMargin(0.30);
  top->Draw(); bot->Draw();

  styleH(data,   hexData,      markOpenSquare,   1.5);
  styleH(before, hexMC,        markFilledCircle, 1.3);
  styleH(after,  hexCorrected, markFilledDiamond,1.9);

  top->cd();
  TH1D *fr = (TH1D*) data->Clone(Form("fr_%s", data->GetName()));
  fr->Reset();
  fr->SetTitle("");
  fr->GetYaxis()->SetRangeUser(0.0, yMax);
  fr->GetYaxis()->SetTitle(yTitle);
  fr->GetYaxis()->SetTitleSize(0.07); fr->GetYaxis()->SetTitleOffset(1.15);
  fr->GetYaxis()->SetLabelSize(0.057);
  fr->GetXaxis()->SetLabelSize(0);
  fr->Draw("AXIS");
  before->Draw("E1 SAME");
  after->Draw("E1 SAME");
  data->Draw("E1 SAME");

  TLegend *l = makeLegend(0.21, 0.66, 0.96, 0.87, 0.058);
  l->AddEntry(data,   dataLab, "p");
  l->AddEntry(before, mcLab, "p");
  l->AddEntry(after,  Form("%s, %s", mcLab, weightLab), "p");
  l->Draw();

  TLatex t; t.SetNDC(); t.SetTextFont(42);
  t.SetTextSize(0.062);
  t.DrawLatex(0.17, 0.93, "#bf{CMS} #it{Internal}");
  t.SetTextAlign(31); t.SetTextSize(0.052);
  t.DrawLatex(0.96, 0.93, header);

  bot->cd();
  TH1D *rb = (TH1D*) data->Clone(Form("rb_%s", data->GetName()));
  TH1D *ra = (TH1D*) data->Clone(Form("ra_%s", data->GetName()));
  rb->Divide(before); ra->Divide(after);
  styleH(rb, hexMC,        markFilledCircle, 1.3);
  styleH(ra, hexCorrected, markFilledDiamond,1.9);
  rb->SetTitle("");
  rb->GetYaxis()->SetRangeUser(rLo, rHi);
  rb->GetYaxis()->SetTitle("Data / sim.");
  rb->GetYaxis()->SetTitleSize(0.12); rb->GetYaxis()->SetTitleOffset(0.65);
  rb->GetYaxis()->SetLabelSize(0.11); rb->GetYaxis()->SetNdivisions(505);
  rb->GetXaxis()->SetTitle(xTitle);
  rb->GetXaxis()->SetTitleSize(0.135); rb->GetXaxis()->SetTitleOffset(0.98);
  rb->GetXaxis()->SetLabelSize(0.11);
  rb->Draw("E1");
  TLine *one = new TLine(rb->GetXaxis()->GetXmin(), 1, rb->GetXaxis()->GetXmax(), 1);
  one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();
  rb->Draw("E1 SAME");
  ra->Draw("E1 SAME");

  c->SaveAs(out);
  gSystem->Exec(Form("pdfcrop --margins 4 %s %s > /dev/null", out, out));
}

void plotReweighting_dataVsMC()
{
  initPlotStyle();
  TGaxis::SetMaxDigits(5);   // no x10^-3 header, it collides with the CMS label
  gStyle->SetPaperSize(20, 22);
  const TString S = "../../../rootFiles/scanningOuput/";
  const TString fDataPP = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15_tight_jetTrkMaxFilter_2026-1-12.root";
  const TString fDataAA = S + "PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
  const TString fPP = S + "PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-11-17.root";
  const TString fPH = S + "PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_DiJet_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-11-17_ultraFineCentBins.root";
  const TString dir = "../../../figures/reweighting/";
  gSystem->mkdir(dir, true);

  const std::vector<double> vzE = {-15,-10,-7,-5,-3,-1,1,3,5,7,10,15};
  std::vector<double> hbE; for(int i = 0; i <= 160; i += 10) hbE.push_back(i);

  // ---- vz
  for(int sys = 0; sys < 2; sys++){
    const bool pp = (sys == 0);
    TH1D *d  = pp ? getH(fDataPP, "h_vz_inclRecoMuonTag_triggerOn")
                  : get0to80(fDataAA, "h_vz_inclRecoMuonTag_triggerOn");
    TH1D *mA = pp ? getH(fPP, "h_vz_inclRecoMuonTag_triggerOn")
                  : get0to80(fPH, "h_vz_inclRecoMuonTag_triggerOn");
    TH1D *mB = (TH1D*) mA->Clone(Form("vzBefore%d", sys));
    for(int i = 1; i <= mB->GetNbinsX(); i++){
      const double x = mB->GetBinCenter(i);
      const double w = pp ? pol3(x, wPP::vzFitParam_mu12_0, wPP::vzFitParam_mu12_1, wPP::vzFitParam_mu12_2, wPP::vzFitParam_mu12_3)
                          : pol3(x, wPH::vzFitParam_mu12_0, wPH::vzFitParam_mu12_1, wPH::vzFitParam_mu12_2, wPH::vzFitParam_mu12_3);
      mB->SetBinContent(i, mA->GetBinContent(i) / w);
      mB->SetBinError(i, mA->GetBinError(i) / w);
    }
    drawOne(shape(d, vzE, Form("d%d",sys)), shape(mB, vzE, Form("b%d",sys)), shape(mA, vzE, Form("a%d",sys)),
            "v_{z} (cm)", "1/N dN/dv_{z} (cm^{-1})",
            pp ? "pp (5.02 TeV)" : "PbPb 0-80% (5.02 TeV)",
            pp ? "pp data" : "PbPb data",
            pp ? "PYTHIA" : "PYTHIA+HYDJET", "v_{z} weight",
            0.15, 0.6, 1.4, false,
            dir + (pp ? "vzReweight_pp.pdf" : "vzReweight_PbPb.pdf"));
  }

  // ---- hiBin
  TH1D *d  = getH(fDataAA, "h_hiBin_inclRecoMuonTag_triggerOn");
  TH1D *mB = getH(fPH, "h_hiBin_inclRecoMuonTag_triggerOn");
  TH1D *mA = (TH1D*) mB->Clone("hbAfter");
  for(int i = 1; i <= mA->GetNbinsX(); i++){
    const double x = mA->GetBinLowEdge(i);   // hiBin is an integer, filled at the low edge
    const double w = pol3(x, wCent::hiBinFitParam_mu12_0, wCent::hiBinFitParam_mu12_1,
                             wCent::hiBinFitParam_mu12_2, wCent::hiBinFitParam_mu12_3);
    mA->SetBinContent(i, mB->GetBinContent(i) * w);
    mA->SetBinError(i, mB->GetBinError(i) * fabs(w));
  }
  drawOne(shape(d, hbE, "dh"), shape(mB, hbE, "bh"), shape(mA, hbE, "ah"),
          "hiBin", "1/N dN/dhiBin", "PbPb (5.02 TeV)", "PbPb data",
          "PYTHIA+HYDJET", "centrality weight",
          0.037, 0.0, 3.9, false, dir + "hiBinReweight_PbPb.pdf");
}
