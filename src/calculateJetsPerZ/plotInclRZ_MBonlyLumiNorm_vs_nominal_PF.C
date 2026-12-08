#include "/home/clayton/Analysis/code/bJetRaaAnalysis/src/calculateJetsPerZ/inclusiveJetsPerZSys_PF.C"
#include "/home/clayton/Analysis/code/bJetRaaAnalysis/headers/plotting/plotStyle.h"
#include "TGraphAsymmErrors.h"
// Inclusive R_Z, |eta| < 1.6: nominal (prescale-stitched) vs PbPb MinBias only, normalized by luminosity
// (N_MB = lumi x class width, i.e. the event-count k_MB x kf), not by the Jet100-bit event count.
// args (2026-11-19): fileTag of the nominal results file (points and systematic band), outSfx appended to the figure name
void plotInclRZ_MBonlyLumiNorm_vs_nominal_PF(TString fileTag = "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch", TString outSfx = ""){
  modeMB = true; nomFloor = 60.; centMode = ""; trigAA = "plain"; prescaleK80 = true; evtCountStitch = true;
  if(!loadInputs()) return;
  Opts o; int nIt[5]={2,6,5,3,2}; /* the chain's inclusive N_opt since the unsmeared-JER scheme (2026-11-19; was 2 / 8 / 6 / 4 / 2) */ double nz[5]; TH1D*U[5],*UM[5];
  for(int s=0;s<5;s++){ nz[s]=NZ(s,o); U[s]=unfold(resp[s],stitch(s,o,Form("M%d",s)),nIt[s],60.,Form("U%d",s)); if(s>0){ mbOnly=true; UM[s]=unfold(resp[s],stitch(s,o,Form("MM%d",s)),nIt[s],60.,Form("UM%d",s)); mbOnly=false; } }
  const double kf[5]={0,0.98451,1.03118,1.06611,0.98635};   // lumi / Jet100-count k_MB (2026-11-18)
  const int NF=8; const double F[NF+1]={80,90,100,110,130,150,180,200,240};
  TFile*fi=TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr"+fileTag+".root");
  auto IE=[&](TH1*h,double a,double b,double&e){ return h->IntegralAndError(h->FindBin(a+1e-3),h->FindBin(b-1e-3),e); };
  initPlotStyle(); gStyle->SetOptStat(0); const char*lab[5]={"","0-10%","10-30%","30-50%","50-80%"};
  TCanvas*c=new TCanvas("c","",1800,760); const double L=0.08,R=0.01,T=0.08,B=0.13,sp=0.36; double w=(1-L-R)/4;
  for(int p=0;p<4;p++){ int s=4-p; double x1=p==0?0:L+p*w,x2=L+(p+1)*w+(p==3?R:0),yS=B+(1-T-B)*sp;
    TH1D*hn=(TH1D*)fi->Get(Form("h_nom_PbPbOverPP_C%d_incl",s)),*hst=(TH1D*)fi->Get(Form("h_statRel_PbPbOverPP_C%d_incl",s)),*hsy=(TH1D*)fi->Get(Form("h_sysRel_total_PbPbOverPP_C%d_incl",s));
    TH1D*h0=new TH1D(Form("h0%d",s),"",NF,F),*h1=new TH1D(Form("h1%d",s),"",NF,F),*r=new TH1D(Form("r%d",s),"",NF,F); TGraphAsymmErrors*gs=new TGraphAsymmErrors();
    printf("%s\n  bin      nominal [mine]   (stat, syst)    MB lumi        MB/nominal\n",sysLabel[s]);
    for(int i=0;i<NF;i++){ int b=hn->FindBin(0.5*(F[i]+F[i+1])); double v=hn->GetBinContent(b),st=hst?hst->GetBinContent(b):0,sy=hsy?hsy->GetBinContent(b):0;
      double ea,em,ep,a=IE(U[s],F[i],F[i+1],ea),m=IE(UM[s],F[i],F[i+1],em),pp=IE(U[0],F[i],F[i+1],ep);
      double mine=(a/nz[s])/(pp/nz[0]), f=kf[s]*m/a, ef=em/m;
      h0->SetBinContent(i+1,v); h0->SetBinError(i+1,v*st); h1->SetBinContent(i+1,v*f); h1->SetBinError(i+1,v*f*ef); r->SetBinContent(i+1,f); r->SetBinError(i+1,f*ef);
      gs->SetPoint(i,0.5*(F[i]+F[i+1]),v); gs->SetPointError(i,0.5*(F[i+1]-F[i]),0.5*(F[i+1]-F[i]),v*sy,v*sy);
      printf("  %3.0f-%3.0f   %.3f [%.3f]  (%.1f%%, %.1f%%)   %.3f +- %.3f   %.3f +- %.3f\n",F[i],F[i+1],v,mine,100*st,100*sy,v*f,v*f*ef,f,f*ef); }
    c->cd(); TPad*t=new TPad(Form("t%d",p),"",x1,yS,x2,1); t->SetLeftMargin(p==0?L/(x2-x1):0); t->SetRightMargin(p==3?R/(x2-x1):0); t->SetTopMargin(T/(1-yS)); t->SetBottomMargin(0); t->SetTicks(1,1); t->Draw();
    c->cd(); TPad*bp=new TPad(Form("b%d",p),"",x1,0,x2,yS); bp->SetLeftMargin(p==0?L/(x2-x1):0); bp->SetRightMargin(p==3?R/(x2-x1):0); bp->SetTopMargin(0); bp->SetBottomMargin(B/yS); bp->SetTicks(1,1); bp->Draw();
    styleH(h0,"#0072B2",markOpenCircle,1.8); styleH(h1,"#D55E00",markFilledSquare,1.7); h0->SetLineWidth(2); h1->SetLineWidth(2); gs->SetFillColorAlpha(TColor::GetColor("#0072B2"),0.22); gs->SetLineColor(0);
    t->cd(); TH1F*fr=t->DrawFrame(80,0.001,239.9,1.25); fr->GetYaxis()->SetTitle("R_{Z} (inclusive jets)"); fr->GetYaxis()->SetTitleSize(0.075); fr->GetYaxis()->SetLabelSize(0.065); fr->GetYaxis()->SetTitleOffset(0.95); fr->GetXaxis()->SetNdivisions(505);
    TLine*l1=new TLine(80,1,240,1); l1->SetLineStyle(2); l1->SetLineColor(kGray+2); l1->Draw(); gs->Draw("2 same"); h0->Draw("E1 X0 same"); h1->Draw("E1 X0 same");
    TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.075); tx.DrawLatex(p==0?0.30:0.08,0.78,Form("PbPb %s",lab[s]));
    if(p==0){ TLegend*lg=makeLegend(0.30,0.04,0.97,0.30,0.06); lg->AddEntry(h0,"nominal (stitched)","lp"); lg->AddEntry(gs,"nominal syst.","f"); lg->AddEntry(h1,"MinBias only, lumi norm.","lp"); lg->Draw(); }
    bp->cd(); TH1F*fq=bp->DrawFrame(80,0.72,239.9,1.38); fq->GetXaxis()->SetTitle("jet p_{T} (GeV)"); fq->GetYaxis()->SetTitle("MB only / nominal"); fq->GetYaxis()->CenterTitle(); fq->GetXaxis()->SetNdivisions(505); fq->GetXaxis()->SetTitleSize(0.12); fq->GetXaxis()->SetLabelSize(0.105); fq->GetYaxis()->SetTitleSize(0.095); fq->GetYaxis()->SetLabelSize(0.105); fq->GetYaxis()->SetTitleOffset(0.9); fq->GetYaxis()->SetNdivisions(505); fq->GetXaxis()->SetTitleOffset(0.95);
    TLine*l2=new TLine(80,1,240,1); l2->SetLineStyle(2); l2->SetLineColor(kGray+2); l2->Draw(); styleH(r,"#000000",markFilledCircle,1.5); r->Draw("E1 X0 same"); }
  c->cd(); TLatex t; t.SetNDC(); t.SetTextFont(62); t.SetTextSize(0.05); t.DrawLatex(L,0.945,"CMS"); t.SetTextFont(52); t.SetTextSize(0.042); t.DrawLatex(L+0.045,0.945,"Internal"); t.SetTextFont(42); t.SetTextAlign(31); t.DrawLatex(1-R,0.945,"PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)");
  c->SaveAs("/home/clayton/Analysis/code/bJetRaaAnalysis/figures/JetsPerZ/etaCut/inclRZ_MBonly_lumiNorm_vs_nominal"+outSfx+".pdf");
}
