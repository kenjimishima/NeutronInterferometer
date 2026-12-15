#include <iostream>
#include <fstream>

#include <TROOT.h>
#include <TSystem.h>
#include <TFile.h>
#include <TString.h>
#include <TMath.h>
#include <TTree.h>
#include <TH1.h>
#include <TF1.h>
#include <TLatex.h>
#include <TCanvas.h>
#include <TStyle.h>


Double_t BM_efficiency = 2.63e-4; // [efficiency at 1nm] BM_B
//Double_t BM_efficiency = 7.7e-6; // [efficiency at 1nm] BM_A (BM_AB_Ratio.C+)

void GetFluxByBeamMonitor(char* RootFileName=(char*)"20210406140751_list.root", Double_t distance = 16.4){

  gStyle->SetOptStat(1001111);
  gStyle->SetOptFit(1111);

  cout << "Processing BeamMonitor("<<RootFileName<<")"<<endl;

  TCanvas *c1 = new TCanvas("c1","",1000,800);
  c1->Divide(1,2);
  TFile *file = TFile::Open(RootFileName);
  TTree *Six = (TTree *)file->Get("Six");
  Six->SetAlias("tof_overlap", "tof+40e3*(tof<8e3)");
  TCut CutT0 = "!(tof>=5&&tof<10)";
  TCut CutBM = "ch==4 && e>150";
  Int_t nbin = 120;
  Double_t begin = 0., end = 1.2;

  c1->cd(1);
  TH1D *hraw = new TH1D("hraw","Raw data;WaveLength [nm]; Count/0.01nm/sec [nm]",nbin,begin,end);
  //  Int_t num = Six->Draw(Form("tof*395.6*1e-6/%f>>hraw",distance),"ch==4 && e>150","eh"); //Nikiglass
  Int_t num = Six->Draw(Form("tof_overlap*395.6*1e-6/%f>>hraw",distance),CutBM && CutT0,"eh"); //Nikiglass
  hraw->Sumw2();
  Int_t kp = Six->GetMaximum("kp");
  hraw->Scale(25./(Double_t)kp);
  TF1 *feff= new TF1("feff",Form("1-exp(-%f*x)",BM_efficiency),begin,end);
  TH1D *hcorr = (TH1D*)hraw->Clone("hcorr");
  hcorr->Divide(feff,1);
  hcorr-> SetTitle("Efficiency Corrected");
  hcorr -> GetYaxis() -> SetTitle("Flux [n/0.01nm/s@MeasuredBeamPower]");
  c1->cd(2);
  hcorr->Draw("eh");

  TLatex *teff = new TLatex(0.4, 40e3,
			    Form("#splitline{%s}{BeamMonitor Efficiency = %2.2e}",
				 gSystem->BaseName(RootFileName),BM_efficiency));
  teff->Draw();

  Double_t sumflux=0.;
  Double_t sumerr=0.;
  sumflux = hcorr->IntegralAndError(0,nbin,sumerr);
  cout <<"beamFlux = " <<sumflux<<" +- "<<sumerr<<endl;

  TFile filewrite("hist.root","recreate");
  hraw->Write();
  hcorr->Write();
  filewrite.Close();


  c1->SaveAs(Form("%s.png",gSystem->BaseName(RootFileName)));
  c1->SaveAs(Form("%s.root",gSystem->BaseName(RootFileName)));


  return;
}
