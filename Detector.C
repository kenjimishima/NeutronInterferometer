// root -l -b -q 'Detector.C()'
// root -l -b -q 'Detector.C(false,"output/detector_off")'
#include "include/Detector.h"
#include "include/DetectorPlots.h"
#include <TFile.h>
#include <TH2D.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace jamin {

inline void Branches(TTree &t,RayEntry &r) {
    t.Branch("sourceID",&r.sourceID);
    t.Branch("sourceX_mm",&r.sx);
    t.Branch("theta_rad",&r.theta);
    t.Branch("lambda_nm",&r.lambda);
    t.Branch("n_SiO2",&r.n);
    t.Branch("history",&r.history);
    t.Branch("port",&r.port);
    t.Branch("paired",&r.paired);
    t.Branch("opd_nm",&r.opd);
    t.Branch("miss",&r.arrival.miss);
    t.Branch("missed",&r.missed);
    t.Branch("missZ_mm",&r.missZ);
    t.Branch("pastEdge_mm",&r.edge);
    t.Branch("glass_mm",&r.glass);
    t.Branch("subcritical",&r.subcritical);
    t.Branch("tof_ms",&r.arrival.tofMs);
    t.Branch("detX_mm",&r.arrival.xMm);
    t.Branch("weight",&r.weight);
    t.Branch("rate_cps",&r.arrival.rate);
    t.Branch("geometric_cps",&r.arrival.geometric);
    t.Branch("x_mm",&r.x);
    t.Branch("z_mm",&r.z);
    t.Branch("inGlass",&r.inGlass);
}

inline void ProfileCSV(const Parameters &p,const Beam &beam,const std::string &dir) {
    std::ofstream out(dir+"/rays.csv");
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out << std::setprecision(14)
        << "lambda_nm,sourceID,sourceX_mm,theta_rad,history,port,paired,missed,missZ_mm,"
           "pastEdge_mm,glass_mm,detX_mm,tof_ms,weight,opd_nm\n";
    VisitRays(p,beam,p.plotLambdaNm,SilicaIndex(p,p.plotLambdaNm),1.,[&](const RayEntry &r){
        out<<r.lambda<<','<<r.sourceID<<','<<r.sx<<','<<r.theta<<','<<r.history<<','<<r.port
           <<','<<r.paired<<','<<r.missed<<','<<r.missZ<<','<<r.edge<<','<<r.glass<<','
           <<r.arrival.xMm<<','<<r.arrival.tofMs<<','<<r.weight<<','<<r.opd<<'\n';
    });
}

inline void RecordDetector(Geometry &geo,const Parameters &p,const std::string &dir) {
    if (!(p.wavelengths>1 && p.lambdaMinNm>0. && p.lambdaMaxNm>p.lambdaMinNm &&
          p.plotLambdaNm>0. && p.efficiency>=0. && p.efficiency<=1. && p.incidentPerSec>0. &&
          p.xBinMm>0. && p.xMaxMm>p.xMinMm))
        throw std::invalid_argument("Invalid detector parameters");
    TFile file((dir+"/detector.root").c_str(),"RECREATE");
    if (file.IsZombie()) throw std::runtime_error("Cannot create detector.root");
    geo.Write();
    TParameter<double>("yaw2_urad",p.yaw2Urad).Write();
    TParameter<double>("flight_m",p.flightLengthM).Write();
    TParameter<double>("silica_neV",p.silicaPotentialNeV).Write();
    TParameter<int>("refraction",int(p.refraction)).Write();
    TParameter<double>("incident_per_s",p.incidentPerSec).Write();
    TParameter<double>("efficiency",p.efficiency).Write();
    TParameter<double>("plot_lambda_nm",p.plotLambdaNm).Write();
    TParameter<double>("gap_um",p.gapUm).Write();
    TParameter<double>("detectorZ_mm",p.detectorZmm).Write();
    TParameter<int>("positions",p.positions).Write();
    TParameter<int>("angles",p.angles).Write();
    RayEntry row{};
    TTree t("arrivals","One row per detector ray and wavelength");
    Branches(t,row);
    const double dt=(p.lambdaMaxNm-p.lambdaMinNm)/(p.wavelengths-1);
    auto nominal=[&](double lambda) {return 1000.*p.flightLengthM/SpeedMS(lambda);};
    const double first=nominal(p.lambdaMinNm-.5*dt), last=nominal(p.lambdaMaxNm+.5*dt);
    double xmin=p.xMinMm, xmax=p.xMaxMm;
    std::vector<Arrival> events;
    std::array<double,5> rates{};
    double other=0.;
    int fallbacks=0;
    for (int i=0; i<p.wavelengths; ++i) {
        const double lambda=p.lambdaMinNm+i*dt;
        const double n=SilicaIndex(p,lambda);
        auto beam=TraceBeam(geo,p,n);
        const double scale=p.incidentPerSec*p.efficiency/(p.wavelengths*double(beam.sources.size()));
        VisitRays(p,beam,lambda,n,scale,[&](const RayEntry &r) {
            row=r;
            if (t.Fill()<0) throw std::runtime_error("Error writing detector tree");
            const auto &e=r.arrival;
            events.push_back(e);
            rates.at(e.miss)+=e.geometric;
            if (r.port=="-" && !e.miss) other+=e.geometric;
            if (r.subcritical) ++fallbacks;
            xmin=std::min(xmin,e.xMm-p.xBinMm);
            xmax=std::max(xmax,e.xMm+p.xBinMm);
        });
    }
    t.Write();
    // One time bin per wavelength cell. Extend in whole bins to contain all arrivals.
    const double binMs=(last-first)/p.wavelengths;
    double tmin=first,tmax=last;
    for (const auto &e : events) {
        while (e.tofMs<tmin) tmin-=binMs;
        while (e.tofMs>=tmax) tmax+=binMs;
    }
    const int nt=std::lround((tmax-tmin)/binMs);
    const int nx=std::ceil((xmax-xmin)/p.xBinMm);
    xmax=xmin+nx*p.xBinMm;
    const char *title=";TOF [ms];Detector X [mm];Rate [counts/s/bin]";
    TH2D all("hTOFX",title,nt,tmin,tmax,nx,xmin,xmax);
    TH2D geometric("hTOFX_geo",title,nt,tmin,tmax,nx,xmin,xmax);
    TH2D missed("hTOFX_miss",title,nt,tmin,tmax,nx,xmin,xmax);
    for (const auto &e : events) {
        all.Fill(e.tofMs,e.xMm,e.rate);
        geometric.Fill(e.tofMs,e.xMm,e.geometric);
        if (e.miss) missed.Fill(e.tofMs,e.xMm,e.geometric);
    }
    for (auto hist : {&all,&geometric,&missed}) {
        hist->SetStats(false); hist->SetContour(64); hist->SetOption("COLZ"); hist->Write();
    }
    std::cout<<std::setprecision(10)<<"Detector rays "<<events.size()<<", subcritical rays "<<fallbacks
             <<", geometric rate "<<geometric.Integral()<<", with interference "<<all.Integral()
             <<" counts/s\nVerified misses "<<missed.Integral()<<", other incomplete "<<other<<" counts/s\n";
    for (int k=1;k<5;++k) std::cout<<MissName(k)<<" "<<rates[k]<<" counts/s\n";
}
} // namespace jamin

void Detector(bool refraction=jamin::Parameters().refraction,
              const char *outputDir="output/detector",
              double plotLambdaNm=jamin::Parameters().plotLambdaNm,
              double yawUrad=jamin::Parameters().yaw2Urad,
              int sourceID=jamin::Parameters().plotSourceID) {
    using namespace jamin;
    Parameters p;
    p.refraction=refraction;
    p.plotLambdaNm=plotLambdaNm;
    p.yaw2Urad=yawUrad;
    p.plotSourceID=sourceID;
    if (p.angles>1) p.angles*=p.detectorAngleSubdivisions;
    Geometry geo(p);
    const std::string dir(outputDir);
    gSystem->mkdir(outputDir,true);
    auto beam=TraceBeam(geo,p,SilicaIndex(p,p.plotLambdaNm));
    if (sourceID < -1 || sourceID >= int(beam.sources.size()))
        throw std::invalid_argument("Selected sourceID outside the source grid");
    RecordDetector(geo,p,dir);
    ProfileCSV(p,beam,dir);
    display::Plots(p,geo,beam,dir);
}
