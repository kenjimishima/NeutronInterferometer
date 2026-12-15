// root -l -b -q 'RayTrace.C()'
// root -l -b -q 'RayTrace.C(0.0,"output/yaw0")'
#include "include/Scan.h"
#include "include/Plot.h"
#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>
#include <TParameter.h>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace jamin {

inline std::ofstream CSV(const std::string &path) {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out << std::setprecision(15);
    return out;
}

void WritePaths(const Beam &beam, const Parameters &p) {
    TTree tree("paths","All detected trajectories, including unpaired rays");
    int id;
    double angle, length, sx, dx, dz;
    std::string history;
    std::vector<double> z,x;
    std::vector<int> glass;
    tree.Branch("sourceID",&id);
    tree.Branch("sourceX_mm",&sx);
    tree.Branch("theta_rad",&angle);
    tree.Branch("history",&history);
    tree.Branch("length_mm",&length);
    tree.Branch("dx",&dx);
    tree.Branch("dz",&dz);
    tree.Branch("z_mm",&z);
    tree.Branch("x_mm",&x);
    tree.Branch("inGlass",&glass);
    for (const auto &s : beam.sources) {
        id=s.id; sx=s.xMm; angle=s.theta;
        for (const auto &r : s.rays) {
            length=r.lengthMm; history=r.History();
            dx=r.dir.X(); dz=r.dir.Z();
            z={p.sourceZmm}; x={sx}; glass.clear();
            for (const auto &hit : r.hits) {
                z.push_back(hit.point.Z());
                x.push_back(hit.point.X());
                glass.push_back(hit.fromGlass);
            }
            tree.Fill();
        }
    }
    tree.Write();
}

void WritePairs(const Beam &beam, const std::string &dir) {
    auto out=CSV(dir+"/pairs.csv");
    out<<"sourceID,central,port,theta_rad,L_A_mm,L_B_mm,delta_x_nm,delta_raw_nm,opd_nm\n";
    TTree tree("pairs","A minus B at detector and on a common outgoing wavefront");
    int id;
    bool central;
    std::string port;
    double angle, la, lb, shear, raw, opd;
    tree.Branch("sourceID",&id);
    tree.Branch("central",&central);
    tree.Branch("port",&port);
    tree.Branch("theta_rad",&angle);
    tree.Branch("L_A_mm",&la);
    tree.Branch("L_B_mm",&lb);
    tree.Branch("delta_x_nm",&shear);
    tree.Branch("delta_raw_nm",&raw);
    tree.Branch("opd_nm",&opd);
    for (const auto &pair : beam.pairs) {
        id=pair.source; central=(id==beam.centerId); port=pair.port; angle=pair.theta;
        la=pair.a.lengthMm; lb=pair.b.lengthMm;
        shear=(pair.a.pos.X()-pair.b.pos.X())*1.e6;
        raw=pair.RawNm(); opd=pair.OpdNm();
        tree.Fill();
        out<<id<<','<<central<<','<<port<<','<<angle<<','<<la<<','<<lb<<','
           <<shear<<','<<raw<<','<<opd<<'\n';
    }
    tree.Write();
}

void WriteScan(const std::vector<Sample> &scan, const Parameters &p, const Beam &beam,
               const std::string &dir) {
    auto out=CSV(dir+"/path_difference.csv");
    out<<"yaw_urad,lambda_nm,opd_nm,phase_rad,O_fraction,H_fraction,paired_weight\n";
    TTree tree("spectrum","Central OPD and phase, normalized fringes of all paired rays");
    Sample row{};
    double yaw=p.yaw2Urad;
    tree.Branch("yaw_urad",&yaw);
    tree.Branch("lambda_nm",&row.lambdaNm);
    tree.Branch("opd_nm",&row.opdNm);
    tree.Branch("phase_rad",&row.phaseRad);
    tree.Branch("O_fraction",&row.o);
    tree.Branch("H_fraction",&row.h);
    tree.Branch("paired_weight",&row.paired);
    for (const auto &s : scan) {
        row=s;
        tree.Fill();
        out<<yaw<<','<<s.lambdaNm<<','<<s.opdNm<<','<<s.phaseRad<<','
           <<s.o<<','<<s.h<<','<<s.paired<<'\n';
    }
    tree.Write();
    TParameter<double>("gap_um",p.gapUm).Write();
    TParameter<double>("halfLength_mm",p.halfLengthMm).Write();
    TParameter<double>("totalLength_mm",p.totalLengthMm).Write();
    TParameter<double>("halfOffset_mm",p.halfOffsetMm).Write();
    TParameter<double>("yaw2_urad",p.yaw2Urad).Write();
    TParameter<double>("max_opd_error_nm",beam.maxErrorNm).Write();
}

} // namespace jamin

void RayTrace(double yawUrad=jamin::Parameters().yaw2Urad, const char *outputDir="output") {
    using namespace jamin;
    Parameters p;
    p.yaw2Urad=yawUrad;
    Geometry geometry(p);
    const auto beam=TraceBeam(geometry,p);
    const auto scan=Scan(p,beam);
    const std::string dir(outputDir);
    gSystem->mkdir(outputDir,true);
    TFile file((dir+"/path_difference.root").c_str(),"RECREATE");
    if (file.IsZombie()) throw std::runtime_error("Cannot open output ROOT file");
    geometry.Write();
    WritePaths(beam,p);
    WritePairs(beam,dir);
    WriteScan(scan,p,beam,dir);
    Plot(scan,p,dir);
    file.Close();
    std::cout<<std::setprecision(11)<<"Yaw = "<<p.yaw2Urad<<" urad, refraction OFF\n"
             <<beam.sources.size()<<" sources, "<<beam.leaves<<" detector rays, "
             <<beam.pairs.size()<<" matched pairs\n";
    for (char port : {'O','H'}) {
        const auto &pair=beam.Central(port);
        std::cout<<port<<" central: raw = "<<pair.RawNm()<<" nm, OPD = "
                 <<pair.OpdNm()<<" nm\n";
    }
    std::cout<<"Analytic OPD = "<<ReferenceNm(p,p.incidentDeg*TMath::DegToRad())
             <<" nm, max error = "<<beam.maxErrorNm<<" nm\n"
             <<"Phase change = "<<(scan.back().phaseRad-scan.front().phaseRad)/TMath::TwoPi()
             <<" cycles, "<<scan.size()<<" wavelengths\n"
             <<"Results in "<<dir<<"\n";
}
