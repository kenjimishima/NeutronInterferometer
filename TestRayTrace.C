// root -l -b -q 'TestRayTrace.C()'
#include "include/Scan.h"
#include <iostream>

namespace {
void Check(bool pass,const char *message) {
    if (!pass) throw std::runtime_error(message);
}
}

void TestRayTrace() {
    using namespace jamin;
    for (double yaw : {0.,10.,-10.}) {
        Parameters p;
        p.yaw2Urad=yaw;
        Geometry geometry(p);
        const auto beam=TraceBeam(geometry,p);
        const auto &a=beam.Central('O');
        const auto &b=beam.Central('H');
        // Reference values for the 211 um air gap and 1.05 degree alignment.
        const double expected=yaw==0. ? 0. : (yaw>0 ? 4.219291009 : -4.219291783);
        Check(std::abs(a.OpdNm()-expected)<1.e-5 && std::abs(b.OpdNm()-expected)<1.e-5,
              "OPD or yaw sign");
        if (yaw==0.) {
            Check(std::abs(a.a.pos.X()-a.b.pos.X())<1.e-8 &&
                  std::abs(b.a.pos.X()-b.b.pos.X())<1.e-8,"Unaligned endpoints");
        }
        for (const auto &s : beam.sources) {
            double weight=0.;
            for (const auto &r : s.rays) {
                weight+=r.Weight(1.);
                Check(std::abs(r.pos.Z()-p.detectorZmm)<1.e-8,"Missing detector");
                double from=p.sourceZmm;
                for (const auto &hit : r.hits) {
                    Check(hit.point.Z()>from && hit.distanceMm>0.,"Backward step");
                    from=hit.point.Z();
                }
            }
            Check(std::abs(weight-1.)<1.e-12,"Loss of flux before pairing");
        }
        const auto samples=Scan(p,beam);
        Check(samples.size()==401,"Wavelength count");
        for (size_t i=0;i<samples.size();++i) {
            const auto &row=samples[i];
            Check(std::abs(row.lambdaNm-(0.8+i*0.001))<1.e-12,"Wavelength spacing");
            Check(std::abs(row.phaseRad*row.lambdaNm/TMath::TwoPi()-expected)<1.e-5,
                  "Phase normalization");
            Check(std::abs(row.o+row.h-1.)<1.e-5 && row.paired>0. && row.paired<1.,
                  "Port normalization or aperture rejection");
            if (yaw==0.) Check(std::abs(row.o-1.)<1.e-8,"Spurious zero-yaw fringes");
        }
        std::cout<<"PASS yaw "<<yaw<<" urad, OPD "<<a.OpdNm()<<" nm\n";
    }
}
