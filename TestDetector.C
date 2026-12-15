// root -l -b -q 'TestDetector.C()'
#include "include/Detector.h"
#include <TFile.h>
#include <TTree.h>
#include <TH2D.h>
#include <iostream>

void TestDetector(const char *path="output/detector/detector.root") {
    using namespace jamin;
    auto check=[](bool ok,const char *what) {
        if (!ok) throw std::runtime_error(what);
    };
    Parameters p;
    Geometry geo(p);
    check(std::abs(SpeedMS(1.)-395.6034)<.001,"Velocity conversion");
    check(std::abs(SilicaIndex(p,.90)-.99995514)<1.e-8,"Silica index");
    for (double lambda : {.8,1.,1.2}) {
        const double n=SilicaIndex(p,lambda);
        const auto beam=TraceBeam(geo,p,n);
        int side=0, face=0, half=0, miss=0;
        double sum=0., intensity=0.;
        for (const auto &s : beam.sources) for (const auto &ray : s.rays) {
            check(!ray.subcritical,"Subcritical fallback");
            TVector3 a(s.xMm,0.,p.sourceZmm);
            double time=(p.flightLengthM*1000.-(p.detectorZmm-p.sourceZmm))/SpeedMS(lambda);
            for (size_t i=0;i<ray.hits.size();++i) {
                const auto &hit=ray.hits[i];
                const auto delta=hit.point-a;
                const auto d=delta.Unit();
                const double before=hit.fromGlass ? n:1.;
                time+=delta.Mag()/(before*SpeedMS(lambda));
                if (hit.surface==Surface::Detector) break;
                const auto &next=ray.hits.at(i+1);
                const auto out=(next.point-hit.point).Unit();
                const double after=next.fromGlass ? n:1.;
                // Tangential wave vector is conserved at both reflection and transmission.
                check((before*d-after*out).Cross(hit.normal).Mag()<1.e-9,"Snell law");
                if (hit.fromGlass==next.fromGlass) {
                    check(hit.surface!=Surface::Bare,"Bare reflection");
                    check(std::abs((d+out).Dot(hit.normal))<1.e-9,"Specular reflection");
                } else {
                    check(hit.surface!=Surface::Total,"Transmitted full mirror");
                    check((d-out).Mag()>1.e-9,"Missing refraction");
                    if (std::abs(hit.normal.Z())>.9) ++side;
                    else if (hit.surface==Surface::Half) ++half;
                    else ++face;
                }
                a=hit.point;
            }
            check(std::abs(time-TofMs(p,ray,lambda,n))<1.e-9,"Time of flight");
            if (const auto m=FirstMiss(ray)) {
                ++miss;
                check(m->bse==2 && m->pastEdgeMm>0. && m->surface==Surface::Bare &&
                      RoutePort(ray.History())=='-',"Incorrect missed coating");
            }
        }
        check(miss && side && face && half,"Missing boundary coverage");
        VisitRays(p,beam,lambda,n,1./beam.sources.size(),[&](const RayEntry &r) {
            sum+=r.arrival.geometric; intensity+=r.arrival.rate;
            check(r.arrival.rate>=0. && (!r.arrival.miss || !r.paired),"Invalid event weight");
        });
        check(std::abs(sum-1.)<1.e-11 && std::abs(intensity-1.)<1.e-5,"Beam conservation");
        std::cout<<"PASS "<<lambda<<" nm, "<<miss<<" missed branches on reference grid\n";
    }
    p.refraction=false;
    check(SilicaIndex(p,1.)==1.,"Refraction switch");

    TFile f(path,"READ");
    const auto tree=f.Get<TTree>("arrivals");
    const auto all=f.Get<TH2D>("hTOFX"), geom=f.Get<TH2D>("hTOFX_geo"), miss=f.Get<TH2D>("hTOFX_miss");
    check(tree && all && geom && miss,"Detector ROOT keys");
    check(tree->GetEntries()==geom->GetEntries() && miss->GetEntries()==tree->GetEntries("miss>0"),
          "Tree and histogram mismatch");
    const double rate=p.incidentPerSec*p.efficiency;
    check(std::abs(all->Integral()-rate)<1.e-5 && std::abs(geom->Integral()-rate)<1.e-9,
          "Detector integral or histogram overflows");
    check(miss->Integral()>0. && miss->Integral()<geom->Integral(),"Miss histogram");
    check(tree->GetEntries("subcritical>0")==0,"Subcritical fallback in full scan");
    std::cout<<"PASS "<<tree->GetEntries()<<" arrivals, missed rate "<<miss->Integral()<<" counts/s\n";
}
