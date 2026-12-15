#pragma once

#include "RayTracer.h"
#include <limits>

namespace jamin {

struct Source {
    int id;
    double xMm, theta;
    std::vector<Ray> rays;
};

struct Beam {
    std::vector<Source> sources;
    std::vector<Pair> pairs;
    int centerId = -1;
    int leaves = 0;
    double maxErrorNm = 0.;

    const Pair &Central(char port) const {
        for (const auto &pair : pairs)
            if (pair.source==centerId && pair.port==port) return pair;
        throw std::runtime_error("Central ray has no matched paths. Check alignment or mirror aperture.");
    }
};

inline Beam TraceBeam(Geometry &geo, const Parameters &p, double glassIndex=1.) {
    if (p.positions<1 || p.angles<1 || p.positions%2==0 || p.angles%2==0)
        throw std::invalid_argument("Use positive odd source grid sizes to include the central ray");
    Beam beam;
    const int nx = p.widthUm==0 ? 1 : p.positions;
    const int na = p.divergenceMrad==0 ? 1 : p.angles;
    for (int ix=0; ix<nx; ++ix) {
        const double x = p.sourceXmm + (ix-nx/2)*p.widthUm*1.e-3/nx;
        for (int ia=0; ia<na; ++ia) {
            const int id = ix*na+ia;
            const double theta = p.incidentDeg*TMath::DegToRad()
                + (ia-na/2)*2.e-3*p.divergenceMrad/na;
            if (ix==nx/2 && ia==na/2) beam.centerId=id;
            auto rays = Trace(geo,TVector3(x,0.,p.sourceZmm),theta,glassIndex);
            beam.leaves += int(rays.size());
            for (auto &pair : Match(id,theta,rays)) {
                if (glassIndex==1.) {
                    const double err=std::abs(pair.OpdNm()-ReferenceNm(p,theta));
                    if (!std::isfinite(err) || err>1.e-5)
                        throw std::runtime_error("Traced OPD disagrees with equal-gap geometry");
                    beam.maxErrorNm=std::max(beam.maxErrorNm,err);
                }
                beam.pairs.push_back(std::move(pair));
            }
            beam.sources.push_back({id,x,theta,std::move(rays)});
        }
    }
    return beam;
}

struct Sample {
    double lambdaNm, opdNm, phaseRad;  // central O pair
    double o, h;                      // fractions within paired signal
    double paired;                    // paired intensity / incident intensity
};

inline std::vector<Sample> Scan(const Parameters &p,const Beam &beam) {
    if (!(p.lambdaMinNm>0 && p.lambdaMaxNm>p.lambdaMinNm && p.wavelengths>=2))
        throw std::invalid_argument("Invalid wavelength range or sample count");
    const double center=beam.Central('O').OpdNm();
    std::vector<Sample> samples;
    // No refraction or dispersion: reuse the same traced paths at every wavelength.
    for (int i=0;i<p.wavelengths;++i) {
        const double lambda=p.lambdaMinNm+(p.lambdaMaxNm-p.lambdaMinNm)*i/(p.wavelengths-1);
        const double k=TMath::TwoPi()/lambda;
        double o=0.,h=0.,total=0.;
        for (const auto &pair : beam.pairs) {
            const double a=pair.a.Weight(lambda), b=pair.b.Weight(lambda);
            // Unit overlap and ideal beam-splitter phase convention. Sum
            // intensities across independent source cells, never amplitudes.
            const double cross=2.*std::sqrt(a*b)*std::cos(k*pair.OpdNm());
            if (pair.port=='O') o+=a+b+cross;
            else                h+=a+b-cross;
            total+=a+b;
        }
        if (!(total>0.)) throw std::runtime_error("Zero paired flux");
        samples.push_back({lambda,center,k*center,o/total,h/total,total/beam.sources.size()});
    }
    return samples;
}

} // namespace jamin
