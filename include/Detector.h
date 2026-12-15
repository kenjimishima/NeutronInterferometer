#pragma once

#include "Scan.h"
#include <array>

namespace jamin {

constexpr double neutronMassKg = 1.67492749804e-27; // same value as the original 2D model

inline double SpeedMS(double wavelengthNm) {
    return TMath::H()/(neutronMassKg*wavelengthNm*1.e-9);
}

inline double SilicaIndex(const Parameters &p, double wavelengthNm) {
    if (!p.refraction) return 1.;
    const double energy = .5*neutronMassKg*TMath::Sq(SpeedMS(wavelengthNm));
    const double n2 = 1.-p.silicaPotentialNeV*1.e-9*TMath::Qe()/energy;
    if (!(n2>0.)) throw std::invalid_argument("No propagating neutron in SiO2");
    return std::sqrt(n2);
}

inline double TofMs(const Parameters &p,const Ray &ray,double wavelengthNm,double n) {
    // The quoted flight length already includes the straight slit-detector span.
    const double upstreamMm = 1000.*p.flightLengthM-(p.detectorZmm-p.sourceZmm);
    if (upstreamMm<0.) throw std::invalid_argument("Flight length shorter than apparatus");
    return (upstreamMm+ray.lengthMm+(1./n-1.)*ray.glassMm)/SpeedMS(wavelengthNm);
}

// Only a crossing of an expected inner face outside its coating is a verified
// miss. E.g. A normally crosses the bare upper face of BSE2 en route to F2.
inline const Boundary *FirstMiss(const Ray &ray) {
    std::string prefix;
    size_t event=0;
    for (const auto &hit : ray.hits) {
        if (hit.surface==Surface::Half || hit.surface==Surface::Total) {
            const auto &e=ray.events.at(event++);
            prefix+=std::to_string(e.bse)+e.action;
        } else if (hit.face!=Surface::Bare && hit.pastEdgeMm>0.) {
            const bool half=hit.face==Surface::Half;
            if (hit.bse==1 && ((half && prefix.empty()) || (!half && prefix=="1T")))
                return &hit;
            if (hit.bse==2 && ((!half && prefix=="1R") ||
                               (half && (prefix=="1T1F" || prefix=="1R2F"))))
                return &hit;
        }
    }
    return nullptr;
}

inline char RoutePort(const std::string &history) {
    if (history=="1R2F2T" || history=="1T1F2R") return 'O';
    if (history=="1R2F2R" || history=="1T1F2T") return 'H';
    return '-';
}

struct Arrival {
    double tofMs, xMm, rate, geometric;
    int miss; // 0 none, 1/2 half/total on BSE1, 3/4 half/total on BSE2
};

inline const char *MissName(int id) {
    const char *names[]={"none","HM1","FM1","HM2","FM2"};
    return names[id];
}

struct RayEntry {
    int sourceID, subcritical;
    std::string history, port, missed;
    double lambda, n, sx, theta, glass, weight, missZ, edge, opd;
    bool paired;
    Arrival arrival;
    std::vector<double> x,z;
    std::vector<int> inGlass;

    void Set(const Parameters &p,const Source &source,const Ray &ray,double wavelength,
             double index,double scale,const Pair *pair) {
        sourceID=source.id; sx=source.xMm; theta=source.theta;
        lambda=wavelength; n=index; glass=ray.glassMm;
        history=ray.History(); port=RoutePort(history);
        weight=ray.Weight(lambda); subcritical=ray.subcritical;
        const auto miss=FirstMiss(ray);
        const int code=miss ? (miss->bse-1)*2+(miss->face==Surface::Half ? 1:2) : 0;
        missed=MissName(code);
        missZ=miss ? miss->point.Z() : std::numeric_limits<double>::quiet_NaN();
        edge=miss ? miss->pastEdgeMm : std::numeric_limits<double>::quiet_NaN();
        paired=pair!=nullptr;
        opd=paired ? pair->OpdNm(n) : std::numeric_limits<double>::quiet_NaN();
        double factor=1.;
        if (paired) {
            // Unit overlap. Allocate the ideal pair intensity to its endpoints
            // in proportion to the two input weights, without counting it twice.
            const double a=pair->a.Weight(lambda), b=pair->b.Weight(lambda);
            if (a+b>0.) {
                const double visibility=2.*std::sqrt(a*b)/(a+b);
                factor=std::max(0.,1.+(pair->port=='O'?1.:-1.)*visibility*
                                         std::cos(TMath::TwoPi()*opd/lambda));
            }
        }
        arrival={TofMs(p,ray,lambda,index),ray.pos.X(),scale*weight*factor,scale*weight,code};
        x={sx}; z={p.sourceZmm}; inGlass.clear();
        for (const auto &hit : ray.hits) {
            x.push_back(hit.point.X()); z.push_back(hit.point.Z()); inGlass.push_back(hit.fromGlass);
        }
    }
};

template<typename Visitor>
inline void VisitRays(const Parameters &p,const Beam &beam,double lambda,double n,
                      double scale,Visitor visitor) {
    std::vector<std::array<const Pair*,2>> pairOf(beam.sources.size(),{nullptr,nullptr});
    for (const auto &pair : beam.pairs)
        pairOf.at(pair.source)[pair.port=='O'?0:1]=&pair;
    RayEntry row{};
    for (const auto &s : beam.sources) {
        for (const auto &ray : s.rays) {
            const char port=RoutePort(ray.History());
            const auto pair=port=='-' ? nullptr : pairOf.at(s.id)[port=='O'?0:1];
            row.Set(p,s,ray,lambda,n,scale,pair);
            visitor(row);
        }
    }
}

} // namespace jamin
