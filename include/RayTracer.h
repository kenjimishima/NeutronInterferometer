#pragma once

#include "Geometry.h"
#include <algorithm>
#include <string>
#include <utility>
#include <vector>

namespace jamin {

struct Interaction {
    int bse;
    char action; // R/T at a half mirror, F at a total mirror
    bool fromGlass;
    double grazingRad;
};

struct Ray {
    TVector3 pos, dir;
    double lengthMm = 0.;
    std::vector<Interaction> events;
    std::vector<Boundary> hits;
    double glassMm = 0.;
    int subcritical = 0;

    std::string History() const {
        std::string history;
        for (const auto &e : events) {
            history += std::to_string(e.bse);
            history += e.action;
        }
        return history;
    }

    double Weight(double lambdaNm) const {
        double w=1.;
        for (const auto &e : events) {
            Incidence in{e.bse,e.fromGlass,e.grazingRad,lambdaNm};
            const auto rt = e.action=='F' ? TotalMirror(in) : HalfMirror(in);
            if (!(rt.R>=0. && rt.T>=0. && rt.R+rt.T<=1.+1.e-12))
                throw std::runtime_error("Invalid coating R,T");
            w *= e.action=='T' ? rt.T : rt.R;
        }
        return w;
    }
};

// Conserve tangential momentum at a transmission. The normal is outward
// from the substrate, so its sign relative to the ray selects the exit side.
inline void Transmit(Ray &ray, const Boundary &hit, double glassIndex) {
    if (glassIndex==1.) return;
    const double ratio = hit.fromGlass ? glassIndex : 1./glassIndex;
    const double dot = ray.dir.Dot(hit.normal);
    const TVector3 parallel = ratio*(ray.dir-dot*hit.normal);
    const double normal2 = 1.-parallel.Mag2();
    if (normal2<=0.) {
        // Requested straight-through approximation below the critical angle.
        ++ray.subcritical;
        return;
    }
    ray.dir = (parallel+std::copysign(std::sqrt(normal2),dot)*hit.normal).Unit();
}

inline std::vector<Ray> Trace(Geometry &geometry, const TVector3 &start, double theta,
                              double glassIndex=1.) {
    std::vector<Ray> work{{start, TVector3(std::sin(theta),0.,std::cos(theta)),0.,{}, {}}};
    std::vector<Ray> detected;
    while (!work.empty()) {
        Ray ray = std::move(work.back());
        work.pop_back();
        for (;;) {
            if (ray.hits.size()>=64) throw std::runtime_error("Boundary loop");
            auto hit = geometry.Next(ray.pos,ray.dir);
            if (hit.point.Z()<=ray.pos.Z()) throw std::runtime_error("Non-forward step");
            ray.lengthMm += hit.distanceMm;
            if (hit.fromGlass) ray.glassMm += hit.distanceMm;
            ray.pos = hit.point;
            ray.hits.push_back(hit);
            if (hit.surface==Surface::Detector) {
                detected.push_back(std::move(ray));
                break;
            }
            if (hit.surface==Surface::Bare) {
                Transmit(ray,hit,glassIndex);
                continue;
            }
            const double dot = ray.dir.Dot(hit.normal);
            const double grazing = std::asin(std::min(1.,std::abs(dot)));
            if (hit.surface==Surface::Half) {
                Ray transmitted = ray;
                transmitted.events.push_back({hit.bse,'T',hit.fromGlass,grazing});
                Transmit(transmitted,hit,glassIndex);
                work.push_back(std::move(transmitted));
            }
            ray.events.push_back({hit.bse,hit.surface==Surface::Half?'R':'F',
                                  hit.fromGlass,grazing});
            ray.dir = (ray.dir-2.*dot*hit.normal).Unit();
        }
    }
    return detected;
}

struct Pair {
    int source;
    char port;
    double theta;
    Ray a,b; // a reflected and b transmitted at the first half mirror

    double RawNm() const { return (a.lengthMm-b.lengthMm)*1.e6; }
    double OpdNm(double glassIndex=1.) const {
        // Project the detector endpoints onto one plane normal to the common
        // outgoing wave vector. In air the index at this plane is one.
        return RawNm()+((glassIndex-1.)*(a.glassMm-b.glassMm)-a.dir.Dot(a.pos-b.pos))*1.e6;
    }
};

// Identify complete routes AFTER tracing. A missed coating can give a ray
// travelling in a port's direction without having taken its interferometer path.
inline std::vector<Pair> Match(int source,double theta,const std::vector<Ray> &rays) {
    std::vector<Pair> pairs;
    for (char port : {'O','H'}) {
        const Ray *a=nullptr, *b=nullptr;
        for (const auto &r : rays) {
            const auto history = r.History();
            if (history==(port=='O'?"1R2F2T":"1R2F2R")) a=&r;
            if (history==(port=='O'?"1T1F2R":"1T1F2T")) b=&r;
        }
        if (!a || !b) continue;
        if ((a->dir-b->dir).Mag()>1.e-10)
            throw std::runtime_error("Nonparallel pair needs a detector-plane field model");
        pairs.push_back({source,port,theta,*a,*b});
    }
    return pairs;
}

// Independent check for equal gaps, parallel inner faces and refraction OFF.
inline double ReferenceNm(const Parameters &p, double theta) {
    const double yaw = p.yaw2Urad*1.e-6;
    return 4.*p.gapUm*1.e3*std::sin(yaw/2)*std::cos(theta+yaw/2);
}

} // namespace jamin
