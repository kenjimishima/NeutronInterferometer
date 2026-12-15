#pragma once

#include "Parameters.h"
#include <TGeoManager.h>
#include <TGeoMatrix.h>
#include <TGeoNavigator.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>
#include <TVector3.h>
#include <algorithm>
#include <vector>
#include <array>
#include <cmath>
#include <stdexcept>

namespace jamin {

struct Boundary {
    TVector3 point, normal;
    double distanceMm;
    Surface surface;
    int bse;
    bool fromGlass;
    // Identity of an inner face, including its bare portions.
    Surface face = Surface::Bare;
    double localZmm = 0., pastEdgeMm = 0.;
};

class Geometry {
    struct Plate {
        TGeoNode *node;
        int bse, side;  // +1 upper, -1 lower
        bool half;
        double coatingZmm, halfLengthMm;
    };
    const Parameters p;
    TGeoManager manager{"Jamin", "BSE central section (cm)"};
    std::array<Plate,4> plates{};
    static constexpr double cmPerMm = 0.1;
    static constexpr double probeMm = 1.e-5;

public:
    explicit Geometry(const Parameters &cfg) : p(cfg) {
        auto air = new TGeoMedium("Air",1,new TGeoMaterial("Air",0.,0.,0.));
        // TGeo locates boundaries. The tracer handles neutron optics.
        auto glass = new TGeoMedium("SiO2",2,new TGeoMaterial("SiO2",0.,0.,2.2));
        auto world = manager.MakeBox("World", air, 10.,10.,
            cmPerMm*(std::max(std::abs(p.sourceZmm), std::abs(p.detectorZmm))+100.));
        manager.SetTopVolume(world);
        // The y extent is an extrusion for the y=0 slice, not a measured aperture.
        auto slab = manager.MakeBox("Plate",glass,cmPerMm*p.thicknessMm/2,
            cmPerMm*p.plateLengthMm/2,cmPerMm*p.plateLengthMm/2);
        int index = 0;
        for (int bse : {1,2}) {
            const double cx = bse==1 ? p.bse1Xmm : p.bse2Xmm;
            const double cz = bse==1 ? 0. : p.bse2Zmm;
            const double yaw = bse==1 ? 0. : p.yaw2Urad*1.e-6;
            for (int side : {-1,1}) {
                const double offset = side*(p.thicknessMm + p.gapUm*1.e-3)/2;
                auto rot = new TGeoRotation();
                rot->RotateY(yaw*TMath::RadToDeg());
                auto pose = new TGeoCombiTrans(
                    cmPerMm*(cx+offset*std::cos(yaw)), 0.,
                    cmPerMm*(cz-offset*std::sin(yaw)), rot);
                world->AddNode(slab,index+1,pose);
                const bool half = bse==1 ? side<0 : side>0;
                plates[index] = {world->GetNode(index),bse,side,half,
                    half ? (bse==1 ? -p.halfOffsetMm : p.halfOffsetMm) : 0.,
                    0.5*(half ? p.halfLengthMm : p.totalLengthMm)};
                ++index;
            }
        }
        manager.CloseGeometry();
    }

    void Write() { manager.Write("geometry"); }

    // Draw from the same placements used by the navigator.
    struct Section {
        TVector3 left, right, coatingStart, coatingEnd, outward;
        bool half;
        int bse;
    };
    std::vector<Section> Sections() const {
        std::vector<Section> result;
        for (const auto &plate : plates) {
            auto point = [&](double z, double depth=0.) {
                double local[3] = {cmPerMm*plate.side*(depth-p.thicknessMm/2),0.,cmPerMm*z};
                double global[3];
                plate.node->GetMatrix()->LocalToMaster(local,global);
                return TVector3(global)*(1./cmPerMm);
            };
            result.push_back({point(-p.plateLengthMm/2),point(p.plateLengthMm/2),
                              point(plate.coatingZmm-plate.halfLengthMm),
                              point(plate.coatingZmm+plate.halfLengthMm),
                              point(0.,p.thicknessMm)-point(0.),plate.half,plate.bse});
        }
        return result;
    }

    Boundary Next(const TVector3 &pos, const TVector3 &dir) {
        if (dir.Z()<=0.) throw std::runtime_error("Non-forward ray in transmission geometry");
        // Locate each child on its own side of the previous interface. The probe
        // is for navigation only. Distances start at the exact previous hit.
        auto nav = manager.GetCurrentNavigator();
        const auto start = (pos+probeMm*dir)*cmPerMm;
        auto from = nav->InitTrack(start.X(),start.Y(),start.Z(),dir.X(),dir.Y(),dir.Z());
        if (!from) throw std::runtime_error("Ray outside world");
        auto next = nav->FindNextBoundary();
        double ds = probeMm + nav->GetStep()/cmPerMm;
        const double toDetector = (p.detectorZmm-pos.Z())/dir.Z();
        if (!(ds>probeMm && toDetector>0.)) throw std::runtime_error("Invalid boundary step");
        const bool inGlass = from!=manager.GetTopNode();
        if (toDetector<=ds)
            return {pos+toDetector*dir,{},toDetector,Surface::Detector,0,inGlass};

        const auto point = pos+ds*dir;
        const auto node = inGlass ? from : next;
        for (const auto &plate : plates) {
            if (plate.node!=node) continue;
            const auto matrix = node->GetMatrix();
            const double global[3] = {point.X()*cmPerMm,point.Y()*cmPerMm,point.Z()*cmPerMm};
            double local[3];
            matrix->MasterToLocal(global,local);
            const bool inner = std::abs(local[0]/cmPerMm+plate.side*p.thicknessMm/2)<1.e-7;
            const double z = local[2]/cmPerMm;
            const double past = std::abs(z-plate.coatingZmm)-plate.halfLengthMm;
            const auto face = inner ? (plate.half ? Surface::Half : Surface::Total) : Surface::Bare;
            const auto kind = (past<=0. && plate.halfLengthMm>0.) ? face : Surface::Bare;
            // Local +/-z end faces have a different normal from the optical faces.
            const bool end = std::abs(std::abs(z)-p.plateLengthMm/2)<1.e-7 && !inner;
            const double axis[3] = {end ? 0. : std::copysign(1.,local[0]),0.,
                                     end ? std::copysign(1.,local[2]) : 0.};
            double normal[3];
            matrix->LocalToMasterVect(axis,normal);
            return {point,TVector3(normal),ds,kind,plate.bse,inGlass,face,z,past};
        }
        throw std::runtime_error("Unexpected node or world exit before detector");
    }
};

} // namespace jamin
