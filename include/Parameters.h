#pragma once

#include <TMath.h>

namespace jamin {

// Positions are fixed in the laboratory. Positive yaw rotates +z towards +x.
// Distances in mm, grazing angles in rad unless a suffix specifies otherwise.
struct Parameters {
    double bse1Xmm = 0.0, bse2Xmm = -3.848881881;
    double bse2Zmm = 200.0, yaw2Urad = 10.0;
    double gapUm = 211.0, plateLengthMm = 54.0, thicknessMm = 14.0;
    double halfOffsetMm = 10.0;
    double halfLengthMm = 10.0, totalLengthMm = 10.0;

    double sourceZmm = -60.0, sourceXmm = -1.0219004477848943;
    double widthUm = 100.0, incidentDeg = 1.05, divergenceMrad = 0.5;
    int positions = 21, angles = 11;  // odd counts include the central ray
    double detectorZmm = 600.0;
    double lambdaMinNm = 0.8, lambdaMaxNm = 1.2;
    int wavelengths = 401;           // inclusive, equally spaced samples

    // Detector.C only. The original OPD reference scan keeps n = 1.
    bool refraction = true;
    double silicaPotentialNeV = 90.6; // provisional value from attic/raytrace_2d.h
    double flightLengthM = 17.74;     // moderator to detector, including the instrument
    double incidentPerSec = 1.;      // total through the slit in this wavelength band
    double efficiency = 1.;
    double plotLambdaNm = 1.0;
    int plotSourceID = -1;          // -1 picks an input ray with coating misses
    int detectorAngleSubdivisions = 5; // resolve the X bins with a finer angular grid
    double xBinMm = 0.025;
    double xMinMm = -14., xMaxMm = 6.; // histogram range, not a physical aperture
};

enum class Surface { Bare, Half, Total, Detector };
struct Incidence {
    int bse;
    bool fromGlass;
    double grazingRad;
    double lambdaNm;
};
struct RT { double R, T; };  // intensity ratios, not amplitudes

// Only these functions set coating weights.
inline RT HalfMirror(const Incidence &) { return {0.50, 0.50}; }
inline RT TotalMirror(const Incidence &) { return {1.00, 0.00}; }

} // namespace jamin
