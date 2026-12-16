// root -l --web=off 'ViewGeometry.C()'          current Parameters.h
// root -l --web=off 'ViewGeometry.C("output/path_difference.root")'   saved run
// root -l -b -q 'ViewGeometry.C()'            no window
#include "include/DetectorPlots.h"
#include <TROOT.h>
#include <TSystem.h>
#include <iostream>
#if __has_include(<TGLViewer.h>)
#include <TGLViewer.h>
#endif

namespace jamin {
namespace inspection {
using namespace display;
using Section = Geometry::Section;

struct Etalon {
    TVector3 center;
    double gap, yaw, width, thickness;

    Etalon(const Section &lower,const Section &upper) {
        const auto a=.5*(lower.left+lower.right), b=.5*(upper.left+upper.right);
        const auto axis=(upper.right-upper.left).Unit();
        const auto normal=upper.outward.Unit();
        center=.5*(a+b);
        gap=(b-a).Dot(normal);
        yaw=1.e6*std::atan2(axis.X(),axis.Z());
        width=(upper.right-upper.left).Mag();
        thickness=upper.outward.Mag();
        if (!(gap>0.) || std::abs(axis.Dot(lower.outward.Unit()))>1.e-10)
            throw std::runtime_error("Expected two parallel plates with positive clearance");
    }
};

inline void Note(double z,double x,const TString &s,int color,int size=19,bool bold=false) {
    TLatex t;
    t.SetTextAlign(22); t.SetTextFont(bold?63:43); t.SetTextSize(size);
    t.SetTextColor(color); t.DrawLatex(z,x,s);
}

inline void Mirrors(const View &v,const std::vector<Section> &sections,const Ink &c,int which=0) {
    for (const auto &s : sections) {
        if (which && which!=s.bse) continue;
        v.plate(s,c);
        const int color=s.half?c.half:c.full;
        const double length=(s.coatingEnd-s.coatingStart).Mag();
        if (length<=0.) continue;
        v.line(s.coatingStart,s.coatingEnd,color,which?8:3);
        if (which) {
            const auto m=.5*(s.coatingStart+s.coatingEnd);
            const double offset=std::copysign(v.high-v.low,s.outward.X());
            Note(m.Z(),m.X()+.17*offset,Form("%s mirror   %g mm",s.half?"Half":"Full",length),
                 color,20,true);
            Note(m.Z(),m.X()+.26*offset,Form("z = %.2f mm",m.Z()),c.text,17);
        }
    }
}

inline void Overview(const std::vector<Section> &sections,const Etalon &a,const Etalon &b,
                     const Ink &c) {
    auto pad=new TPad("assembly","Assembly",0.,.52,1.,.905);
    pad->SetMargin(.072,.038,.19,.045);
    pad->Draw(); pad->cd();
    const double z1=a.center.Z(), z2=b.center.Z(), zm=.5*(z1+z2);
    const double x1=a.center.X(), x2=b.center.X();
    const double top=std::max(x1+a.thickness+a.gap/2,x2+b.thickness+b.gap/2);
    const double bottom=std::min(x1-a.thickness-a.gap/2,x2-b.thickness-b.gap/2);
    const View v{z1-.72*a.width,z2+.72*b.width,bottom-4.,top+8.};
    auto frame=pad->DrawFrame(v.left,v.low,v.right,v.high);
    Axes(frame,c,"z  [mm]","X  [mm]");
    Mirrors(v,sections,c);
    const double dim=top+4.;
    v.line({dim,0.,z1},{dim,0.,z2},c.text,1);
    for (double z : {z1,z2}) v.line({dim-1.,0.,z},{dim+1.,0.,z},c.text,2);
    Note(zm,dim+2.,Form("#Delta z = %g mm",z2-z1),c.dark,20,true);
    for (int i=1;i<=2;++i) {
        const auto &e=i==1?a:b;
        const double dx=(e.thickness+e.gap)*.5;
        Note(e.center.Z(),e.center.X()+dx,Form("BSE %d",i),c.dark,22,true);
        Note(e.center.Z(),e.center.X()-dx,Form("SiO_{2}   %g #times %g mm",e.width,e.thickness),c.text,18);
    }
    v.line({x1,0.,z1+a.width/2},{x1,0.,zm},c.text,1,3);
    v.line({x2,0.,zm},{x2,0.,z2-b.width/2},c.text,1,3);
    v.line({x1,0.,zm},{x2,0.,zm},c.dark,2);
    for (double x : {x1,x2}) v.line({x,0.,zm-1.3},{x,0.,zm+1.3},c.dark,2);
    Note(zm,std::min(x1,x2)-3.5,Form("#Delta X = %+.6f mm",x2-x1),c.dark,20,true);
    pad->RedrawAxis();
}

inline void Gap(const std::vector<Section> &sections,const Etalon &e,int id,const Ink &c) {
    const double start=id==1?0.:.5;
    Label(start+.071,.478,Form("BSE %d",id),25,c.dark,true);
    Label(start+.16,.478,Form("X_{c} = %.6f mm       Yaw %+.2f #murad",e.center.X(),e.yaw),19,c.text);
    auto pad=new TPad(Form("gap%d",id),"Gap",start,.066,start+.5,.45);
    pad->SetMargin(.144,.076,.202,.035);
    pad->Draw(); pad->cd();
    const double x=e.center.X(), z=e.center.Z(), dz=.59*e.width, dx=1.98*e.gap;
    const View v{z-dz,z+dz,x-dx,x+dx};
    auto frame=pad->DrawFrame(v.left,v.low,v.right,v.high);
    Axes(frame,c,"z  [mm]","X  [mm]");
    frame->GetXaxis()->SetNdivisions(506);
    frame->GetYaxis()->SetNdivisions(505);
    Mirrors(v,sections,c,id);
    const double sign=id==1?1.:-1.;
    const double mark=z+sign*.395*e.width;
    const double mid=x+(mark-z)*std::tan(e.yaw*1.e-6);
    const double halfGap=.5*e.gap/std::cos(e.yaw*1.e-6);
    v.line({mid-halfGap,0.,mark},{mid+halfGap,0.,mark},c.dark,2);
    for (double edge : {mid-halfGap,mid+halfGap})
        v.line({edge,0.,mark-.8},{edge,0.,mark+.8},c.dark,2);
    Note(mark-sign*.103*e.width,mid,Form("%g #mum",1000.*e.gap),c.dark,19,true);
    pad->RedrawAxis();
}

inline void Sheet(const std::vector<Section> &s,const TString &source,bool fallback,
                  int overlaps,const std::string &dir) {
    const Ink c;
    Etalon a(s[0],s[1]),b(s[2],s[3]);
    auto canvas=new TCanvas("bse_geometry","BSE geometry",1560,980);
    canvas->SetCanvasSize(1560,980); canvas->SetFillColor(kWhite);
    Label(.071,.949,"Jamin interferometer    /    X-Z section",31,c.dark,true);
    Key(.6,.949,"Half mirror",c.half,c.dark,7);
    Key(.756,.949,"Full mirror",c.full,c.dark,7);
    Overview(s,a,b,c);
    canvas->cd(); Gap(s,a,1,c);
    canvas->cd(); Gap(s,b,2,c);
    canvas->cd();
    Label(.072,.041,Form("%s   |   y = 0   |   Independent axis scales",source.Data()),17,c.text);
    Label(.962,.041,Form("Coatings: %s      |      TGeo overlaps: %d",
          fallback?"Parameters.h (legacy file)":"saved dimensions",overlaps),17,
          (overlaps || fallback)?c.hm:c.text,false,32);
    canvas->Modified(); canvas->Update();
    if (gROOT->IsBatch()) {
        canvas->SaveAs((dir+"/geometry_xz.png").c_str());
        canvas->SaveAs((dir+"/geometry_xz.pdf").c_str());
    }
    for (auto e : {a,b})
        std::cout<<Form("z %.6f mm   X %.9f mm   yaw %+.3f urad   gap %.6f um",
                        e.center.Z(),e.center.X(),e.yaw,e.gap*1000.)<<'\n';
}
} // namespace inspection
} // namespace jamin

void ViewGeometry(const char *input="",const char *outDir="output/geometry") {
    using namespace jamin;
    Parameters p;
    const std::string dir(outDir);
    gSystem->mkdir(outDir,true);
    const bool fromFile=input && *input;
    const std::string path=fromFile?std::string(input):dir+"/geometry.root";
    if (!fromFile) {
        Geometry geo(p);
        TFile out(path.c_str(),"RECREATE");
        if (out.IsZombie()) throw std::runtime_error("Cannot save geometry.root");
        geo.Write();
    }
    bool fallback=false;
    {
        TFile file(path.c_str(),"READ");
        if (file.IsZombie() || !file.GetKey("geometry"))
            throw std::runtime_error("Input must contain the TGeoManager key 'geometry'");
        auto read=[&](const char *key,double &value){
            auto param=file.Get<TParameter<double>>(key);
            if (param) value=param->GetVal();
            else fallback=true;
        };
        read("halfLength_mm",p.halfLengthMm);
        read("totalLength_mm",p.totalLengthMm);
        read("halfOffset_mm",p.halfOffsetMm);
    }
    if (fallback)
        std::cerr<<"Legacy file: using Parameters.h for missing coating dimensions.\n";
    auto gm=TGeoManager::Import(path.c_str(),"geometry");
    if (!gm) throw std::runtime_error("TGeo import failed");
    auto sections=Geometry::Sections(*gm,p);
    gm->CheckOverlaps(1.e-5); // TGeo uses cm, tolerance = 0.1 um
    const int overlaps=gm->GetListOfOverlaps()->GetEntriesFast();
    if (overlaps) gm->PrintOverlaps();
    inspection::Sheet(sections,fromFile?gSystem->BaseName(input):"Parameters.h",fallback,overlaps,dir);
    // The imported manager remains available as gGeoManager in interactive ROOT.
    if (!gROOT->IsBatch()) {
        gm->SetTopVisible(false);
        gm->SetVisLevel(1);
        auto plate=gm->GetTopVolume()->GetNode(0)->GetVolume();
        plate->SetLineColor(kAzure-6);
        plate->SetTransparency(25);
        auto canvas=new TCanvas("bse_3d","SiO2 plates - TGeo",1050,700);
        canvas->cd();
#if __has_include(<TGLViewer.h>)
        gm->GetTopVolume()->Draw("ogl");
        // Start obliquely from the side, with X up and the beam along z.
        if (auto viewer=dynamic_cast<TGLViewer*>(canvas->GetViewer3D())) {
            viewer->SetCurrentCamera(TGLViewer::kCameraPerspYOZ);
            viewer->CurrentCamera().RotateRad(-.36,TMath::Pi()-.47);
            const double origin[3]={0.,0.,0.};
            viewer->SetGuideState(TGLUtil::kAxesEdge,false,false,origin);
            viewer->DoDraw();
            viewer->SavePicture((dir+"/geometry_3d.png").c_str());
        }
#else
        gm->GetTopVolume()->Draw();
#endif
    }
}
