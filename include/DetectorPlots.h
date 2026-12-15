#pragma once
#include "Detector.h"
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMarker.h>
#include <TPolyLine.h>
#include <TStyle.h>
#include <TString.h>

namespace jamin {
namespace display {

struct Ink {
    int dark=TColor::GetColor("#112E46"), text=TColor::GetColor("#425E73");
    int glass=TColor::GetColor("#E6EEF3"), edge=TColor::GetColor("#ADC2D1");
    int half=TColor::GetColor("#008475"), full=TColor::GetColor("#35434D");
    int ray=TColor::GetColor("#124DA5"), fan=TColor::GetColor("#A4BCE0");
    int hm=TColor::GetColor("#D24313"), fm=TColor::GetColor("#942E9D");
    int faint=TColor::GetColor("#E4BCAF");
};

inline void Label(double u,double v,const TString &s,int size,int color,bool bold=false,int align=12) {
    TLatex t;
    t.SetNDC(); t.SetTextFont(bold ? 63:43); t.SetTextSize(size);
    t.SetTextColor(color); t.SetTextAlign(align); t.DrawLatex(u,v,s);
}

inline void Key(double u,double v,const TString &text,int color,int ink,int width=4) {
    TLine line;
    line.SetLineColor(color); line.SetLineWidth(width);
    line.DrawLineNDC(u,v,u+.028,v);
    Label(u+.036,v,text,19,ink);
}

inline void Axes(TH1 *h,const Ink &c,const char *x,const char *y) {
    auto a=h->GetXaxis(), b=h->GetYaxis();
    for (auto axis : {a,b}) {
        axis->SetTitleFont(43); axis->SetTitleSize(22);
        axis->SetLabelFont(43); axis->SetLabelSize(18);
        axis->SetAxisColor(c.text); axis->SetLabelColor(c.text); axis->SetTitleColor(c.dark);
        axis->SetTickLength(.012);
    }
    a->SetTitle(x); b->SetTitle(y);
    a->SetNdivisions(510); b->SetNdivisions(508);
    a->SetTitleOffset(1.55); b->SetTitleOffset(1.75);
}

struct View {
    double left,right,low,high;
    bool contains(const TVector3 &r) const {
        return r.Z()>=left && r.Z()<=right && r.X()>=low && r.X()<=high;
    }
    // Clip in physical coordinates. Magnifying a view never moves a mirror
    // or displaces a ray relative to its glass surface.
    void line(const TVector3 &a,const TVector3 &b,int color,int width,int style=1) const {
        double lo=0.,hi=1.;
        auto cut=[&](double s,double d,double lower,double upper) {
            if (d==0.) return lower<=s && s<=upper;
            double u=(lower-s)/d,v=(upper-s)/d;
            lo=std::max(lo,std::min(u,v)); hi=std::min(hi,std::max(u,v));
            return lo<hi;
        };
        const auto delta=b-a;
        if (!cut(a.Z(),delta.Z(),left,right) || !cut(a.X(),delta.X(),low,high)) return;
        const auto start=a+lo*delta, end=a+hi*delta;
        TLine l(start.Z(),start.X(),end.Z(),end.X());
        l.SetLineColor(color); l.SetLineWidth(width); l.SetLineStyle(style); l.DrawClone();
    }

    void plate(const Geometry::Section &s,const Ink &c) const {
        std::vector<TVector3> poly={s.left,s.right,s.right+s.outward,s.left+s.outward};
        auto clip=[&](auto distance) {
            if (poly.empty()) return;
            std::vector<TVector3> inside;
            auto a=poly.back();
            for (auto b : poly) {
                const double da=distance(a), db=distance(b);
                if ((da<0.)!=(db<0.)) inside.push_back(a+(da/(da-db))*(b-a));
                if (db>=0.) inside.push_back(b);
                a=b;
            }
            poly=std::move(inside);
        };
        clip([&](const TVector3 &r){return r.Z()-left;});
        clip([&](const TVector3 &r){return right-r.Z();});
        clip([&](const TVector3 &r){return r.X()-low;});
        clip([&](const TVector3 &r){return high-r.X();});
        if (poly.size()<3) return;
        TPolyLine shade(int(poly.size()));
        for (size_t i=0;i<poly.size();++i) shade.SetPoint(i,poly[i].Z(),poly[i].X());
        shade.SetFillColor(c.glass); shade.DrawClone("F");
        line(s.left,s.right,c.edge,1);
        line(s.left,s.left+s.outward,c.edge,1);
        line(s.right,s.right+s.outward,c.edge,1);
        line(s.left+s.outward,s.right+s.outward,c.edge,1);
    }

    void trace(const Parameters &p,const Source &s,const Ray &r,int color,int width) const {
        TVector3 a(s.xMm,0.,p.sourceZmm);
        for (const auto &hit : r.hits) {
            line(a,hit.point,color,width);
            a=hit.point;
        }
    }
};

inline int ExampleSource(const Beam &b) {
    int best=-1, count=0;
    for (const auto &s : b.sources) {
        int score=0;
        for (const auto &r : s.rays) if (FirstMiss(r)) ++score;
        if (score>count) { count=score; best=s.id; }
    }
    return best;
}

inline void RayView(const Parameters &p,const Geometry &geo,const Beam &b,const std::string &dir,
                    const char *name,const char *title,const View &v,int detail) {
    Ink c;
    TCanvas canvas(name,title,1520,820);
    canvas.SetCanvasSize(1520,820); canvas.SetFillColor(kWhite);
    canvas.SetMargin(.088,.034,.158,.218);
    const auto sections=geo.Sections();
    const int sample=p.plotSourceID<0 ? ExampleSource(b) : p.plotSourceID;
    const bool local=detail==1 || detail==2;
    auto frame=canvas.DrawFrame(v.left,v.low,v.right,v.high);
    Axes(frame,c,"z  [mm]","X  [mm]");
    for (const auto &s : sections) v.plate(s,c);
    if (detail==4) {
        v.line({v.low,0.,p.detectorZmm},{v.high,0.,p.detectorZmm},c.text,3);
        const double u=.088+.878*(p.detectorZmm-v.left)/(v.right-v.left);
        Label(u-.012,.752,"Detector",18,c.text,true,32);
    }
    // Background samples show the accepted beam and missed rays. Avoid
    // plotting the same common incoming segment hundreds of times.
    for (const auto &s : b.sources) {
        if (detail==5) break;
        const int stride=std::max(1,int(b.sources.size())/48);
        if (s.id%stride!=0 && s.id!=int(b.sources.size())-1) continue;
        for (const auto &r : s.rays)
            v.trace(p,s,r,FirstMiss(r)?c.faint:c.fan,1);
    }
    for (const auto &s : sections) {
        v.line(s.coatingStart,s.coatingEnd,s.half?c.half:c.full,local||detail==5?8:5);
        if (local && s.bse==detail) {
            const auto mid=.5*(s.coatingStart+s.coatingEnd);
            const double u=.088+.878*(mid.Z()-v.left)/(v.right-v.left);
            const double y=mid.X()+(s.outward.X()>0.?1.05:-1.05);
            const double w=.158+.624*(y-v.low)/(v.high-v.low);
            Label(u,w,s.half?"Half mirror":"Full mirror",19,s.half?c.half:c.full,true,22);
            Label(u,w-.034,Form("%.0f mm",s.half?p.halfLengthMm:p.totalLengthMm),17,c.text,false,22);
        }
    }
    const auto &center=b.sources.at(b.centerId);
    for (const auto &r : center.rays) v.trace(p,center,r,c.ray,3);
    if (sample>=0) {
        const auto &s=b.sources.at(sample);
        for (const auto &r : s.rays) {
            const auto miss=FirstMiss(r);
            if (!miss) {
                if (p.plotSourceID>=0) v.trace(p,s,r,c.ray,2);
                continue;
            }
            const int col=miss->face==Surface::Half ? c.hm : c.fm;
            v.trace(p,s,r,col,3);
            if (v.contains(miss->point)) {
                TMarker m(miss->point.Z(),miss->point.X(),24);
                m.SetMarkerSize(local||detail==5?2.2:1.4); m.SetMarkerColor(col); m.DrawClone();
                if (detail==5) {
                    const auto point=miss->point;
                    const double u=.088+.878*(point.Z()-v.left)/(v.right-v.left);
                    const double w=.158+.624*(point.X()-v.low)/(v.high-v.low);
                    const double dv=miss->face==Surface::Half?.177:-.128;
                    const auto i=size_t(miss-r.hits.data());
                    const auto start=i ? r.hits[i-1].point : TVector3(s.xMm,0.,p.sourceZmm);
                    const auto incident=(point-start).Unit();
                    const auto outgoing=(r.hits.at(i+1).point-point).Unit();
                    const double bend=1000.*(std::atan2(outgoing.X(),outgoing.Z())
                                             -std::atan2(incident.X(),incident.Z()));
                    if (p.refraction)
                        v.line(point,point+incident*((v.right-point.Z())/incident.Z()),c.text,2,2);
                    TLine tick;
                    tick.SetLineWidth(2); tick.SetLineColor(col); tick.SetLineStyle(3);
                    tick.DrawLineNDC(u,w+dv*.13,u,w+dv);
                    const double anchor=std::clamp(u,.22,.835);
                    Label(anchor,w+dv*1.15,Form("%.3f mm past edge     %+.2f mrad",miss->pastEdgeMm,bend),18,col,true,22);
                }
            }
        }
    }
    canvas.RedrawAxis();
    Label(.088,.94,title,34,c.dark,true);
    Label(.966,.94,Form("#lambda = %.3f nm     |     BSE 2 yaw %+.1f #murad     |     Refraction %s",
          p.plotLambdaNm,p.yaw2Urad,p.refraction?"ON":"OFF"),21,c.text,false,32);
    Key(.088,.855,"Central ray",c.ray,c.dark);
    Key(.245,.855,"Missed half mirror",c.hm,c.dark);
    Key(.445,.855,"Missed full mirror",c.fm,c.dark);
    Key(.65,.855,"Half mirror",c.half,c.dark,7);
    Key(.814,.855,"Full mirror",c.full,c.dark,7);
    Label(.088,.038,Form("SiO_{2} shaded     /     Gap %.0f #mum     /     %s",p.gapUm,
          detail==5 && p.refraction ? "Dashed lines extend incident directions" : "Open circles mark coating misses"),18,c.text);
    if (sample>=0) {
        TString endpoints=Form("Source %d",sample);
        for (const auto &r : b.sources.at(sample).rays) {
            const auto m=FirstMiss(r);
            if (m) endpoints+=Form("     %s%d miss   X_{det} = %+.3f mm",
                                   m->face==Surface::Half?"HM":"FM",m->bse,r.pos.X());
        }
        Label(.966,.038,endpoints,18,c.text,false,32);
    }
    canvas.SaveAs((dir+"/"+name+".png").c_str());
    canvas.Write();
}

inline void RayViews(const Parameters &p,const Geometry &geo,const Beam &b,const std::string &dir) {
    const double dz=p.plateLengthMm/2+14.;
    RayView(p,geo,b,dir,"bse1","01    First etalon",{-dz,dz,p.bse1Xmm-2.,p.bse1Xmm+2.},1);
    RayView(p,geo,b,dir,"bse2","02    Second etalon",
            {p.bse2Zmm-dz,p.bse2Zmm+dz,p.bse2Xmm-2.,p.bse2Xmm+2.},2);
    RayView(p,geo,b,dir,"bse2_detail","02    Coating edges and exit",
            {p.bse2Zmm-20.,p.bse2Zmm+p.plateLengthMm/2+7.,p.bse2Xmm-.47,p.bse2Xmm+.47},5);
    RayView(p,geo,b,dir,"both_bses","03    Both etalons",
            {p.sourceZmm,p.bse2Zmm+60.,std::floor(p.bse2Xmm-2.),p.bse1Xmm+1.},3);
    double xmin=p.bse2Xmm, xmax=p.bse1Xmm;
    for (const auto &s : b.sources) for (const auto &r : s.rays) {
        xmin=std::min(xmin,r.pos.X());
        xmax=std::max(xmax,r.pos.X());
    }
    RayView(p,geo,b,dir,"detector_paths","04    Slit to detector",
            {p.sourceZmm,p.detectorZmm+16.,std::floor(xmin-1.),std::ceil(xmax+1.)},4);
}

inline void RateView(const Parameters &p,const Beam &beam,TH2D &h,
                     const std::string &dir,const char *name,const char *title,bool contours=false) {
    Ink c;
    TCanvas canvas(name,title,1440,1080);
    canvas.SetCanvasSize(1440,1080); canvas.SetFillColor(kWhite);
    const double peak=h.GetMaximum();
    const int exponent=peak>0. ? int(std::floor(std::log10(peak))) : 0;
    const double factor=std::pow(10.,-exponent);
    Label(.102,.953,title,33,c.dark,true);
    Label(.928,.953,Form("Rate   [10^{%d} counts / s / bin]",exponent),22,c.dark,false,32);
    Label(.102,.897,Form("L = %.2f m     |     %.2f #minus %.2f nm     |     %.1f #mus #times %.0f #mum bins     |     %g n/s incident     |     #epsilon = %.1f%%     |     Refraction %s",
          p.flightLengthM,p.lambdaMinNm,p.lambdaMaxNm,h.GetXaxis()->GetBinWidth(1)*1.e3,
          h.GetYaxis()->GetBinWidth(1)*1.e3,p.incidentPerSec,p.efficiency*100.,p.refraction?"ON":"OFF"),20,c.text);
    const double low=h.GetYaxis()->GetXmin(), high=h.GetYaxis()->GetXmax();
    auto panel=[&](const char *id,double y0,double y1,double lo,double hi,const char *axis,bool last) {
        canvas.cd();
        auto pad=new TPad(id,id,0.,y0,1.,y1);
        pad->SetFillColor(kWhite);
        pad->SetMargin(.102,.118,last?.255:.065,.07);
        pad->Draw(); pad->cd();
        auto view=static_cast<TH2D*>(h.Clone(id));
        view->SetDirectory(nullptr); view->SetBit(kCanDelete);
        view->Scale(factor);
        view->SetMinimum(0.);
        view->SetMaximum(peak>0.?peak*factor*1.005:1.);
        view->SetTitle("");
        view->GetYaxis()->SetRangeUser(std::max(low,lo),std::min(high,hi));
        Axes(view,c,last?"Time of flight  [ms]":"",axis);
        if (!last) view->GetXaxis()->SetLabelSize(0.);
        view->GetYaxis()->SetNdivisions(505);
        view->GetZaxis()->SetTitle("");
        view->GetZaxis()->SetLabelFont(43); view->GetZaxis()->SetLabelSize(17);
        view->GetZaxis()->SetLabelColor(c.text); view->GetZaxis()->SetNdivisions(505);
        view->Draw("COLZ");
        if (contours && peak>0.) {
            auto lines=static_cast<TH2D*>(view->Clone(Form("%s_lines",id)));
            lines->SetDirectory(nullptr); lines->SetBit(kCanDelete);
            double levels[4]={.10,.25,.50,.75};
            for (auto &v : levels) v*=peak*factor;
            lines->SetContour(4,levels);
            lines->SetLineColor(c.dark); lines->SetLineWidth(1);
            lines->Draw("CONT3 SAME");
        }
        pad->RedrawAxis();
    };
    panel("overview",.614,.852,low,high,"All X  [mm]",false);
    double o=0.,hpos=0.;
    for (const auto &r : beam.sources.at(beam.centerId).rays) {
        auto port=RoutePort(r.History());
        if (port=='O') o=r.pos.X();
        if (port=='H') hpos=r.pos.X();
    }
    if (o==hpos) {
        o=(low+3*high)/4; hpos=(3*low+high)/4;
    }
    panel("upper",.352,.614,std::floor(10*o-6.)/10.,std::ceil(10*o+6.)/10.,"O region   X  [mm]",false);
    panel("lower",.018,.352,std::floor(10*hpos-13.)/10.,std::ceil(10*hpos+6.)/10.,"H region   X  [mm]",true);
    canvas.cd();
    canvas.SaveAs((dir+"/"+name+".png").c_str());
    canvas.Write();
}

inline void Plots(const Parameters &p,const Geometry &geo,const Beam &b,const std::string &dir) {
    TFile file((dir+"/detector.root").c_str(),"UPDATE");
    if (file.IsZombie()) throw std::runtime_error("Cannot open detector file");
    RayViews(p,geo,b,dir);
    std::vector<int> palette;
    for (int i=0;i<gStyle->GetNumberOfColors();++i)
        palette.push_back(gStyle->GetColorPalette(i));
    gStyle->SetPalette(kViridis);
    auto draw=[&](const char *key,const char *name,const char *title) {
        auto hist=file.Get<TH2D>(key);
        if (!hist) throw std::runtime_error("Missing detector histogram");
        RateView(p,b,*hist,dir,name,title);
    };
    draw("hTOFX","tof_x","TOF and detector X     /     All rays with ideal interference");
    RateView(p,b,*file.Get<TH2D>("hTOFX"),dir,"tof_x_contour",
             "TOF and detector X     /     10, 25, 50 and 75% of peak rate",true);
    draw("hTOFX_geo","tof_x_geo","TOF and detector X     /     Ray weights only");
    draw("hTOFX_miss","tof_x_miss","TOF and detector X     /     Missed coatings only");
    gStyle->SetPalette(palette.size(),palette.data());
}
} // namespace display
} // namespace jamin
