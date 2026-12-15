#pragma once
#include "Scan.h"
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TString.h>

namespace jamin {

inline void Plot(const std::vector<Sample> &samples,const Parameters &p,const std::string &dir) {
    const int ink=TColor::GetColor("#162E46"), muted=TColor::GetColor("#435971");
    const int blue=TColor::GetColor("#1959BA"), red=TColor::GetColor("#C34421");
    const int teal=TColor::GetColor("#00776C");
    TCanvas canvas("scan_canvas","Jamin interferometer",1300,960);
    canvas.SetCanvasSize(1300,960);
    canvas.SetFillColor(kWhite);
    TLatex label;
    label.SetNDC();
    label.SetTextFont(63); label.SetTextSize(32); label.SetTextColor(ink);
    label.DrawLatex(0.11,0.941,"Jamin interferometer   /   Uniform wavelength scan");
    label.SetTextFont(43); label.SetTextSize(22); label.SetTextColor(muted);
    label.DrawLatex(0.11,0.898,Form("BSE2 yaw  %+.2f #murad      Gap  %.0f #mum      Incidence  %.2f#circ      Refraction off",
                                  p.yaw2Urad,p.gapUm,p.incidentDeg));

    auto panel=[&](const char *name,double bottom,double top,double lo,double hi,
                   const char *title,bool last) {
        canvas.cd();
        auto pad=new TPad(name,name,0.,bottom,1.,top);
        pad->SetFillColor(kWhite);
        pad->SetMargin(0.11,0.05,last?0.26:0.08,0.085);
        pad->SetGridy(); pad->SetTicks(1,1); pad->Draw(); pad->cd();
        auto frame=pad->DrawFrame(p.lambdaMinNm,lo,p.lambdaMaxNm,hi);
        auto ax=frame->GetXaxis(), ay=frame->GetYaxis();
        for (auto axis : {ax,ay}) {
            axis->SetTitleFont(43); axis->SetTitleSize(22);
            axis->SetLabelFont(43); axis->SetLabelSize(19);
            axis->SetAxisColor(muted); axis->SetLabelColor(muted); axis->SetTitleColor(ink);
        }
        ax->SetNdivisions(508); ay->SetNdivisions(505);
        ay->SetTitle(title); ay->SetTitleOffset(1.45);
        if (last) { ax->SetTitle("Wavelength  #lambda  [nm]"); ax->SetTitleOffset(1.4); }
        else ax->SetLabelSize(0.);
    };
    auto curve=[&](const char *name,double Sample::*field,int color,int style) {
        auto graph=new TGraph(int(samples.size()));
        graph->SetName(name);
        for (size_t i=0;i<samples.size();++i)
            graph->SetPoint(i,samples[i].lambdaNm,samples[i].*field);
        graph->SetLineColor(color); graph->SetLineWidth(3); graph->SetLineStyle(style);
        graph->Draw("L SAME");
        graph->Write();
        return graph;
    };
    const auto &s=samples.front();
    const double span=std::max(1.,std::abs(s.opdNm));
    panel("opd",0.635,0.873,std::min(0.,s.opdNm)-0.22*span,
          std::max(0.,s.opdNm)+0.45*span,"#DeltaL  [nm]",false);
    curve("opd_nm",&Sample::opdNm,teal,1);
    label.SetTextColor(teal);
    label.DrawLatex(0.13,0.77,Form("Central ray   #DeltaL = %.6f nm",std::abs(s.opdNm)<1.e-6?0.:s.opdNm));
    const double a=s.phaseRad,b=samples.back().phaseRad;
    const double margin=std::max(0.5,0.12*std::abs(a-b));
    panel("phase",0.385,0.635,std::min(a,b)-margin,std::max(a,b)+margin,
          "#Delta#phi  [rad]",false);
    curve("phase_rad",&Sample::phaseRad,ink,1);
    panel("fringes",0.015,0.385,-0.06,1.25,"Paired fraction",true);
    auto o=curve("O_fraction",&Sample::o,blue,1);
    auto h=curve("H_fraction",&Sample::h,red,2);
    TLegend legend(0.13,0.80,0.47,0.90);
    legend.SetFillStyle(0); legend.SetBorderSize(0); legend.SetNColumns(2);
    legend.SetTextFont(43); legend.SetTextSize(20);
    legend.AddEntry(o,"O beam","l"); legend.AddEntry(h,"H beam","l"); legend.DrawClone();
    label.SetTextColor(muted); label.SetTextSize(19);
    label.DrawLatex(0.59,0.825,"Ideal overlap   /   paired paths only");
    canvas.cd();
    canvas.SaveAs((dir+"/path_difference.png").c_str());
    canvas.Write();
}

} // namespace jamin
