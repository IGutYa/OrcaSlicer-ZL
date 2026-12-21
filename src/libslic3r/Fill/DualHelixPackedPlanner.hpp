#pragma once
// ZL R9: experimental continuous, single-bead packed round infill.
// Both helix slopes occur in each layer, but they are assigned to successive
// radial bands instead of extruding two overlapping independent families.
#include "DualHelixGeometry.hpp"
#include <cstddef>
#include <stdexcept>

namespace Slic3r::DualHelix::Packed {
struct Plan {
    Ring path;
    double length=0.;
    int bands=0;
    int max_starts=0;
};

inline Plan plan(const Layout& layout,double z,double radius,double spacing,
                 std::size_t layer_id,double band_factor=.22,
                 double min_band_width=4.,double margin=.35)
{
    if(!std::isfinite(radius)||!std::isfinite(spacing)||!std::isfinite(layout.q)||
       !std::isfinite(layout.k)||!std::isfinite(layout.spine)||!std::isfinite(z)||
       radius<4.*spacing||spacing<=0.||radius/spacing>600.)
        throw std::runtime_error("Packed Dual Helix: unsupported diameter");
    const double outer=radius-spacing; // reserve the final rim pass
    const double q=layout.q;
    const double step=std::min(.12,.25*spacing);
    const int first_hand=(layer_id&1)?-1:1;
    const double core=std::clamp(layout.spine,spacing,outer);
    Plan result;
    auto append=[&](XY p){
        if(!std::isfinite(p.x)||!std::isfinite(p.y))
            throw std::runtime_error("Packed Dual Helix: non-finite point");
        if(!result.path.empty()){
            const auto prev=result.path.back();
            const double d=std::hypot(p.x-prev.x,p.y-prev.y);
            if(d<1e-7)return;
            result.length+=d;
        }
        if(result.path.size()>=400000)
            throw std::runtime_error("Packed Dual Helix: point budget exceeded");
        result.path.push_back(p);
    };
    auto samples=[&](double length,double angle){
        const double n=std::ceil(std::max(length/step,std::abs(angle)/.04));
        if(!std::isfinite(n)||n>400000)
            throw std::runtime_error("Packed Dual Helix: sample budget exceeded");
        return std::max(1,int(n));
    };
    double ang=std::remainder(first_hand*layout.k*z+.5*layout.phase,2*pi);
    const double core_r=core-.5*spacing;
    const double a0=ang;
    const double twist=first_hand*2*pi*core_r/spacing;
    const int nc=samples(core_r*(1.+std::abs(twist)),twist);
    for(int i=0;i<=nc;++i){
        const double t=double(i)/nc;
        append(polar(core_r*t,a0+twist*t));
    }
    ang+=twist;
    double lo=core;
    double rr=core_r;
    // The required number of starts depends on radius. A fixed count packs
    // the root too tightly and leaves gaps at the rim; vary it per band.
    while(lo<outer-1e-7){
        const double remaining=outer-lo;
        double band=std::min(remaining,std::max(min_band_width*spacing,
                     band_factor*lo*(1.+q*q*lo*lo)));
        // Avoid a very narrow final annulus with poor turn geometry.
        if(remaining-band<min_band_width*spacing)band=remaining;
        const double hi=lo+band;
        const double a=std::min(lo+margin*spacing,.5*(lo+hi));
        const double b=std::max(hi-margin*spacing,.5*(lo+hi));
        if(b-a<.1*spacing)throw std::runtime_error("Packed Dual Helix: narrow band");
        const double mid=.5*(a+b);
        const double ideal=2*pi*mid/(spacing*std::hypot(1.,q*mid));
        if(!std::isfinite(ideal)||ideal>1023.)
            throw std::runtime_error("Packed Dual Helix: too many starts");
        const int n=std::max(3,2*int(std::round(.5*(ideal-1.)))+1);
        const int hand=(result.bands&1)?-first_hand:first_hand;
        const double turn=first_hand*2*pi/n;
        for(int j=0;j<n;++j){
            if(j){
                // Connect neighboring spline ends without retracting.
                const int m=samples(rr*std::abs(turn),turn);
                for(int l=1;l<=m;++l)append(polar(rr,ang+turn*double(l)/m));
                ang+=turn;
            }
            const double from=(j&1)?b:a,to=(j&1)?a:b;
            const double da=hand*q*(to-from);
            const int m=samples(std::abs(to-from)*std::hypot(1.,q*b),da);
            for(int l=0;l<=m;++l){
                const double t=double(l)/m;
                append(polar(from+(to-from)*t,ang+da*t));
            }
            ang+=da;rr=to;
        }
        // Odd count ensures the end is on the outer edge of the band.
        ++result.bands;
        result.max_starts=std::max(result.max_starts,n);
        lo=hi;
    }
    // One final rim pass closes the unpaired outer turns and bonds to walls.
    // It is part of the same path, not a separate extrusion.
    rr=radius-.5*spacing;
    const int nr=samples(2*pi*rr,2*pi);
    for(int i=0;i<=nr;++i)
        append(polar(rr,ang+first_hand*2*pi*double(i)/nr));
    if(result.path.size()<3||!std::isfinite(result.length)||result.length<=0.)
        throw std::runtime_error("Packed Dual Helix: empty route");
    return result;
}
}
