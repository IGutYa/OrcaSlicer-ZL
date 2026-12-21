#pragma once
// Dual Helix: independent, millimeter-space geometry and density estimator.
#include <algorithm>
#include <cmath>
#include <vector>
#include <stdexcept>
#include <limits>

namespace Slic3r::DualHelix {
constexpr double pi = 3.14159265358979323846;
constexpr int max_blades_per_hand = 127;
struct XY { double x, y; };
using Ring = std::vector<XY>;
struct Settings {
    int blades = 0;             // 0: choose an odd count from target density
    double angle_deg = 45.;
    double pitch_ratio = 1.618;
    double spine_ratio = .1;    // ratio to reference radius
    double thickness = 0.;      // normal mm; 0: estimate from nominal line width
    double phase_deg = 0.;
    double diameter = 0.;       // reference diameter override; 0: object bounds
    bool inclined = true;
    bool fit_density = true;   // refine thickness after discrete count selection
};
struct Layout {
    double hx, hy, extent, reference, spine, k, q, phase, thickness, estimated_density;
    int blades;
    bool density_limited;
};
inline double angle_span(double hx,double hy,double r)
{
    if (r <= 0.) return 2*pi;
    return 4*std::max(0., std::asin(std::min(1.,hy/r))-
                              std::acos(std::min(1.,hx/r)));
}
inline double estimate(const Layout &g,int n,double t)
{
    // Phase-averaged area of the two periodic angular intervals.
    // Weight rings by their angular intersection with the stable object box.
    // This is an estimate for the box, not a guarantee for a complex section.
    constexpr int bins=512;
    const double dr=g.extent/bins;
    double material=0.,area=0.;
    for(int i=0;i<bins;++i){
        const double r=(i+.5)*dr, w=angle_span(g.hx,g.hy,r)*r*dr;
        const double f=r<=g.spine?1.:
            std::min(1., n*t*std::sqrt(1./(r*r)+g.k*g.k+g.q*g.q)/(2*pi));
        material+=w*(1.-(1.-f)*(1.-f)); area+=w;
    }
    return area>0.?material/area:0.;
}
inline Layout select(const Settings &s,double hx,double hy,double density,double line_width)
{
    if (!(hx>0.&&hy>0.&&line_width>0.&&s.pitch_ratio>0.&&s.spine_ratio>0.&&s.spine_ratio<.5))
        throw std::invalid_argument("Invalid Dual Helix geometry");
    Layout g{};
    g.hx=hx;g.hy=hy;g.extent=std::hypot(hx,hy);
    g.reference=s.diameter>0.?s.diameter*.5:std::max(hx,hy);
    g.spine=std::min(s.spine_ratio*g.reference,.8*std::min(hx,hy));
    g.k=2*pi/(s.pitch_ratio*g.reference);
    const double angle=s.angle_deg*pi/180.;
    g.q=s.inclined?-g.k*std::tan(angle):angle/std::max(.01,g.reference-g.spine);
    g.phase=s.phase_deg*pi/180.;
    const double r=.5*(g.spine+g.extent);
    // Project the nominal line width into the normal direction of the surface.
    const double q2=g.q*g.q*r*r, k2=g.k*g.k*r*r;
    const double nominal=s.thickness>0.?s.thickness:
        line_width*std::sqrt(1.+q2)/std::sqrt(1.+q2+k2);
    density=std::clamp(density,0.,1.);
    g.blades=s.blades==0?3:std::clamp(s.blades|1,3,max_blades_per_hand);
    if(s.blades==0){
        double best=std::numeric_limits<double>::infinity();
        for(int n=3;n<=31;n+=2){
            const double err=std::abs(estimate(g,n,nominal)-density);
            if(err<best){best=err;g.blades=n;}
        }
    }
    g.thickness=nominal;
    if(s.fit_density && s.thickness<=0.){
        // Strength-first density fitting: never thin an automatic blade
        // below the normal thickness corresponding to one nominal bead.
        // If even the minimum odd spline count exceeds the requested
        // density, report that limitation instead of weakening the blade.
        // An explicit positive thickness remains authoritative.
        double lo=nominal,hi=std::max(nominal,2.*line_width);
        // Expand the search instead of capping the blade at two line widths.
        // At this bound even one family can saturate the widest reference ring.
        const double max_t=std::max(hi,2*pi/(g.blades*std::sqrt(
            1./(g.extent*g.extent)+g.k*g.k+g.q*g.q)));
        while(hi<max_t&&estimate(g,g.blades,hi)<density)
            hi=std::min(max_t,hi*2.);
        if(estimate(g,g.blades,lo)>=density)g.thickness=lo;
        else if(estimate(g,g.blades,hi)<=density)g.thickness=hi;
        else{
            for(int i=0;i<24;++i){
                const double mid=(lo+hi)*.5;
                if(estimate(g,g.blades,mid)<density)lo=mid;else hi=mid;
            }
            g.thickness=(lo+hi)*.5;
        }
    }
    g.estimated_density=estimate(g,g.blades,g.thickness);
    g.density_limited=std::abs(g.estimated_density-density)>.01;
    return g;
}
inline double theta(const Layout &g,double r,double z,int hand,int blade)
{
    return 2*pi*blade/g.blades + hand*(g.k*z+g.q*(r-g.spine))+(hand<0?g.phase:0.);
}
inline XY polar(double r,double a){return {r*std::cos(a),r*std::sin(a)};}
inline int steps(const Layout &g)
{
    // Bound arc angle and chord length; cap for pathological user dimensions.
    return std::clamp(int(std::ceil(std::max(g.extent/.22,
                      std::abs(g.q)*g.extent/.035))),40,8192);
}
inline Ring circle(double r)
{
    Ring p;const int n=std::clamp(int(std::ceil(2*pi*r/.15)),48,1024);
    p.reserve(n);for(int i=0;i<n;++i)p.push_back(polar(r,2*pi*i/n));return p;
}
inline Ring centerline(const Layout &g,double z,int hand,int blade)
{
    Ring p;const int n=steps(g);p.reserve(n+1);
    for(int i=0;i<=n;++i){const double r=g.spine+(g.extent-g.spine)*i/n;p.push_back(polar(r,theta(g,r,z,hand,blade)));}
    return p;
}
inline Ring ribbon(const Layout &g,double z,int hand,int blade)
{
    // Angular halfwidth follows the same first-order normal-distance field
    // used in the approved Python model. The root overlaps the spine.
    const double root=.65*g.spine,tip=g.extent+.02;
    const int n=steps(g);Ring p;p.reserve(2*n+2);
    auto point=[&](int i,int side){
        const double r=root+(tip-root)*i/n;
        const double half=std::min(pi/g.blades*1.01,
              .5*g.thickness*std::sqrt(1./(r*r)+g.k*g.k+g.q*g.q));
        return polar(r,theta(g,r,z,hand,blade)+side*half);
    };
    for(int i=0;i<=n;++i)p.push_back(point(i,-1));
    for(int i=n;i>=0;--i)p.push_back(point(i,1));
    return p;
}
inline std::vector<Ring> mask(const Layout &g,double z)
{
    std::vector<Ring> p; p.reserve(1+2*g.blades);
    p.push_back(circle(g.spine));
    for(int hand:{1,-1})for(int b=0;b<g.blades;++b)p.push_back(ribbon(g,z,hand,b));
    return p;
}
}
