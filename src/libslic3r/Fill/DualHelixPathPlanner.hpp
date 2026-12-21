#pragma once
// ZL Dual Helix r2: closed, edge-exact routing for simple circular infill domains.
// Standalone geometry; no Orca GUI or extrusion dependencies.
#include "DualHelixGeometry.hpp"
#include <cstddef>
#include <map>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace Slic3r::DualHelix::Routing {
struct Node { XY p; std::vector<size_t> edges; };
struct Edge { size_t a,b; Ring points; int kind; }; // 0 blade, 1 rim, 2 root, 3 core
struct Route {
    Ring path;
    std::vector<Node> nodes;
    std::vector<Edge> edges;
    std::vector<size_t> order;
    std::vector<bool> reversed;
    double length=0.;
    double rim_length=0.;
    double core_length=0.;
};
inline double distance(XY a, XY b) { return std::hypot(a.x-b.x,a.y-b.y); }
inline double length(const Ring& ps) {
    double d=0.; for(size_t i=1;i<ps.size();++i) d+=distance(ps[i-1],ps[i]); return d;
}
inline double wrap(double a) {
    a=std::fmod(a,2*pi);return a<0.?a+2*pi:a;
}
inline double dot_turn(XY a,XY b,XY c,XY d) {
    const double ax=b.x-a.x,ay=b.y-a.y,bx=d.x-c.x,by=d.y-c.y;
    const double norm=std::hypot(ax,ay)*std::hypot(bx,by);
    return norm>1e-15?(ax*bx+ay*by)/norm:-2.;
}
class Graph {
public:
    Route r;
    size_t node(XY p) {
        // Quantization is only for junction identity, not for the sampled paths.
        // Neighbour bins are searched so crossing points cannot split due to rounding.
        constexpr double tol=1e-6;
        const auto x=std::llround(p.x/tol), y=std::llround(p.y/tol);
        for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy) {
            auto it=m.find({x+dx,y+dy});
            if(it!=m.end()&&distance(r.nodes[it->second].p,p)<=2*tol)return it->second;
        }
        const size_t id=r.nodes.size();r.nodes.push_back({p,{}});m[{x,y}]=id;return id;
    }
    void edge(size_t a,size_t b,Ring p,int kind) {
        if(p.size()<2)return;
        p.front()=r.nodes[a].p;p.back()=r.nodes[b].p;
        const double d=length(p);
        if(d<1e-7)return;
        const size_t id=r.edges.size();r.edges.push_back({a,b,std::move(p),kind});
        r.nodes[a].edges.push_back(id);r.nodes[b].edges.push_back(id);
        r.length+=d;if(kind==1)r.rim_length+=d;if(kind>=2)r.core_length+=d;
    }
private:
    std::map<std::pair<long long,long long>,size_t> m;
};
inline Ring arc(double radius,double a,double b,double step) {
    const int n=std::max(1,int(std::ceil(radius*std::abs(b-a)/step)));
    Ring p; p.reserve(n+1);for(int i=0;i<=n;++i)p.push_back(polar(radius,a+(b-a)*i/n));return p;
}
struct End { double angle; size_t node; };
inline void pair_ends(Graph& g,std::vector<End> ends,double radius,double step,int kind) {
    std::sort(ends.begin(),ends.end(),[](End a,End b){return a.angle<b.angle;});
    const size_t n=ends.size();
    if(n==0||n%2)throw std::runtime_error("Odd number of boundary endpoints");
    // Pair adjacent endpoints via the shorter of two alternating arc sets.
    auto angle_gap=[&](size_t i) {
        return ends[(i+1)%n].angle-ends[i%n].angle+(i%n==n-1?2*pi:0.);
    };
    double cost[2]={0.,0.};
    for(size_t j=0;j<n;++j)cost[j%2]+=angle_gap(j);
    const size_t start=cost[1]+1e-10<cost[0]?1:0;
    for(size_t k=0;k<n;k+=2) {
        size_t i=(start+k)%n,j=(i+1)%n;
        const double a=ends[i].angle,gap=angle_gap(i);
        if(ends[i].node==ends[j].node&&gap<1e-6)continue;
        g.edge(ends[i].node,ends[j].node,arc(radius,a,a+gap,step),kind);
    }
}
inline Ring core_spiral(double radius,double a,double spacing,double step) {
    // A closed in-and-out double spiral, nominal radial separation = spacing.
    // It is inserted as a loop at a root node (does not create extra odd nodes).
    // The root radius is the outer core bead centerline, not the solid radius.
    if(radius<=spacing*1.05)return arc(radius,a,a+2*pi,step);
    const double tend=pi*(radius-spacing)/spacing;
    const int n=std::max(12,int(std::ceil(radius*tend/step)));
    Ring p;p.reserve(2*n+4);
    for(int i=0;i<=n;++i) {
        double t=tend*i/n;
        p.push_back(polar(radius-spacing*t/pi,a+t));
    }
    // A smooth U-turn is not guaranteed at the center; no segment is retraced.
    for(int i=n;i>=0;--i) {
        double t=tend*i/n;
        p.push_back(polar(std::max(0.,radius-spacing-spacing*t/pi),a+t));
    }
    p.push_back(p.front());return p;
}
inline Route plan(const Layout& l,double z,double outer,double bead,double phase_step=0.12) {
    if(!(bead>0.&&outer>l.spine+bead&&l.spine>bead*.60&&std::abs(l.q)>1e-8&&
         l.blades>=3&&l.blades<=31&&l.blades%2))
        throw std::runtime_error("Unsupported circular Dual Helix layout");
    const double inner=l.spine-bead*.5;
    const double step=std::max(.035,std::min(phase_step,bead*.30));
    const int n=l.blades;
    // At every r where 2*(k*z+q*(r-spine)) - phase is a multiple
    // of 2*pi/n, ALL opposite-family intersections are exact.
    // Split both blade families at these analytic radii, not polyline estimates.
    const auto crossing_value=[&](double r) {
        return (2*(l.k*z+l.q*(r-l.spine))-l.phase)*n/(2*pi);
    };
    const double v0=crossing_value(inner),v1=crossing_value(outer);
    const long long low=(long long)std::ceil(std::min(v0,v1)-1e-9);
    const long long high=(long long)std::floor(std::max(v0,v1)+1e-9);
    if(high-low>250||n>15)throw std::runtime_error("Too many junctions for cylinder beta");
    std::vector<double> rr{inner,outer};
    for(long long v=low;v<=high;++v) {
        double r=l.spine+(pi*double(v)/n+.5*l.phase-l.k*z)/l.q;
        if(r>inner+1e-7&&r<outer-1e-7)rr.push_back(r);
    }
    std::sort(rr.begin(),rr.end());
    Graph g;std::vector<End> roots,tips;
    for(int h:{1,-1})for(int b=0;b<n;++b) {
        auto point=[&](double r){return polar(r,theta(l,r,z,h,b));};
        size_t a=g.node(point(rr.front()));
        roots.push_back({wrap(theta(l,inner,z,h,b)),a});
        for(size_t j=1;j<rr.size();++j) {
            const double ra=rr[j-1],rb=rr[j];
            size_t c=g.node(point(rb));
            int count=std::max(1,int(std::ceil((rb-ra)*std::sqrt(1+(l.q*rb)*(l.q*rb))/step)));
            Ring p;p.reserve(count+1);
            for(int k=0;k<=count;++k)p.push_back(point(ra+(rb-ra)*k/count));
            g.edge(a,c,std::move(p),0);a=c;
        }
        tips.push_back({wrap(theta(l,outer,z,h,b)),a});
    }
    pair_ends(g,tips,outer,step,1);
    pair_ends(g,roots,inner,step,2);
    // Connect the core fill to the blade graph without a travel or retraction.
    g.edge(roots.front().node,roots.front().node,
           core_spiral(inner,roots.front().angle,bead*.90,step),3);
    for(const auto& v:g.r.nodes)if(v.edges.size()%2)
        throw std::runtime_error("Odd graph vertex: cannot form closed route");

    // Hierholzer traversal; tangent preference at junctions. Later cycle
    // splicing may alter local turn quality, but never omit or repeat an edge.
    struct Move {size_t e;bool rev;};
    struct State {size_t node;Move in;};
    const size_t none=std::numeric_limits<size_t>::max();
    std::vector<bool> used(g.r.edges.size(),false);
    std::vector<State> stack{{tips.front().node,{none,false}}};
    std::vector<Move> reversed_walk;
    while(!stack.empty()) {
        const State s=stack.back();
        size_t best=none;bool brev=false;double score=-3.;
        for(size_t e:g.r.nodes[s.node].edges)if(!used[e]) {
            const auto& edge=g.r.edges[e];const bool rev=edge.a!=s.node;
            double val=0.;
            if(s.in.e!=none) {
                const Ring& a=g.r.edges[s.in.e].points;const Ring& b=edge.points;
                XY a0=s.in.rev?a[1]:a[a.size()-2],a1=s.in.rev?a.front():a.back();
                XY b0=rev?b.back():b.front(),b1=rev?b[b.size()-2]:b[1];
                val=dot_turn(a0,a1,b0,b1);
            }
            if(best==none||val>score){best=e;brev=rev;score=val;}
        }
        if(best==none){
            if(s.in.e!=none)reversed_walk.push_back(s.in);
            stack.pop_back();continue;
        }
        used[best]=true;const auto&e=g.r.edges[best];
        stack.push_back({brev?e.a:e.b,{best,brev}});
    }
    if(reversed_walk.size()!=g.r.edges.size())throw std::runtime_error("Disconnected routing graph");
    std::reverse(reversed_walk.begin(),reversed_walk.end());
    size_t at=tips.front().node;
    g.r.path.push_back(g.r.nodes[at].p);
    for(auto move:reversed_walk) {
        const auto& e=g.r.edges[move.e];
        if(at!=(move.rev?e.b:e.a))throw std::runtime_error("Broken route");
        at=move.rev?e.a:e.b;
        g.r.order.push_back(move.e);g.r.reversed.push_back(move.rev);
        if(move.rev){for(size_t j=e.points.size()-1;j>0;--j)g.r.path.push_back(e.points[j-1]);}
        else{for(size_t j=1;j<e.points.size();++j)g.r.path.push_back(e.points[j]);}
    }
    if(at!=tips.front().node||distance(g.r.path.front(),g.r.path.back())>1e-9)
        throw std::runtime_error("Route is not closed");
    return std::move(g.r);
}
}
