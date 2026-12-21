#pragma once
// R7 experimental solid Dual Helix. Join adjacent closed single-bead
// contours by exchanging two short arcs for two transverse bridges.
#include "DualHelixPathPlanner.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>
#include <utility>

namespace Slic3r::DualHelix::Solid {
using Routing::distance;
using Routing::length;
inline Ring densify(const Ring& input,double step)
{
    Ring out;
    if(input.size()<2||step<=0.)return out;
    out.push_back(input.front());
    for(size_t i=1;i<input.size();++i){
        const auto a=input[i-1],b=input[i];
        const int n=std::max(1,int(std::ceil(distance(a,b)/step)));
        for(int j=1;j<=n;++j){
            const double t=double(j)/n;
            XY p{a.x+(b.x-a.x)*t,a.y+(b.y-a.y)*t};
            if(distance(out.back(),p)>1e-9)out.push_back(p);
        }
    }
    return out;
}
inline double cross(XY a,XY b,XY c)
{ return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x); }
inline bool near(XY a,XY b){return distance(a,b)<1e-7;}
inline bool hit(XY a,XY b,XY c,XY d)
{
    // Allow connection at a common endpoint, but reject other intersections.
    if(near(a,c)||near(a,d)||near(b,c)||near(b,d))return false;
    constexpr double eps=1e-8;
    if(std::max(a.x,b.x)<std::min(c.x,d.x)-eps||std::max(c.x,d.x)<std::min(a.x,b.x)-eps||
       std::max(a.y,b.y)<std::min(c.y,d.y)-eps||std::max(c.y,d.y)<std::min(a.y,b.y)-eps)return false;
    const double o1=cross(a,b,c),o2=cross(a,b,d),o3=cross(c,d,a),o4=cross(c,d,b);
    return ((o1>=-eps&&o2<=eps)||(o2>=-eps&&o1<=eps))&&
           ((o3>=-eps&&o4<=eps)||(o4>=-eps&&o3<=eps));
}
struct Cut {size_t end=0;double length=0.;};
inline std::vector<Cut> cuts(const Ring& p,double s)
{
    std::vector<Cut> out(p.size());
    for(size_t i=0;i+1<p.size();++i){
        double d=0.;size_t j=i;
        while(j+1<p.size()-1&&d<.85*s){d+=distance(p[j],p[j+1]);++j;}
        if(d>=.70*s&&d<=1.35*s)out[i]={j,d};
    }
    return out;
}
struct Join {size_t a0,a1,b0,b1;bool reverse;double cost;};
inline bool clear_bridge(XY a,XY b,const Ring& p,size_t cut0,size_t cut1)
{
    for(size_t i=0;i+1<p.size();++i){
        if(i>=cut0&&i<cut1)continue;
        if(hit(a,b,p[i],p[i+1]))return false;
    }
    return true;
}
// Allowed checks the two bridges against the model's printable centerline
// envelope; it may also reject any extra material near a splice.
template<class Allowed>
bool join_cycle(Ring& a,const Ring& b,double s,Allowed allowed)
{
    if(s<=0.||a.size()<5||b.size()<5||!near(a.front(),a.back())||!near(b.front(),b.back())||
       a.size()>250000||b.size()>250000)return false;
    const auto ac=cuts(a,s),bc=cuts(b,s);
    using Key=std::pair<long long,long long>;
    auto key=[&](XY p){return Key{(long long)std::floor(p.x/s),(long long)std::floor(p.y/s)};};
    std::map<Key,std::vector<size_t>> grid;
    for(size_t i=1;i+1<a.size();++i)if(ac[i].end>i)grid[key(a[i])].push_back(i);
    std::vector<Join> best;best.reserve(33);
    auto consider=[&](Join j){
        if(best.size()==32&&j.cost>=best.back().cost)return;
        auto it=std::lower_bound(best.begin(),best.end(),j.cost,[](const Join& v,double c){return v.cost<c;});
        best.insert(it,j);if(best.size()>32)best.pop_back();
    };
    for(size_t j=0;j+1<b.size();++j){
        const size_t j1=bc[j].end;if(j1<=j)continue;
        const auto k=key(b[j]);
        for(int dx=-2;dx<=2;++dx)for(int dy=-2;dy<=2;++dy){
            auto found=grid.find({k.first+dx,k.second+dy});if(found==grid.end())continue;
            for(size_t i:found->second){
                const size_t i1=ac[i].end;
                if(distance(a[i],b[j])>2.6*s)continue;
                const double ax=a[i1].x-a[i].x,ay=a[i1].y-a[i].y;
                const double bx=b[j1].x-b[j].x,by=b[j1].y-b[j].y;
                const double norm=std::hypot(ax,ay)*std::hypot(bx,by);
                if(norm<1e-10||std::abs(ax*bx+ay*by)<.70*norm)continue;
                for(bool rev:{false,true}){
                    const XY start=rev?b[j]:b[j1],end=rev?b[j1]:b[j];
                    const double d0=distance(a[i],start),d1=distance(a[i1],end);
                    if(std::min(d0,d1)<.55*s||std::max(d0,d1)>1.50*s)continue;
                    const double delta=std::abs(d0+d1-ac[i].length-bc[j].length);
                    if(delta>.55*s||hit(a[i],start,end,a[i1]))continue;
                    consider({i,i1,j,j1,rev,delta+std::abs(d0-s)+std::abs(d1-s)});
                }
            }
        }
    }
    for(const auto& j:best){
        const XY start=j.reverse?b[j.b0]:b[j.b1],end=j.reverse?b[j.b1]:b[j.b0];
        if(!clear_bridge(a[j.a0],start,a,j.a0,j.a1)||!clear_bridge(end,a[j.a1],a,j.a0,j.a1)||
           !clear_bridge(a[j.a0],start,b,j.b0,j.b1)||!clear_bridge(end,a[j.a1],b,j.b0,j.b1)||
           !allowed(a[j.a0],start,end,a[j.a1]))continue;
        Ring merged;merged.reserve(a.size()+b.size());
        merged.insert(merged.end(),a.begin(),a.begin()+j.a0+1);
        const size_t n=b.size()-1;
        size_t k=j.reverse?j.b0:j.b1,stop=j.reverse?j.b1:j.b0;
        merged.push_back(b[k]);
        while(k!=stop){
            k=j.reverse?(k+n-1)%n:(k+1)%n;
            merged.push_back(b[k]);
        }
        merged.insert(merged.end(),a.begin()+j.a1,a.end());
        a.swap(merged);return true;
    }
    return false;
}
} // namespace Slic3r::DualHelix::Solid
