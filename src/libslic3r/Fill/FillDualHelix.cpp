#include "FillDualHelix.hpp"
#include "DualHelixGeometry.hpp"
#include "DualHelixPathPlanner.hpp"
#include "DualHelixSolidPlanner.hpp"
#include "FillConcentricInternal.hpp"
#include "../ClipperUtils.hpp"
#include "../Surface.hpp"
#include "../ExtrusionEntity.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../ShortestPath.hpp"
#include <boost/log/trivial.hpp>
#include <memory>
#include <limits>
#include <cmath>
#include <utility>
#include <algorithm>

namespace Slic3r {
namespace {
DualHelix::Settings options(const FillParams& p)
{
    DualHelix::Settings s;
    if (p.config) {
        const auto& c=*p.config;
        s.blades=c.dual_helix_blades.value;
        s.angle_deg=c.dual_helix_angle.value;
        s.pitch_ratio=c.dual_helix_pitch_ratio.value;
        s.spine_ratio=c.dual_helix_spine_ratio.value/100.;
        s.thickness=c.dual_helix_thickness.value;
        s.phase_deg=c.dual_helix_phase.value;
        s.diameter=c.dual_helix_diameter.value;
        s.inclined=c.dual_helix_inclined.value;
        s.fit_density=c.dual_helix_fit_density.value;
    }
    return s;
}
struct SliceLayout {
    DualHelix::Layout layout;
    Point center;
};
SliceLayout layout_for(const Fill& f,const FillParams& p,const ExPolygon& ex)
{
    BoundingBox bb=f.bounding_box;
    if (bb.min.x()>=bb.max.x() || bb.min.y()>=bb.max.y())
        bb=ex.contour.bounding_box();
    const Point sz=bb.size();
    return {DualHelix::select(options(p),std::max(.01,unscale<double>(sz.x())*.5),
        std::max(.01,unscale<double>(sz.y())*.5),p.density,
        std::max(.05,double(p.flow.width()))),bb.center()};
}
Points convert(const DualHelix::Ring& ring,const Point& c)
{
    Points points;points.reserve(ring.size());
    for(const auto& p:ring) {
        Point q(c.x()+coord_t(std::llround(scale_(p.x))),c.y()+coord_t(std::llround(scale_(p.y))));
        if(points.empty()||points.back()!=q)points.push_back(q);
    }
    return points;
}

// Use the exact circular graph only for a single, essentially circular region
// centered on the stable object axis. Every other shape retains the V1 mask
// router. Use the minimum distance to a contour edge, not its vertex radius,
// so a polygonal cylinder is never crossed by a rim chord.
double circular_radius(const ExPolygon& ex,const Point& center)
{
    const auto& ps=ex.contour.points;
    if(!ex.holes.empty()||ps.size()<16||!ex.contains(center))return 0.;
    double inner=std::numeric_limits<double>::infinity(),outer=0.;
    for(size_t i=0;i<ps.size();++i){
        const auto a=ps[i]-center,b=ps[(i+1)%ps.size()]-center;
        const double ax=unscale<double>(a.x()),ay=unscale<double>(a.y());
        const double bx=unscale<double>(b.x()),by=unscale<double>(b.y());
        const double dx=bx-ax,dy=by-ay,d2=dx*dx+dy*dy;
        const double t=d2>0.?std::clamp(-(ax*dx+ay*dy)/d2,0.,1.):0.;
        inner=std::min(inner,std::hypot(ax+t*dx,ay+t*dy));
        outer=std::max(outer,std::hypot(ax,ay));
    }
    return outer-inner<=std::max(.10,.018*outer)?inner:0.;
}

struct RoundRoute {
    Polyline line;
    Flow flow;
    bool thick=false;
    double path_length=0.;
};
bool round_route(const SliceLayout& sl,const ExPolygon& ex,const FillParams& p,
    double zh,RoundRoute& out)
{
    if(p.extrusion_role!=erInternalInfill||p.density<=0.||p.density>=1.)return false;
    const double radius=circular_radius(ex,sl.center);
    const double nominal=p.flow.width(),spacing=p.flow.spacing();
    if(radius<=0.||nominal<=0.||spacing<=0.)return false;
    // Project normal blade thickness to transverse printable width. Thick blades
    // keep the full unioned mask; the nominal-width backbone only reserves a
    // connected central strand, never replacing the surrounding solid material.
    const double qr=sl.layout.q*radius,kr=sl.layout.k*radius;
    const double wanted=sl.layout.thickness*std::sqrt((1.+qr*qr+kr*kr)/(1.+qr*qr));
    out.thick=wanted>1.20*nominal;
    Flow flow=p.flow;
    if(!out.thick){
        // R6: full nominal single-bead blade. Never narrow the bead to
        // meet a requested percentage, and never change its width with
        // layer phase or the length of the closed Euler route.
        // Local transverse movement per layer is dz*k*r/sqrt(1+(q*r)^2).
        // Aim for at least 50% projected bead overlap where achievable
        // within the existing 20% maximum single-bead spacing increase.
        const double dz=std::max(0.,double(p.layer_height));
        const double shift=dz*std::abs(kr)/std::hypot(1.,qr);
        const double chosen=std::clamp(
            spacing+std::max({nominal,wanted,2.*shift})-nominal,
            spacing,1.20*spacing);
        if(chosen>spacing+1e-7)flow=p.flow.with_spacing(float(chosen));
    }
    try {
        // Density is controlled by the odd spline count and (when required)
        // thicker blades, not by starving the single-bead route.
        const double outer=radius-.5*flow.width();
        DualHelix::Routing::Route r=DualHelix::Routing::plan(sl.layout,zh,outer,flow.width());
        out.flow=flow;
        out.line.points=convert(r.path,sl.center);
        out.path_length=r.length;
        return out.line.points.size()>=4&&out.line.points.front()==out.line.points.back();
    } catch(const std::runtime_error&) {
        // Unsupported/pathological layout: retain the full geometric mask.
        return false;
    }
}

// R5: optimize travel between existing paths without altering the fused web,
// the extrusion paths, or their flow. Keep boundary -> hatch -> gap-fill
// phases separate so the stitch material is deposited against its boundaries.
double internal_travel_mm(const ExtrusionEntitiesPtr& paths)
{
    double travel=0.;
    for(size_t i=1;i<paths.size();++i){
        const Point a=paths[i-1]->last_point(),b=paths[i]->first_point();
        travel+=std::hypot(double(a.x())-double(b.x()),double(a.y())-double(b.y()));
    }
    return unscale<double>(travel);
}
bool optimize_stitch_phase(ExtrusionEntityCollection& candidate,size_t begin,size_t end)
{
    if(begin>=end)return true;
    // The candidate owns the paths; the temporary vector is only a view.
    ExtrusionEntitiesPtr phase(candidate.entities.begin()+begin,candidate.entities.begin()+end);
    const Point from=candidate.entities[begin-1]->last_point();
    // Native refined shortest path (constrained reversals, local search).
    chain_and_reorder_extrusion_entities(phase,from);
    // Native chaining may reject invalid entities. Never drop material:
    // discard the candidate if it did not retain every leaf.
    if(phase.size()!=end-begin)return false;
    std::copy(phase.begin(),phase.end(),candidate.entities.begin()+begin);
    return true;
}
void optimize_stitch_travel(ExtrusionEntityCollection& stitched,size_t boundary_end,
    size_t hatch_end,size_t layer_id)
{
    const size_t n=stitched.entities.size();
    if(n<2||boundary_end<1||boundary_end>hatch_end||hatch_end>n)return;
    const double before=internal_travel_mm(stitched.entities);
    // Work on cloned entities so a failed or worse ordering cannot disturb
    // the original route. Keep the first boundary path fixed as the entry.
    ExtrusionEntityCollection candidate(stitched);
    if(!optimize_stitch_phase(candidate,1,boundary_end)||
       !optimize_stitch_phase(candidate,boundary_end,hatch_end)||
       !optimize_stitch_phase(candidate,hatch_end,n))return;
    const double after=internal_travel_mm(candidate.entities);
    const double volume=stitched.total_volume();
    const double candidate_volume=candidate.total_volume();
    // Only accept a strictly shorter internal nozzle-distance estimate and
    // the same total extruded volume. No added connectors or flow changes.
    if(candidate.entities.size()==n && std::isfinite(after) &&
       after+.001<before &&
       std::abs(candidate_volume-volume)<=1e-7*std::max(1.,std::abs(volume))){
        stitched.swap(candidate);
        BOOST_LOG_TRIVIAL(debug)<<"ZL R5 stitch travel layer "<<layer_id
            <<": "<<before<<" -> "<<after<<" mm";
    }
}

// R7: full density, with the single-bead Dual Helix retained as a seed.
// Offset the uncovered cells at nominal spacing; splice neighboring closed
// single-bead contours when the bridges fit safely. Any leftover gaps are
// printed by the existing Arachne cleanup, so continuity never takes
// precedence over material coverage.
DualHelix::Ring ring_mm(const Polygon& polygon,const Point& center)
{
    DualHelix::Ring ring;
    ring.reserve(polygon.points.size()+1);
    for(const auto& pt:polygon.points)
        ring.push_back({unscale<double>(pt.x()-center.x()),unscale<double>(pt.y()-center.y())});
    if(!ring.empty())ring.push_back(ring.front());
    return ring;
}
void append_solid_gaps(const Fill& source,const Surface& surface,const FillParams& p,
    ExPolygons gaps,ExtrusionEntityCollection& result)
{
    if(gaps.empty())return;
    FillConcentricInternal cleanup;
    cleanup.print_config=source.print_config;
    cleanup.print_object_config=source.print_object_config;
    cleanup.spacing=p.flow.spacing();
    cleanup.z=source.z;
    cleanup.layer_id=source.layer_id;
    cleanup.loop_clipping=0;
    cleanup.overlap=0.;
    cleanup.no_overlap_expolygons=std::move(gaps);
    FillParams fill=p;fill.density=1.f;fill.use_arachne=true;
    ExtrusionEntityCollection extra;
    cleanup.fill_surface_extrusion(&surface,fill,extra.entities);
    auto flat=extra.flatten(false);
    result.append(std::move(flat.entities));
}
bool fill_solid_dual_helix(const Fill& source,const Surface& surface,const FillParams& p,
    ExtrusionEntitiesPtr& out,bool continuous=false,double pitch_factor=.97)
{
    const double spacing=p.flow.spacing(),width=p.flow.width();
    if(spacing<=0.||width<=0.)return false;
    // Do not use density=1 to select 31 starts and an already solid mask.
    // Default to three starts per hand in solid mode unless explicitly set.
    auto settings=options(p);
    if(settings.blades==0)settings.blades=3;
    settings.thickness=0.;settings.fit_density=false;
    FillParams sparse=p;sparse.density=.15f;
    auto sl=layout_for(source,sparse,surface.expolygon);
    sl.layout=DualHelix::select(settings,sl.layout.hx,sl.layout.hy,.15,width);
    const double zh=source.z-.5*p.layer_height;
    const auto target=ExPolygons{surface.expolygon};
    const auto envelope=offset_ex(target,-float(scale_(.5*spacing)));
    auto result=std::make_unique<ExtrusionEntityCollection>();
    result->no_sort=true;
    DualHelix::Ring main;
    const double radius=circular_radius(surface.expolygon,sl.center);
    if(radius>0.){
        try {
            main=DualHelix::Solid::densify(
                DualHelix::Routing::plan(sl.layout,zh,radius-.5*width,width).path,.25*spacing);
        }catch(const std::runtime_error&){}
    }
    if(continuous&&main.size()<4)return false;
    // Determine already covered area for the seed (before splicing).
    if(main.size()>=4){
        Polyline seed;seed.points=convert(main,sl.center);
        Polylines paths;paths.emplace_back(std::move(seed));
        extrusion_entities_append_paths(result->entities,std::move(paths),
            p.extrusion_role,p.flow.mm3_per_mm(),float(width),p.flow.height());
    }else{
        // Noncircular/holed part: generate the unioned thin helix web first.
        // The circular Euler route is not safe for arbitrary part boundaries.
        Polygons rings;
        for(const auto& ring:DualHelix::mask(sl.layout,zh)){
            Polygon poly;poly.points=convert(ring,sl.center);
            if(poly.points.size()<3)continue;
            poly.make_counter_clockwise();rings.emplace_back(std::move(poly));
        }
        append_solid_gaps(source,surface,p,intersection_ex(union_ex(rings),target),*result);
    }
    auto remaining=result->empty()?target:diff_ex(target,union_ex(result->polygons_covered_by_spacing(10)));
    const bool circular_seed=!main.empty()&&!result->empty();
    if(circular_seed)result->clear(); // seed will be emitted after cycle joining
    std::vector<DualHelix::Ring> separate;
    size_t joined=0;
    auto allowed=[&](DualHelix::XY a,DualHelix::XY b,DualHelix::XY c,DualHelix::XY d){
        for(const auto& segment:{DualHelix::Ring{a,b},DualHelix::Ring{c,d}}){
            Polyline line;line.points=convert(segment,sl.center);
            if(line.points.size()<2)return false;
            double clipped=0.;
            for(const auto& piece:intersection_pl(Polylines{line},envelope))clipped+=piece.length();
            if(clipped+scale_(.001)<line.length())return false;
        }
        return true;
    };
    // Each inward pass is a separate nominal-width curve until spliced.
    const double contour_spacing=continuous?pitch_factor*spacing:spacing;
    auto inset=offset_ex(remaining,-float(scale_(.5*contour_spacing)));
    for(size_t iter=0;!inset.empty()&&iter<4096;++iter){
        for(const auto& region:inset){
            for(const auto& poly:to_polygons(region)){
                if(poly.points.size()<3)continue;
                auto loop=DualHelix::Solid::densify(ring_mm(poly,sl.center),.25*spacing);
                if(loop.size()<4||DualHelix::Routing::length(loop)<2.*spacing)continue;
                if(circular_seed&&DualHelix::Solid::join_cycle(main,loop,spacing,allowed)){
                    ++joined;continue;
                }
                // Try the newest independent cycle before starting another.
                if(!separate.empty()&&DualHelix::Solid::join_cycle(separate.back(),loop,spacing,allowed)){
                    ++joined;continue;
                }
                separate.emplace_back(std::move(loop));
            }
        }
        inset=offset_ex(inset,-float(scale_(contour_spacing)));
    }
    if(continuous&&circular_seed&&!separate.empty()){
        // Final global retry: an adjacent contour may have been added after
        // the first attempt. Do not create long extruded jump connections.
        constexpr int max_passes=3;
        for(int pass=0;pass<max_passes&&!separate.empty();++pass){
            bool progress=false;
            for(size_t i=0;i<separate.size();){
                if(DualHelix::Solid::join_cycle(main,separate[i],spacing,allowed)){
                    separate.erase(separate.begin()+i);++joined;progress=true;
                }else ++i;
            }
            if(!progress)break;
        }
    }
    Polylines paths;
    if(circular_seed){Polyline line;line.points=convert(main,sl.center);paths.emplace_back(std::move(line));}
    for(const auto& loop:separate){
        Polyline line;line.points=convert(loop,sl.center);
        if(line.points.size()>=2)paths.emplace_back(std::move(line));
    }
    if(continuous){
        // R10: use the *original* R7 crossed helix backbone and contours.
        // When all contours have been spliced, it is a single extrusion loop.
        // The usual Arachne cleanup would introduce many separate paths.
        // Only omit that cleanup when the one-path fill passes these guards.
        if(!circular_seed||!separate.empty()||paths.size()!=1||!result->empty())
            return false;
        const double scaled_area=area(target);
        const double mm_per_unit=unscale<double>(1);
        const double target_area=scaled_area*mm_per_unit*mm_per_unit;
        const double path_length=unscale<double>(paths.front().length());
        if(!(target_area>0.)||!(path_length>0.))return false;
        const double fit=target_area/path_length;
        // Solid target volume = area * layer height. Fit bead spacing to
        // this volume rather than adding extrusion to the same material.
        if(!std::isfinite(fit)||fit<.90*spacing||fit>1.10*spacing)return false;
        const Flow flow=p.flow.with_spacing(float(fit));
        extrusion_entities_append_paths(result->entities,std::move(paths),p.extrusion_role,
            flow.mm3_per_mm(),float(flow.width()),flow.height());
        if(result->entities.size()!=1)return false;
        const auto swept=union_ex(result->polygons_covered_by_width(10));
        const auto voids=diff_ex(target,swept);
        const double coverage=1.-area(voids)/scaled_area;
        // This is experimental near-solid coverage, not a claim of zero
        // porosity. Reject large voids and use the normal solid route.
        const auto broad_voids=offset_ex(voids,-float(scale_(.5*flow.width())));
        const double scaled_s=scale_(spacing);
        const double broad_limit=std::min(.0005*scaled_area,2.*scaled_s*scaled_s);
        if(!std::isfinite(coverage)||coverage<.96||area(broad_voids)>broad_limit)
            return false;
        BOOST_LOG_TRIVIAL(debug)<<"ZL R10 continuous layer "<<source.layer_id
            <<": "<<joined<<" joined loops, one extrusion path, "
            <<path_length<<" mm, footprint coverage "<<coverage
            <<", fitted spacing "<<fit;
        out.push_back(result.release());
        return true;
    }
    extrusion_entities_append_paths(result->entities,std::move(paths),p.extrusion_role,
        p.flow.mm3_per_mm(),float(width),p.flow.height());
    // Recalculate from the ACTUAL spliced paths. Cover any thin tips and
    // unjoined islands with variable-width gap fill rather than leaving voids.
    auto gaps=result->empty()?target:diff_ex(target,union_ex(result->polygons_covered_by_spacing(10)));
    const size_t curves_end=result->entities.size();
    append_solid_gaps(source,surface,p,std::move(gaps),*result);
    if(result->empty())return false;
    if(curves_end>0)optimize_stitch_travel(*result,1,curves_end,source.layer_id);
    BOOST_LOG_TRIVIAL(debug)<<"ZL R7 solid layer "<<source.layer_id
        <<": "<<joined<<" connected loops, "<<separate.size()<<" separate curves, "
        <<result->entities.size()-curves_end<<" cleanup paths";
    out.push_back(result.release());
    return true;
}

// R4 optional stitch mode. Unlike R3, reserve the entire interior of
// each blade for solid hatch, not two narrow slots divided by a centerline.
// The fused web is unchanged. Its hole boundaries enclose the diamond voids.
// Keep R2 available for thin blades and whenever no real hatch fits.
bool solid_blade_zigzag(const Fill& source,const Surface& surface,
    const FillParams& p,const ExPolygons& web,ExtrusionEntitiesPtr& out)
{
    const auto& flow=p.flow;
    const double spacing=flow.spacing();
    if(spacing<=0.)return false;
    const float half=float(scale_(.5*spacing));
    const auto inside=offset_ex(web,-half);
    if(inside.empty())return false;
    auto stitched=std::make_unique<ExtrusionEntityCollection>();
    stitched->no_sort=true;
    Polylines contours;
    for(const auto& region:inside){
        for(const auto& polygon:to_polygons(region)){
            if(polygon.points.size()<3)continue;
            Polyline line;
            line.points=polygon.points;
            line.points.push_back(line.points.front());
            if(line.length()>=2*half)
                contours.emplace_back(std::move(line));
        }
    }
    extrusion_entities_append_paths(stitched->entities,std::move(contours),
        p.extrusion_role,flow.mm3_per_mm(),float(flow.width()),flow.height());
    if(stitched->entities.empty())return false;
    const size_t boundary_end=stitched->entities.size();
    const auto occupied=union_ex(stitched->polygons_covered_by_spacing(10));
    const auto remaining=diff_ex(web,occupied);
    if(remaining.empty())return false;

    // Native solid rectilinear: fill the full blade interior with a
    // connected back-and-forth path. Rotate by 90 degrees each layer.
    std::unique_ptr<Fill> hatch(Fill::new_from_type(ipRectilinear));
    hatch->print_config=source.print_config;
    hatch->print_object_config=source.print_object_config;
    hatch->bounding_box=source.bounding_box;
    hatch->layer_id=source.layer_id;
    hatch->z=source.z;
    hatch->overlap=.10*spacing;
    hatch->angle=float((source.layer_id&1)?3.*DualHelix::pi/4.:DualHelix::pi/4.);
    hatch->fixed_angle=true;
    hatch->link_max_length=0;
    FillParams fill=p;
    fill.pattern=ipRectilinear;
    fill.density=1.f;
    fill.multiline=1;
    fill.monotonic=false;
    fill.use_arachne=false;
    // Center solid passes in each pocket and allow native spacing
    // adjustment rather than missing narrow pockets on a global grid.
    fill.dont_adjust=false;
    fill.anchor_length=1000.f;
    fill.anchor_length_max=1000.f;
    fill.horiz_move=0.f;
    fill.locked_zag=false;
    fill.symmetric_infill_y_axis=false;
    size_t stitch_paths=0;
    double stitch_length=0.;
    for(const auto& region:remaining){
        Surface pocket(surface,region);
        pocket.bridge_angle=-1.;
        hatch->spacing=spacing;
        Polylines paths;
        try{
            paths=hatch->fill_surface(&pocket,fill);
        }catch(const InfillFailedException&){
            continue;
        }
        if(paths.empty())continue;
        const auto hatch_flow=flow.with_spacing(float(hatch->spacing));
        const auto safe=offset_ex(web,-float(scale_(.5*hatch_flow.spacing())));
        if(safe.empty())continue;
        Polylines clipped;
        for(const auto& path:paths){
            if(path.points.size()<2)continue;
            auto fragments=intersection_pl(Polylines{path},safe);
            restore_source_path_order(path,fragments);
            for(auto& fragment:fragments){
                if(fragment.points.size()<2||fragment.length()<half)continue;
                ++stitch_paths;
                stitch_length+=unscale<double>(fragment.length());
                clipped.emplace_back(std::move(fragment));
            }
        }
        extrusion_entities_append_paths(stitched->entities,std::move(clipped),
            p.extrusion_role,hatch_flow.mm3_per_mm(),float(hatch_flow.width()),hatch_flow.height());
    }
    // A geometry that cannot fit any hatch still uses the proven R2 route.
    if(stitch_paths==0)return false;
    const size_t hatch_end=stitched->entities.size();

    // Complete the tips and spine after subtracting all occupied spacing.
    // Flatten leaf paths, as GCode::extrude_infill unwraps only one collection.
    auto gaps=diff_ex(web,union_ex(stitched->polygons_covered_by_spacing(10)));
    if(!gaps.empty()){
        FillConcentricInternal cleanup;
        cleanup.print_config=source.print_config;
        cleanup.print_object_config=source.print_object_config;
        cleanup.spacing=spacing;
        cleanup.z=source.z;
        cleanup.layer_id=source.layer_id;
        cleanup.loop_clipping=0;
        cleanup.overlap=0.;
        cleanup.no_overlap_expolygons=std::move(gaps);
        FillParams gap_fill=p;gap_fill.density=1.f;gap_fill.use_arachne=true;
        ExtrusionEntityCollection extra;
        cleanup.fill_surface_extrusion(&surface,gap_fill,extra.entities);
        auto flat=extra.flatten(false);
        stitched->append(std::move(flat.entities));
    }
    optimize_stitch_travel(*stitched,boundary_end,hatch_end,source.layer_id);
    BOOST_LOG_TRIVIAL(debug)<<"ZL blade stitching layer "<<source.layer_id
        <<": "<<stitch_paths<<" paths, "<<stitch_length<<" mm";
    out.push_back(stitched.release());
    return true;
}
}

void FillDualHelix::fill_surface_extrusion(const Surface* surface,const FillParams& p,ExtrusionEntitiesPtr& out)
{
    if(p.density<=0.||surface->expolygon.empty()||!print_config||!print_object_config)return;
    if(p.full_infill()){
        // Actual bridges keep the established bridge-capable line pattern.
        if(p.extrusion_role==erBridgeInfill||p.extrusion_role==erInternalBridgeInfill){
            std::unique_ptr<Fill> bridge(Fill::new_from_type(ipRectilinear));
            bridge->print_config=print_config;
            bridge->print_object_config=print_object_config;
            bridge->bounding_box=bounding_box;
            bridge->spacing=spacing;bridge->overlap=overlap;bridge->angle=angle;
            bridge->z=z;bridge->layer_id=layer_id;bridge->fixed_angle=fixed_angle;
            bridge->no_overlap_expolygons=no_overlap_expolygons;
            FillParams fill=p;fill.pattern=ipRectilinear;fill.use_arachne=false;
            bridge->fill_surface_extrusion(surface,fill,out);
            return;
        }
        if(p.pattern==ipDualHelixPacked){
            // Reuse the R9 experimental enum/key so existing profiles load.
            // The new route is derived from the original R7 solid structure.
            try {
                if(fill_solid_dual_helix(*this,*surface,p,out,true,.97))return;
                if(fill_solid_dual_helix(*this,*surface,p,out,true,1.0))return;
            }catch(const std::runtime_error&) {
                // Do not offer a broken route in place of the solid pattern.
            }
            BOOST_LOG_TRIVIAL(debug)<<"ZL R10 continuous layer "<<layer_id
                <<": one-path coverage guard failed; using Dual Helix (solid)";
        }
        fill_solid_dual_helix(*this,*surface,p,out);
        return;
    }
    const auto sl=layout_for(*this,p,surface->expolygon);
    const double zh=this->z-.5*p.layer_height;
    Polygons rings;
    for(const auto& ring:DualHelix::mask(sl.layout,zh)){
        Polygon poly;
        poly.points=convert(ring,sl.center);
        if(poly.points.size()<3)continue;
        poly.make_counter_clockwise();
        rings.push_back(std::move(poly));
    }
    // Boolean union before emission ensures intersections and the central spine
    // do not receive independent overlapping extrusion paths.
    ExPolygons web=intersection_ex(union_ex(rings),surface->expolygon);
    if(web.empty())return;
    // Only explicit opt-in selects the full-width stitching route.
    // A thin normal blade cannot reliably hold two boundaries and a hatch.
    if(p.config&&p.config->dual_helix_stitching.value&&
       p.extrusion_role==erInternalInfill&&
       sl.layout.thickness>=2.5*p.flow.spacing()&&
       solid_blade_zigzag(*this,*surface,p,web,out))return;

    // Preserve one exact closed extrusion backbone for circular test parts.
    // For thick ribs (and the solid core) fill the remaining fused geometry
    // after subtracting the backbone's covered spacing. This adds material
    // rather than treating the one-bead route as a limit on blade thickness.
    RoundRoute round{Polyline(),p.flow};
    if(round_route(sl,surface->expolygon,p,zh,round)){
        auto backbone=std::make_unique<ExtrusionEntityCollection>();
        backbone->no_sort=true;
        Polylines paths;paths.emplace_back(std::move(round.line));
        extrusion_entities_append_paths(backbone->entities,std::move(paths),
            p.extrusion_role,round.flow.mm3_per_mm(),float(round.flow.width()),round.flow.height());
        if(!backbone->entities.empty()){
            const auto occupied=union_ex(backbone->polygons_covered_by_spacing(10));
            if(round.thick){
                // Stitching off (or too narrow): keep the original R2 route.
                web=diff_ex(web,occupied);
            }else{
                // Thin mode: complete the solid center if additional printable
                // area remains. Do not fragment the continuous blade backbone.
                Polygon core;core.points=convert(DualHelix::circle(sl.layout.spine),sl.center);
                core.make_counter_clockwise();
                web=diff_ex(intersection_ex(union_ex(Polygons{core}),surface->expolygon),occupied);
            }
            if(!web.empty()){
                FillConcentricInternal residual;
                residual.print_config=this->print_config;
                residual.print_object_config=this->print_object_config;
                residual.spacing=this->spacing;
                residual.z=this->z;
                residual.layer_id=this->layer_id;
                residual.loop_clipping=0;
                residual.overlap=this->overlap;
                residual.no_overlap_expolygons=std::move(web);
                FillParams fill=p;fill.density=1.f;fill.use_arachne=true;
                // GCode::extrude_infill unwraps only one collection level.
                // Keep backbone first and flatten all residual leaf paths in
                // order before appending them to the no-sort collection.
                ExtrusionEntityCollection extra;
                residual.fill_surface_extrusion(surface,fill,extra.entities);
                auto flat=extra.flatten(false);
                backbone->append(std::move(flat.entities));
            }
            BOOST_LOG_TRIVIAL(debug)<<"ZL closed cylinder backbone, layer "<<this->layer_id
                <<", "<<round.path_length<<" mm, thick="<<round.thick
                <<", width="<<round.flow.width();
            out.push_back(backbone.release());
            return;
        }
    }

    // General geometry (including holes or noncircular parts) keeps the V1
    // unioned-mask router, with the corrected unrestricted thickness control.
    FillConcentricInternal router;
    router.print_config=this->print_config;
    router.print_object_config=this->print_object_config;
    router.spacing=this->spacing;
    router.z=this->z;
    router.layer_id=this->layer_id;
    router.loop_clipping=0;
    router.overlap=this->overlap;
    router.no_overlap_expolygons=std::move(web);
    FillParams routed=p;
    routed.density=1.f;
    routed.use_arachne=true;
    router.fill_surface_extrusion(surface,routed,out);
}

// Orca uses the ordinary polyline hook to estimate support for internal bridges.
// Use the circular backbone where available; otherwise approximate through
// the same central curves and spine ring.
void FillDualHelix::_fill_surface_single(const FillParams& p,unsigned int,
    const std::pair<float,Point>&,ExPolygon ex,Polylines& out)
{
    if(p.density<=0.||ex.empty())return;
    const auto sl=layout_for(*this,p,ex);
    Polylines raw;
    const double zh=this->z-.5*p.layer_height;
    RoundRoute round{Polyline(),p.flow};
    if(round_route(sl,ex,p,zh,round)){
        out.emplace_back(std::move(round.line));
        return;
    }
    for(int h:{1,-1})for(int b=0;b<sl.layout.blades;++b){
        Polyline line;line.points=convert(DualHelix::centerline(sl.layout,zh,h,b),sl.center);
        if(line.points.size()>=2)raw.emplace_back(std::move(line));
    }
    Polyline core;core.points=convert(DualHelix::circle(sl.layout.spine*.65),sl.center);
    if(core.points.size()>=3){core.points.push_back(core.points.front());raw.emplace_back(std::move(core));}
    auto clipped=intersection_pl(std::move(raw),ex);
    for(auto& line:clipped)if(line.points.size()>=2)out.emplace_back(std::move(line));
}
}
