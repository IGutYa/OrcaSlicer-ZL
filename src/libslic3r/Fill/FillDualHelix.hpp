#pragma once
#include "FillBase.hpp"
namespace Slic3r {
class FillDualHelix final : public Fill
{
public:
    Fill* clone() const override { return new FillDualHelix(*this); }
    bool is_self_crossing() override { return true; } // circular backbone crosses at shared graph nodes
    void fill_surface_extrusion(const Surface*,const FillParams&,ExtrusionEntitiesPtr&) override;
protected:
    void _fill_surface_single(const FillParams&, unsigned int,
        const std::pair<float,Point>&, ExPolygon, Polylines&) override;
};
}
