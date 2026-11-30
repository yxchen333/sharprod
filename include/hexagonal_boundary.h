#pragma once

#include "particle.h"

namespace hexagonal_boundary
{
// The regular hexagon has horizontal top and bottom sides. apothem is the
// distance from its center to any side.
double area_from_apothem(double apothem);
double circumradius_from_apothem(double apothem);

// Returns true when the point is inside or on the hexagon.
bool center_inside(const vec& point, const vec& hexagon_center,
    double apothem);

// Returns true when any part of the particle crosses the hard hexagonal wall.
// Tangency is allowed.
bool boundary_overlap(const EllipseParticle& particle,
    const vec& hexagon_center, double apothem);
bool boundary_overlap(const SharpRodParticle& particle,
    const vec& hexagon_center, double apothem);
bool boundary_overlap(const SelectableParticle& particle,
    const vec& hexagon_center, double apothem);
}
