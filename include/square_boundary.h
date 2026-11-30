#pragma once

#include "particle.h"

namespace square_boundary
{
double area_from_side(double side_length);
double side_from_area(double area);

// Returns true when a point fits inside the square after applying an inset.
bool center_inside(const vec& point, const vec& square_center,
    double side_length, double inset = 0.0);

// Returns true when any part of a particle crosses the hard square wall.
// Tangency is allowed.
bool boundary_overlap(const EllipseParticle& particle,
    const vec& square_center, double side_length);
bool boundary_overlap(const SharpRodParticle& particle,
    const vec& square_center, double side_length);
bool boundary_overlap(const SelectableParticle& particle,
    const vec& square_center, double side_length);
}