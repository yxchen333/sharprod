#pragma once

#include "particle.h"

namespace circular_boundary
{
// Returns true when any part of the particle crosses the hard circular wall.
// Tangency is allowed.
bool boundary_overlap(const EllipseParticle& particle,
    const vec& circle_center, double circle_radius);
bool boundary_overlap(const SharpRodParticle& particle,
    const vec& circle_center, double circle_radius);
bool boundary_overlap(const SelectableParticle& particle,
    const vec& circle_center, double circle_radius);
}
