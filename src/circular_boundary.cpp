#include "circular_boundary.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace circular_boundary
{
namespace
{
constexpr double relative_tolerance = 1.0e-12;

void validate_circle_radius(double circle_radius)
{
    if (!std::isfinite(circle_radius) || circle_radius <= 0.0)
        throw std::invalid_argument("Circle radius must be finite and positive.");
}

double boundary_tolerance(double circle_radius, double particle_scale,
    double center_distance)
{
    return relative_tolerance
        * std::max({ 1.0, circle_radius, particle_scale, center_distance });
}

double ellipse_farthest_distance(const EllipseParticle& particle,
    const vec& circle_center)
{
    const double a = particle.get_length() / 2.0;
    const double b = particle.get_width() / 2.0;
    const vec local_center =
        (particle.get_center() - circle_center).rotated(-particle.get_theta());
    const double dx = local_center.x;
    const double dy = local_center.y;

    if (a == b)
        return std::hypot(dx, dy) + a;

    // Maximize |d + A z| over |z| = 1. In particle coordinates this is a
    // two-dimensional trust-region problem with a diagonal shape matrix.
    const double major_eigenvalue = a * a;
    const double minor_eigenvalue = b * b;
    const double major_shift = a * dx;
    const double minor_shift = b * dy;
    const double gap = major_eigenvalue - minor_eigenvalue;
    const double zero_tolerance = relative_tolerance
        * std::max({ 1.0, major_eigenvalue, minor_eigenvalue,
            std::abs(major_shift), std::abs(minor_shift) });

    double g1 = major_shift;
    if (std::abs(g1) <= zero_tolerance)
    {
        g1 = 0.0;
        const double z2 = minor_shift / gap;
        if (std::abs(z2) <= 1.0)
        {
            const double z1 = std::sqrt(std::max(0.0, 1.0 - z2 * z2));
            return std::hypot(dx + a * z1, dy + b * z2);
        }
    }

    const double shift_norm = std::hypot(g1, minor_shift);
    const double span = std::max(1.0, 2.0 * shift_norm);
    double low = major_eigenvalue;
    double high = major_eigenvalue + span;
    if (high == low)
        high = std::nextafter(low, std::numeric_limits<double>::infinity());

    const auto secular_norm_squared = [&](double lambda)
    {
        const double z1 = g1 / (lambda - major_eigenvalue);
        const double z2 = minor_shift / (lambda - minor_eigenvalue);
        return z1 * z1 + z2 * z2;
    };

    for (int iteration = 0; iteration < 96; ++iteration)
    {
        const double middle = low + 0.5 * (high - low);
        if (middle == low || middle == high)
            break;
        if (secular_norm_squared(middle) > 1.0)
            low = middle;
        else
            high = middle;
    }

    double z1 = g1 / (high - major_eigenvalue);
    double z2 = minor_shift / (high - minor_eigenvalue);
    const double z_norm = std::hypot(z1, z2);
    if (z_norm > 0.0)
    {
        z1 /= z_norm;
        z2 /= z_norm;
    }
    return std::hypot(dx + a * z1, dy + b * z2);
}

double sharp_rod_farthest_distance(const SharpRodParticle& particle,
    const vec& circle_center, double tolerance)
{
    const vec relative_center = particle.get_center() - circle_center;
    const vec axis = vec(1.0, 0.0).rotated(particle.get_theta());
    const vec normal = vec(0.0, 1.0).rotated(particle.get_theta());
    const double half_length = particle.get_length() / 2.0;
    const double mother_radius = particle.get_circle_radius();
    const double offset = particle.get_circle_offset();

    // The sharp rod is the intersection of two equal circles. Its boundary
    // consists of arcs from those circles and their two intersection points.
    double maximum_distance_squared = std::max(
        (relative_center + axis * half_length).mod2(),
        (relative_center - axis * half_length).mod2());

    const std::array<vec, 2> mother_centers = {
        relative_center + normal * offset,
        relative_center - normal * offset
    };
    const double allowed_radius = mother_radius + tolerance;
    const double allowed_radius_squared = allowed_radius * allowed_radius;

    for (int index = 0; index < 2; ++index)
    {
        const vec& mother_center = mother_centers[index];
        const vec& other_center = mother_centers[1 - index];

        // The farthest point on a full circle lies in the direction from the
        // container center to that circle center. Keep it only if it belongs
        // to the lens arc; otherwise the arc maximum is at an endpoint above.
        vec direction = mother_center;
        if (direction.mod2() <= tolerance * tolerance)
        {
            direction = other_center - mother_center;
            if (direction.mod2() <= tolerance * tolerance)
                direction = vec(1.0, 0.0);
        }

        const vec candidate =
            mother_center + direction.normalized() * mother_radius;
        if ((candidate - other_center).mod2() <= allowed_radius_squared)
            maximum_distance_squared = std::max(
                maximum_distance_squared, candidate.mod2());
    }

    return std::sqrt(maximum_distance_squared);
}
}

bool boundary_overlap(const EllipseParticle& particle,
    const vec& circle_center, double circle_radius)
{
    validate_circle_radius(circle_radius);
    const double farthest_distance =
        ellipse_farthest_distance(particle, circle_center);
    const double tolerance = boundary_tolerance(circle_radius,
        particle.get_bounding_radius(),
        (particle.get_center() - circle_center).mod());
    return farthest_distance > circle_radius + tolerance;
}

bool boundary_overlap(const SharpRodParticle& particle,
    const vec& circle_center, double circle_radius)
{
    validate_circle_radius(circle_radius);
    const double tolerance = boundary_tolerance(circle_radius,
        particle.get_circle_radius(),
        (particle.get_center() - circle_center).mod());
    const double farthest_distance =
        sharp_rod_farthest_distance(particle, circle_center, tolerance);
    return farthest_distance > circle_radius + tolerance;
}

bool boundary_overlap(const SelectableParticle& particle,
    const vec& circle_center, double circle_radius)
{
    return std::visit([&](const auto& concrete)
    {
        return circular_boundary::boundary_overlap(
            concrete, circle_center, circle_radius);
    }, particle.storage());
}
}
