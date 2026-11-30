#include "hexagonal_boundary.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace hexagonal_boundary
{
namespace
{
constexpr double relative_tolerance = 1.0e-12;
constexpr double sqrt_three = 1.7320508075688772935;

void validate_apothem(double apothem)
{
    if (!std::isfinite(apothem) || apothem <= 0.0)
        throw std::invalid_argument(
            "Hexagon apothem must be finite and positive.");
}

double ellipse_support(const EllipseParticle& particle,
    const vec& direction)
{
    const vec local_direction = direction.rotated(-particle.get_theta());
    const double half_length = 0.5 * particle.get_length();
    const double half_width = 0.5 * particle.get_width();
    return std::hypot(half_length * local_direction.x,
        half_width * local_direction.y);
}

double sharp_rod_support(const SharpRodParticle& particle,
    const vec& direction)
{
    // A sharp rod is the intersection of two equal circles centered on its
    // local y axis. The support point is either a circle extreme that lies in
    // the other circle or one of the two lens endpoints.
    const vec local_direction =
        direction.rotated(-particle.get_theta()).normalized();
    const double half_length = 0.5 * particle.get_length();
    const double radius = particle.get_circle_radius();
    const double offset = particle.get_circle_offset();
    const double membership_tolerance = relative_tolerance
        * std::max(1.0, radius * radius);

    double support = std::abs(local_direction.x) * half_length;
    const std::array<vec, 2> circle_centers = {
        vec(0.0, offset), vec(0.0, -offset)
    };
    for (int index = 0; index < 2; ++index)
    {
        const vec& circle_center = circle_centers[index];
        const vec& other_center = circle_centers[1 - index];
        const vec candidate = circle_center + local_direction * radius;
        if ((candidate - other_center).mod2()
            <= radius * radius + membership_tolerance)
        {
            support = std::max(support, local_direction.dot(candidate));
        }
    }
    return support;
}

template <typename Particle, typename SupportFunction>
bool boundary_overlap_impl(const Particle& particle,
    const vec& hexagon_center, double apothem,
    SupportFunction support_function)
{
    validate_apothem(apothem);
    const vec relative_center = particle.get_center() - hexagon_center;
    const double tolerance = relative_tolerance
        * std::max({ 1.0, apothem, particle.get_bounding_radius(),
            relative_center.mod() });

    // Normals at pi/2 + k*pi/3 give a regular hexagon with flat horizontal
    // sides. Convexity means all six support-plane checks are sufficient.
    for (int side = 0; side < 6; ++side)
    {
        const double angle = 0.5 * constants::pi
            + side * constants::pi / 3.0;
        const vec outward_normal(std::cos(angle), std::sin(angle));
        const double furthest_projection =
            relative_center.dot(outward_normal)
            + support_function(particle, outward_normal);
        if (furthest_projection > apothem + tolerance) return true;
    }
    return false;
}
}

double area_from_apothem(double apothem)
{
    validate_apothem(apothem);
    return 2.0 * sqrt_three * apothem * apothem;
}

double circumradius_from_apothem(double apothem)
{
    validate_apothem(apothem);
    return 2.0 * apothem / sqrt_three;
}

bool center_inside(const vec& point, const vec& hexagon_center,
    double apothem)
{
    validate_apothem(apothem);
    const vec relative_point = point - hexagon_center;
    for (int side = 0; side < 6; ++side)
    {
        const double angle = 0.5 * constants::pi
            + side * constants::pi / 3.0;
        const vec outward_normal(std::cos(angle), std::sin(angle));
        if (relative_point.dot(outward_normal) > apothem) return false;
    }
    return true;
}

bool boundary_overlap(const EllipseParticle& particle,
    const vec& hexagon_center, double apothem)
{
    return boundary_overlap_impl(particle, hexagon_center, apothem,
        ellipse_support);
}

bool boundary_overlap(const SharpRodParticle& particle,
    const vec& hexagon_center, double apothem)
{
    return boundary_overlap_impl(particle, hexagon_center, apothem,
        sharp_rod_support);
}

bool boundary_overlap(const SelectableParticle& particle,
    const vec& hexagon_center, double apothem)
{
    return std::visit([&](const auto& concrete)
    {
        return hexagonal_boundary::boundary_overlap(
            concrete, hexagon_center, apothem);
    }, particle.storage());
}
}
