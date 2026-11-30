#include "square_boundary.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace square_boundary
{
namespace
{
constexpr double relative_tolerance = 1.0e-12;

void validate_side_length(double side_length)
{
    if (!std::isfinite(side_length) || side_length <= 0.0)
        throw std::invalid_argument(
            "Square side length must be finite and positive.");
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

bool point_inside_lens(const vec& point, double radius, double offset,
    double tolerance)
{
    const double limit = radius * radius + tolerance;
    return (point - vec(0.0, offset)).mod2() <= limit
        && (point - vec(0.0, -offset)).mod2() <= limit;
}

double sharp_rod_support(const SharpRodParticle& particle,
    const vec& direction_world)
{
    const vec direction =
        direction_world.rotated(-particle.get_theta()).normalized();
    const double half_length = 0.5 * particle.get_length();
    const double radius = particle.get_circle_radius();
    const double offset = particle.get_circle_offset();
    const double membership_tolerance =
        relative_tolerance * radius * radius;

    double support = std::max(
        direction.dot(vec(half_length, 0.0)),
        direction.dot(vec(-half_length, 0.0)));
    const std::array<vec, 2> circle_centers = {
        vec(0.0, offset), vec(0.0, -offset)
    };
    for (const vec& circle_center : circle_centers)
    {
        const vec candidate = circle_center + direction * radius;
        if (point_inside_lens(candidate, radius, offset,
                membership_tolerance))
        {
            support = std::max(support, direction.dot(candidate));
        }
    }
    return support;
}

template <typename Particle, typename SupportFunction>
bool boundary_overlap_impl(const Particle& particle,
    const vec& square_center, double side_length,
    SupportFunction support_function)
{
    validate_side_length(side_length);
    const vec relative_center = particle.get_center() - square_center;
    const double tolerance = relative_tolerance
        * std::max({ 1.0, side_length, particle.get_bounding_radius(),
            relative_center.mod() });
    const double half_side = 0.5 * side_length;
    return std::abs(relative_center.x)
            + support_function(particle, vec(1.0, 0.0))
            > half_side + tolerance
        || std::abs(relative_center.y)
            + support_function(particle, vec(0.0, 1.0))
            > half_side + tolerance;
}
}

double area_from_side(double side_length)
{
    validate_side_length(side_length);
    return side_length * side_length;
}

double side_from_area(double area)
{
    if (!std::isfinite(area) || area <= 0.0)
        throw std::invalid_argument("Square area must be finite and positive.");
    return std::sqrt(area);
}

bool center_inside(const vec& point, const vec& square_center,
    double side_length, double inset)
{
    validate_side_length(side_length);
    if (!std::isfinite(inset) || inset < 0.0)
        throw std::invalid_argument(
            "Square inset must be finite and nonnegative.");

    const double available_half_side = 0.5 * side_length - inset;
    if (available_half_side < 0.0) return false;

    const vec relative_point = point - square_center;
    return std::abs(relative_point.x) <= available_half_side
        && std::abs(relative_point.y) <= available_half_side;
}

bool boundary_overlap(const EllipseParticle& particle,
    const vec& square_center, double side_length)
{
    return boundary_overlap_impl(particle, square_center, side_length,
        ellipse_support);
}

bool boundary_overlap(const SharpRodParticle& particle,
    const vec& square_center, double side_length)
{
    return boundary_overlap_impl(particle, square_center, side_length,
        sharp_rod_support);
}

bool boundary_overlap(const SelectableParticle& particle,
    const vec& square_center, double side_length)
{
    return std::visit([&](const auto& concrete)
    {
        return square_boundary::boundary_overlap(
            concrete, square_center, side_length);
    }, particle.storage());
}
}