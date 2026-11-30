#include "system.h"

#include "circular_boundary.h"
#include "hexagonal_boundary.h"
#include "square_boundary.h"
#include "hard_overlap.h"
#include "mc_engine.h"
#include "random.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace
{
int required_int(const std::map<std::string, std::string>& config,
    const std::string& key)
{
    const auto item = config.find(key);
    if (item == config.end()) throw std::runtime_error("Missing parameter: " + key);
    return std::stoi(item->second);
}

double required_double(const std::map<std::string, std::string>& config,
    const std::string& key)
{
    const auto item = config.find(key);
    if (item == config.end()) throw std::runtime_error("Missing parameter: " + key);
    return std::stod(item->second);
}

}

System::System()
    : mc_engine(std::make_unique<MonteCarloEngine>(*this))
{
}

System::System(const std::map<std::string, std::string>& config)
    : N(required_int(config, "N")),
      aspect_ratio(required_double(config, "aspect_ratio")),
      mc_engine(std::make_unique<MonteCarloEngine>(*this))
{
    if (N <= 0) throw std::runtime_error("N must be positive.");
    if (aspect_ratio < 1.0) throw std::runtime_error("aspect_ratio must be at least 1.");

    const auto boundary = config.find("boundary_mode");
    if (boundary == config.end() || boundary->second == "1"
        || boundary->second == "periodic")
    {
        boundary_mode = BoundaryMode::PERIODIC;
    }
    else if (boundary->second == "2" || boundary->second == "circular"
        || boundary->second == "circle")
    {
        boundary_mode = BoundaryMode::CIRCULAR;
    }
    else if (boundary->second == "3" || boundary->second == "square"
        || boundary->second == "closed")
    {
        boundary_mode = BoundaryMode::SQUARE;
    }
    else if (boundary->second == "4" || boundary->second == "hexagon"
        || boundary->second == "hexagonal" || boundary->second == "hex")
    {
        boundary_mode = BoundaryMode::HEXAGONAL;
    }
    else
    {
        throw std::runtime_error(
            "boundary_mode must be 1 (periodic), 2 (circular), 3 (square), or 4 (hexagonal confinement).");
    }

    const auto shape_config = config.find("particle_shape");
    if (shape_config == config.end() || shape_config->second == "EP"
        || shape_config->second == "ellipse")
    {
        particle_shape = ParticleShape::EP;
    }
    else if (shape_config->second == "SRP"
        || shape_config->second == "sharp_rod")
    {
        particle_shape = ParticleShape::SRP;
    }
    else
    {
        throw std::runtime_error("particle_shape must be EP or SRP.");
    }

    const auto slide = config.find("axial_slide_probability");
    if (slide != config.end())
        axial_slide_probability = std::stod(slide->second);
    if (!std::isfinite(axial_slide_probability)
        || axial_slide_probability < 0.0
        || axial_slide_probability > 1.0)
        throw std::runtime_error(
            "axial_slide_probability must be between 0 and 1.");

    const auto pressure_step = config.find("pressure_log_step");
    if (pressure_step != config.end())
        pressure_log_step = std::stod(pressure_step->second);
    if (!std::isfinite(pressure_log_step) || pressure_log_step <= 0.0)
        throw std::runtime_error("pressure_log_step must be positive.");

    double initial_packing_fraction = 0.3;
    const auto initial_fraction = config.find("initial_packing_fraction");
    if (initial_fraction != config.end())
        initial_packing_fraction = std::stod(initial_fraction->second);
    if (!std::isfinite(initial_packing_fraction)
        || initial_packing_fraction <= 0.0
        || initial_packing_fraction >= 1.0)
    {
        throw std::runtime_error(
            "initial_packing_fraction must be between 0 and 1.");
    }
    const double initial_length = 1.0;
    const double initial_width = 1.0 / aspect_ratio;
    particles.assign(N, ParticleType(vec(), 0.0, initial_length,
        initial_width, particle_shape));

    const double total_particle_area =
        N * particles.front().get_area();
    if (boundary_mode == BoundaryMode::CIRCULAR)
    {
        const double circle_area =
            total_particle_area / initial_packing_fraction;
        circle_radius = std::sqrt(circle_area / constants::pi);
        if (circle_radius <= particles.front().get_bounding_radius())
            throw std::runtime_error(
                "Circle is too small for the selected particle shape.");

        box_length = 2.0 * circle_radius;
        V = circle_area;
    }
    else if (boundary_mode == BoundaryMode::HEXAGONAL)
    {
        const double hexagon_area =
            total_particle_area / initial_packing_fraction;
        hexagon_apothem = std::sqrt(hexagon_area
            / (2.0 * std::sqrt(3.0)));
        const double circumradius =
            hexagonal_boundary::circumradius_from_apothem(hexagon_apothem);
        box_length = 2.0 * circumradius;
        V = hexagonal_boundary::area_from_apothem(hexagon_apothem);
    }
    else if (boundary_mode == BoundaryMode::SQUARE)
    {
        const double square_area =
            total_particle_area / initial_packing_fraction;
        box_length = square_boundary::side_from_area(square_area);
        V = square_boundary::area_from_side(box_length);
    }
    else
    {
        box_length = std::sqrt(total_particle_area
            / initial_packing_fraction);
        V = box_length * box_length;
    }
    packing_fraction = initial_packing_fraction;

    // Keep periodic images farther apart than the largest particle size
    // reachable before the configured packing fraction reaches 1.
    const double maximum_particle_length =
        particles.front().get_length() / std::sqrt(initial_packing_fraction);
    if (boundary_mode == BoundaryMode::PERIODIC
        && box_length <= maximum_particle_length)
    {
        throw std::runtime_error(
            "Periodic box is too small for the maximum allowed particle length.");
    }
}
System::~System() = default;

void System::set_config_random()
{
    // Initial particle-particle overlaps are intentionally allowed. The first
    // NVT stage can disperse the random configuration.
    if (boundary_mode == BoundaryMode::CIRCULAR)
    {
        const double available_radius =
            circle_radius - particles.front().get_bounding_radius();
        if (available_radius <= 0.0)
            throw std::runtime_error(
                "Circular container is too small for one particle.");

        for (int pid = 0; pid < N; ++pid)
        {
            const double radius = available_radius * std::sqrt(dis(gen));
            const double angle = 2.0 * constants::pi * dis(gen);
            const vec center(radius * std::cos(angle),
                radius * std::sin(angle));
            particles[pid].translate(center);
            particles[pid].rotate(2.0 * constants::pi * dis(gen));
        }
    }
    else if (boundary_mode == BoundaryMode::HEXAGONAL)
    {
        const double margin = particles.front().get_bounding_radius();
        const double available_apothem = hexagon_apothem - margin;
        if (available_apothem <= 0.0)
            throw std::runtime_error(
                "Hexagonal container is too small for one particle.");

        const double x_extent =
            hexagonal_boundary::circumradius_from_apothem(
                available_apothem);
        for (int pid = 0; pid < N; ++pid)
        {
            vec center;
            do
            {
                center = vec(
                    (2.0 * dis(gen) - 1.0) * x_extent,
                    (2.0 * dis(gen) - 1.0) * available_apothem);
            } while (!hexagonal_boundary::center_inside(
                center, vec(), available_apothem));

            particles[pid].translate(center);
            particles[pid].rotate(2.0 * constants::pi * dis(gen));
        }
    }
    else if (boundary_mode == BoundaryMode::SQUARE)
    {
        const double margin = particles.front().get_bounding_radius();
        if (box_length <= 2.0 * margin)
            throw std::runtime_error(
                "Square box is too small for one particle.");

        for (int pid = 0; pid < N; ++pid)
        {
            vec center;
            do
            {
                center = vec((dis(gen) - 0.5) * box_length,
                    (dis(gen) - 0.5) * box_length);
            } while (!square_boundary::center_inside(
                center, vec(), box_length, margin));

            particles[pid].translate(center);
            particles[pid].rotate(2.0 * constants::pi * dis(gen));
        }
    }
    else
    {
        for (int pid = 0; pid < N; ++pid)
        {
            const vec center((dis(gen) - 0.5) * box_length,
                (dis(gen) - 0.5) * box_length);
            particles[pid].translate(center);
            particles[pid].rotate(2.0 * constants::pi * dis(gen));
        }
    }

    cell_list_on();
}

void System::load_last_structure(const std::string& filename)
{
    std::ifstream dump(filename);
    if (!dump) throw std::runtime_error("Cannot open restart dump: " + filename);

    const auto read_required = [&dump]()
    {
        std::string line;
        if (!std::getline(dump, line))
            throw std::runtime_error("Incomplete restart dump.");
        if (!line.empty() && line.back() == '\r') line.pop_back();
        return line;
    };

    struct SavedParticle
    {
        double x = 0.0;
        double y = 0.0;
        double theta = 0.0;
        double length = 0.0;
        bool valid = false;
    };
    std::vector<SavedParticle> last_frame;
    std::string last_step;
    double last_xlo = 0.0, last_xhi = 0.0;
    double last_ylo = 0.0, last_yhi = 0.0;
    const int expected_type = (particle_shape == ParticleShape::EP) ? 1 : 2;
    std::string line;
    while (std::getline(dump, line))
    {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line != "ITEM: TIMESTEP")
            throw std::runtime_error("Unexpected restart dump format.");
        const std::string step = read_required();
        if (read_required() != "ITEM: NUMBER OF ATOMS"
            || std::stoi(read_required()) != N)
            throw std::runtime_error("Restart particle count differs from config.");
        if (read_required().rfind("ITEM: BOX BOUNDS", 0) != 0)
            throw std::runtime_error("Missing restart box bounds.");

        double xlo, xhi, ylo, yhi;
        std::istringstream xbounds(read_required());
        std::istringstream ybounds(read_required());
        if (!(xbounds >> xlo >> xhi) || !(ybounds >> ylo >> yhi))
            throw std::runtime_error("Invalid restart box bounds.");
        read_required(); // z bounds; the simulation is two-dimensional.
        if (read_required() !=
            "ITEM: ATOMS id type x y z theta radius quati quatj quatk quatw valid")
            throw std::runtime_error("Unexpected restart atom columns.");

        std::vector<SavedParticle> frame(N);
        std::vector<bool> seen(N, false);
        for (int index = 0; index < N; ++index)
        {
            std::istringstream row(read_required());
            int id, type, valid;
            double x, y, z, theta, length, qi, qj, qk, qw;
            if (!(row >> id >> type >> x >> y >> z >> theta >> length
                >> qi >> qj >> qk >> qw >> valid)
                || id < 0 || id >= N || seen[id] || type != expected_type
                || !std::isfinite(x) || !std::isfinite(y)
                || !std::isfinite(theta) || !std::isfinite(length)
                || length <= 0.0)
                throw std::runtime_error("Invalid particle in restart dump.");
            seen[id] = true;
            frame[id] = {x, y, theta, length, valid == 1};
        }
        last_frame = std::move(frame);
        last_step = step;
        last_xlo = xlo;
        last_xhi = xhi;
        last_ylo = ylo;
        last_yhi = yhi;
    }
    if (last_frame.empty())
        throw std::runtime_error("Restart dump contains no complete frame.");

    const double half_box = 0.5 * box_length;
    const double bounds_tolerance = 1.0e-4 * box_length;
    if (std::abs(last_xlo + half_box) > bounds_tolerance
        || std::abs(last_xhi - half_box) > bounds_tolerance
        || std::abs(last_ylo + half_box) > bounds_tolerance
        || std::abs(last_yhi - half_box) > bounds_tolerance)
        throw std::runtime_error("Restart box differs from config.");

    const double saved_length = last_frame.front().length;
    for (int pid = 0; pid < N; ++pid)
    {
        const SavedParticle& saved = last_frame[pid];
        if (!saved.valid)
            throw std::runtime_error("Last restart frame has invalid particles.");
        if (std::abs(saved.length - saved_length) > 1.0e-5 * saved_length)
            throw std::runtime_error("Restart requires identical particle sizes.");
        particles[pid].translate(vec(saved.x, saved.y));
        particles[pid].rotate(saved.theta);
        particles[pid].scale_size(saved.length);
    }
    update_packing_fraction();
    cell_list_on();

    // Old dumps have rounded coordinates. Remove only rounding-level contacts.
    int rounding_retries = 0;
    while (rounding_retries < 10 && overlap_sys_check())
    {
        scale_particle_sizes(0.99999);
        update_packing_fraction();
        ++rounding_retries;
    }
    if (overlap_sys_check())
        throw std::runtime_error("Restart frame contains particle overlaps.");

    const double length = particles.front().get_length();
    V /= length * length;
    std::cout << "Resumed timestep " << last_step
        << ", packing fraction = " << packing_fraction << "\n";
}

void System::cell_list_on()
{
    // Particle area and the effective NPT area scale together. This is the
    // largest particle length reachable before packing_fraction reaches 1.
    const double maximum_particle_length =
        particles.front().get_length() / std::sqrt(packing_fraction);
    cell_number = std::max(1, static_cast<int>(
        std::floor(box_length / maximum_particle_length)));

    cell_width = box_length / cell_number;
    rebuild_cell_list();
}

std::pair<int, int> System::locate_cell(const vec& center) const
{
    int cx = static_cast<int>(std::floor((center.x + 0.5 * box_length) / cell_width));
    int cy = static_cast<int>(std::floor((center.y + 0.5 * box_length) / cell_width));
    cx = std::clamp(cx, 0, cell_number - 1);
    cy = std::clamp(cy, 0, cell_number - 1);
    return { cx, cy };
}

bool System::rebuild_cell_list()
{
    head_list.assign(cell_number, std::vector<int>(cell_number, -1));
    particle_list.assign(N, ChainPointer());
    for (int pid = 0; pid < N; ++pid)
    {
        const auto [cx, cy] = locate_cell(particles[pid].get_center());
        const int old_head = head_list[cx][cy];
        particle_list[pid].cx = cx;
        particle_list[pid].cy = cy;
        particle_list[pid].pre = -1;
        particle_list[pid].next = old_head;
        if (old_head != -1) particle_list[old_head].pre = pid;
        head_list[cx][cy] = pid;
    }
    return true;
}

bool System::update_cell(int pid)
{
    const auto [new_x, new_y] = locate_cell(particles[pid].get_center());
    ChainPointer& node = particle_list[pid];
    if (node.cx == new_x && node.cy == new_y) return false;

    if (node.pre == -1)
        head_list[node.cx][node.cy] = node.next;
    else
        particle_list[node.pre].next = node.next;
    if (node.next != -1) particle_list[node.next].pre = node.pre;

    const int old_head = head_list[new_x][new_y];
    node.pre = -1;
    node.next = old_head;
    node.cx = new_x;
    node.cy = new_y;
    if (old_head != -1) particle_list[old_head].pre = pid;
    head_list[new_x][new_y] = pid;
    return true;
}

int System::periodic_cell_index(int index) const
{
    if (index < 0) return index + cell_number;
    if (index >= cell_number) return index - cell_number;
    return index;
}

int System::collect_neighbor_cells(int cx, int cy,
    std::array<std::pair<int, int>, 9>& cells) const
{
    int count = 0;
    for (int dx = -1; dx <= 1; ++dx)
    {
        int nx = cx + dx;
        if (boundary_mode == BoundaryMode::PERIODIC)
            nx = periodic_cell_index(nx);
        else if (nx < 0 || nx >= cell_number)
            continue;

        for (int dy = -1; dy <= 1; ++dy)
        {
            int ny = cy + dy;
            if (boundary_mode == BoundaryMode::PERIODIC)
                ny = periodic_cell_index(ny);
            else if (ny < 0 || ny >= cell_number)
                continue;

            const std::pair<int, int> cell(nx, ny);
            bool duplicate = false;
            for (int index = 0; index < count; ++index)
            {
                if (cells[index] == cell)
                {
                    duplicate = true;
                    break;
                }
            }
            if (!duplicate) cells[count++] = cell;
        }
    }
    return count;
}

bool System::overlaps_boundary(const ParticleType& particle) const
{
    if (boundary_mode == BoundaryMode::SQUARE)
        return square_boundary::boundary_overlap(particle, vec(), box_length);
    if (boundary_mode == BoundaryMode::CIRCULAR)
        return circular_boundary::boundary_overlap(
            particle, vec(), circle_radius);
    if (boundary_mode == BoundaryMode::HEXAGONAL)
        return hexagonal_boundary::boundary_overlap(
            particle, vec(), hexagon_apothem);
    return false;
}

bool System::overlap_unit_cell(int pid) const
{
    if (overlaps_boundary(particles[pid]))
    {
        return true;
    }

    const int cx = particle_list[pid].cx;
    const int cy = particle_list[pid].cy;
    std::array<std::pair<int, int>, 9> cells;
    const int cell_count = collect_neighbor_cells(cx, cy, cells);
    for (int index = 0; index < cell_count; ++index)
    {
        const auto [nx, ny] = cells[index];
        int other = head_list[nx][ny];
        while (other != -1)
        {
            if (other != pid)
            {
                const bool does_overlap = (boundary_mode == BoundaryMode::PERIODIC)
                    ? hard_overlap::overlap_periodic(
                        particles[pid], particles[other], box_length)
                    : hard_overlap::overlap(particles[pid], particles[other]);
                if (does_overlap) return true;
            }
            other = particle_list[other].next;
        }
    }
    return false;
}

bool System::overlap_sys_cell() const
{
    for (int pid = 0; pid < N; ++pid)
    {
        if (overlaps_boundary(particles[pid]))
        {
            return true;
        }

        const int cx = particle_list[pid].cx;
        const int cy = particle_list[pid].cy;
        std::array<std::pair<int, int>, 9> cells;
        const int cell_count = collect_neighbor_cells(cx, cy, cells);
        for (int index = 0; index < cell_count; ++index)
        {
            const auto [nx, ny] = cells[index];
            int other = head_list[nx][ny];
            while (other != -1)
            {
                // Each unordered particle pair is tested exactly once.
                if (other > pid)
                {
                    const bool does_overlap = (boundary_mode == BoundaryMode::PERIODIC)
                        ? hard_overlap::overlap_periodic(
                            particles[pid], particles[other], box_length)
                        : hard_overlap::overlap(particles[pid], particles[other]);
                    if (does_overlap) return true;
                }
                other = particle_list[other].next;
            }
        }
    }
    return false;
}

bool System::overlap_unit_check(int pid) const
{
    return overlap_unit_cell(pid);
}

bool System::overlap_sys_check() const
{
    return overlap_sys_cell();
}

double System::wrap_coordinate(double value) const
{
    double wrapped = std::fmod(value + 0.5 * box_length, box_length);
    if (wrapped < 0.0) wrapped += box_length;
    return wrapped - 0.5 * box_length;
}

void System::set_center(int pid, const vec& new_center)
{
    vec center = new_center;
    if (boundary_mode == BoundaryMode::PERIODIC)
    {
        center.x = wrap_coordinate(center.x);
        center.y = wrap_coordinate(center.y);
    }
    particles[pid].translate(center);
    update_cell(pid);
}

void System::set_theta(int pid, double new_theta)
{
    new_theta = std::fmod(new_theta, 2.0 * constants::pi);
    if (new_theta < 0.0) new_theta += 2.0 * constants::pi;
    particles[pid].rotate(new_theta);
}

void System::scale_particle_sizes(double factor)
{
    for (ParticleType& particle : particles) particle.scale_size(factor);
}

int System::choose_particle() const
{
    return std::min(N - 1, static_cast<int>(dis(gen) * N));
}

void System::update_packing_fraction()
{
    double reference_area = box_length * box_length;
    if (boundary_mode == BoundaryMode::CIRCULAR)
        reference_area = constants::pi * circle_radius * circle_radius;
    else if (boundary_mode == BoundaryMode::HEXAGONAL)
        reference_area = hexagonal_boundary::area_from_apothem(
            hexagon_apothem);
    else if (boundary_mode == BoundaryMode::SQUARE)
        reference_area = square_boundary::area_from_side(box_length);
    packing_fraction = N * particles.front().get_area() / reference_area;
}

void System::mc_npt(double pressure, int sweeps)
{
    P = pressure;
    mc_engine->run_npt(sweeps, std::numeric_limits<double>::infinity());
}

void System::mc_npt_annealing(double pressure_end,
    double packing_fraction_end, int npt_sweeps,
    int nvt_sweeps, double pressure_start)
{
    if (!std::isfinite(pressure_end) || pressure_end <= 0.0)
        throw std::runtime_error("pressure_end must be positive.");
    if (!std::isfinite(pressure_start) || pressure_start < 0.0)
        throw std::runtime_error("pressure_start must be nonnegative.");
    if (packing_fraction_end <= 0.0 || packing_fraction_end >= 1.0)
        throw std::runtime_error(
            "packing_fraction_end must be between 0 and 1.");
    if (npt_sweeps <= 0)
        throw std::runtime_error("mc_sweeps_npt must be positive.");
    if (nvt_sweeps <= 0)
        throw std::runtime_error("mc_sweeps_nvt must be positive.");

    P = (pressure_start == 0.0)
        ? std::min(std::exp(0.5), pressure_end) : pressure_start;
    if (P > pressure_end)
        throw std::runtime_error("pressure_start exceeds pressure_end.");
    double ln_pressure = std::log(P);
    std::ofstream structure_dump("structure.dump");
    std::ofstream final_dump("final.dump");
    std::ofstream pressure_dump("P_out.dump");
    std::ofstream pressure_packing("p-pkf.dump");
    if (!structure_dump || !final_dump || !pressure_dump || !pressure_packing)
        throw std::runtime_error("Could not open simulation output files.");

    int structure_step = 0;
    int pressure_step = 0;
    double last_recorded_pressure = -1.0;
    double last_recorded_fraction = -1.0;
    mc_engine->run_nvt(nvt_sweeps);

    double packing_checkpoint = std::min(
        packing_fraction + 0.01, packing_fraction_end);

    while (packing_fraction < packing_fraction_end)
    {
        const bool completed = mc_engine->run_npt(
            npt_sweeps, packing_checkpoint);
        if (!completed)
        {
            mc_engine->run_nvt(nvt_sweeps);
            pressure_packing << P << " " << packing_fraction << "\n";
            last_recorded_pressure = P;
            last_recorded_fraction = packing_fraction;
            output(structure_dump, structure_step++);
            packing_checkpoint = std::min(
                packing_checkpoint + 0.01, packing_fraction_end);
        }
        else
        {
            const auto stats = mc_engine->take_area_stats();
            std::cout << "Packing fraction = " << packing_fraction
                << ", P = " << P << "\n";

            // Save the equilibrated state whenever the next pressure level
            // is about to be applied. P_out.dump is a LAMMPS snapshot file.
            output(pressure_dump, pressure_step++);
            if (P >= pressure_end) break;
            ln_pressure += pressure_log_step;
            P = std::min(std::exp(ln_pressure), pressure_end);
        }
    }

    if (P != last_recorded_pressure
        || packing_fraction != last_recorded_fraction)
        pressure_packing << P << " " << packing_fraction << "\n";

    if (packing_fraction >= packing_fraction_end)
    {
        std::cout << "Target packing fraction reached: "
            << packing_fraction << "\n";
    }
    else
    {
        std::cout << "Pressure safety limit reached before target packing "
            << "fraction: P_end = " << pressure_end
            << ", packing fraction = " << packing_fraction << "\n";
    }
    output(structure_dump, structure_step);
    output(final_dump, structure_step);
}

void System::output(std::ofstream& structure, int time_step) const
{
    structure << "ITEM: TIMESTEP\n" << time_step << "\n";
    structure << "ITEM: NUMBER OF ATOMS\n" << N << "\n";
    const char* flag = (boundary_mode == BoundaryMode::PERIODIC) ? "pp" : "ff";
    structure << "ITEM: BOX BOUNDS " << flag << " " << flag << " ff\n";
    structure << -0.5 * box_length << " " << 0.5 * box_length << "\n";
    structure << -0.5 * box_length << " " << 0.5 * box_length << "\n";
    structure << "-0.5 0.5\n";
    structure << "ITEM: ATOMS id type x y z theta radius "
        << "quati quatj quatk quatw valid\n";
    for (int pid = 0; pid < N; ++pid)
    {
        const ParticleType& particle = particles[pid];
        const double half_theta = 0.5 * particle.get_theta();
        const int type = particle.shape() == ParticleShape::EP ? 1 : 2;
        structure << pid << " " << type << " " << particle.get_center().x << " "
            << particle.get_center().y << " 0 " << particle.get_theta() << " "
            << particle.get_length() << " 0 0 " << std::sin(half_theta) << " "
            << std::cos(half_theta) << " "
            << (overlap_unit_check(pid) ? 0 : 1) << "\n";
    }
}
