#include "system.h"

#include "hexagonal_boundary.h"
#include "square_boundary.h"

#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace std;

using Config = map<string, string>;

Config load_config(const string& filename)
{
    ifstream file(filename);
    if (!file)
    {
        throw runtime_error("Cannot open " + filename);
    }

    Config config;
    string line;
    while (getline(file, line))
    {
        const size_t comment = line.find('#');
        if (comment != string::npos)
        {
            line.erase(comment);
        }

        istringstream input(line);
        string key;
        string equal;
        string value;

        if (!(input >> key))
        {
            continue;
        }

        if (!(input >> equal >> value) || equal != "=")
        {
            throw runtime_error("Invalid config line: " + line);
        }

        config[key] = value;
    }

    return config;
}

bool is_square_boundary(const Config& config)
{
    const auto boundary = config.find("boundary_mode");
    return boundary != config.end()
        && (boundary->second == "3" || boundary->second == "square"
            || boundary->second == "closed");
}

bool is_hexagonal_boundary(const Config& config)
{
    const auto boundary = config.find("boundary_mode");
    return boundary != config.end()
        && (boundary->second == "4" || boundary->second == "hexagon"
            || boundary->second == "hexagonal" || boundary->second == "hex");
}

bool is_circular_boundary(const Config& config)
{
    const auto boundary = config.find("boundary_mode");
    return boundary != config.end()
        && (boundary->second == "2" || boundary->second == "circular"
            || boundary->second == "circle");
}

int calculate_confined_particle_count(const Config& config,
    ParticleShape particle_shape, const std::string& size_ratio_key,
    double area_factor)
{
    const double aspect_ratio = stod(config.at("aspect_ratio"));
    const double target_packing_fraction =
        stod(config.at("packing_fraction_end"));
    const double side_to_rod_ratio = stod(config.at(size_ratio_key));
    if (!std::isfinite(aspect_ratio) || aspect_ratio < 1.0)
        throw runtime_error("aspect_ratio must be finite and at least 1.");
    if (!std::isfinite(target_packing_fraction)
        || target_packing_fraction <= 0.0
        || target_packing_fraction >= 1.0)
        throw runtime_error("packing_fraction_end must be between 0 and 1.");
    if (!std::isfinite(side_to_rod_ratio) || side_to_rod_ratio <= 0.0)
        throw runtime_error(size_ratio_key
            + " must be a positive finite number.");

    const SelectableParticle unit_particle(vec(), 0.0, 1.0,
        1.0 / aspect_ratio, particle_shape);
    const double ideal_count = target_packing_fraction * area_factor
        * side_to_rod_ratio * side_to_rod_ratio / unit_particle.get_area();
    if (!std::isfinite(ideal_count) || ideal_count < 0.5
        || ideal_count > static_cast<double>(
            std::numeric_limits<int>::max()) - 0.5)
        throw runtime_error(
            "Calculated particle count is outside the valid range.");

    return static_cast<int>(std::lround(ideal_count));
}
int main()
{
    const clock_t start = clock();

    try
    {
        Config config = load_config("input/config.txt");

        const auto shape = config.find("particle_shape");
        std::string shape_suffix;
        ParticleShape particle_shape = ParticleShape::EP;
        if (shape == config.end() || shape->second == "EP"
            || shape->second == "ellipse")
        {
            shape_suffix = "EP";
            particle_shape = ParticleShape::EP;
        }
        else if (shape->second == "SRP" || shape->second == "sharp_rod")
        {
            shape_suffix = "SRP";
            particle_shape = ParticleShape::SRP;
        }
        else
        {
            throw runtime_error("particle_shape must be EP or SRP.");
        }

        const bool square_confined = is_square_boundary(config);
        const bool hexagonal_boundary = is_hexagonal_boundary(config);
        const bool circle_boundary = is_circular_boundary(config);
        const bool fixed_boundary = square_confined || hexagonal_boundary;
        std::string size_ratio_key;
        double area_factor = 1.0;
        if (square_confined)
        {
            size_ratio_key = "square_half_side_to_rod_length";
            area_factor = square_boundary::area_from_side(2.0);
        }
        else if (hexagonal_boundary)
        {
            size_ratio_key = "hexagon_apothem_to_rod_length";
            area_factor = hexagonal_boundary::area_from_apothem(1.0);
        }
        if (fixed_boundary && config.find(size_ratio_key) == config.end())
        {
            const std::string legacy_key = square_confined
                ? "square_side_to_rod_length"
                : "hexagon_side_to_rod_length";
            const auto legacy_ratio = config.find(legacy_key);
            if (legacy_ratio == config.end())
                throw runtime_error("Missing parameter: " + size_ratio_key);
            const double side_ratio = stod(legacy_ratio->second);
            config[size_ratio_key] = to_string(square_confined
                ? 0.5 * side_ratio
                : 0.5 * std::sqrt(3.0) * side_ratio);
        }
        const auto circle_radius_key =
            config.find("circle_radius_to_rod_length");

        int particle_count;
        if (fixed_boundary)
        {
            particle_count = calculate_confined_particle_count(config,
                particle_shape, size_ratio_key, area_factor);
        }
        else if (circle_boundary && circle_radius_key != config.end())
        {
            particle_count = calculate_confined_particle_count(config,
                particle_shape, circle_radius_key->first, std::acos(-1.0));
        }
        else
        {
            particle_count = stoi(config.at("N"));
        }
        config["N"] = to_string(particle_count);
        if (fixed_boundary)
        {
            std::cout << "Calculated N = " << particle_count
                << " from packing_fraction_end = "
                << config.at("packing_fraction_end")
                << " and " << size_ratio_key << " = "
                << config.at(size_ratio_key) << "\n";
        }
        else if (circle_boundary && circle_radius_key != config.end())
        {
            std::cout << "Calculated N = " << particle_count
                << " from packing_fraction_end = "
                << config.at("packing_fraction_end")
                << " and circle_radius_to_rod_length = "
                << circle_radius_key->second << "\n";
        }
        const int particle_length = stoi(config.at("aspect_ratio"));
        const auto restart = config.find("restart_from");
        const bool resuming = restart != config.end();
        std::filesystem::path restart_file;
        if (resuming)
        {
            // Resolve before changing the working directory to the output folder.
            restart_file = std::filesystem::absolute(restart->second);
            if (!std::filesystem::is_regular_file(restart_file))
                throw runtime_error("Cannot open restart_from: "
                    + restart_file.string());
        }

        const std::filesystem::path output_base = square_confined
            ? std::filesystem::path("output/square")
            : (circle_boundary || hexagonal_boundary)
                ? std::filesystem::path("output/circle")
                : std::filesystem::path("output/SQ");
        std::filesystem::path output_dir = output_base
            / (to_string(particle_length) + to_string(particle_count)
                + shape_suffix + (square_confined ? "_SQ"
                    : hexagonal_boundary ? "_HEX" : ""));
        const auto output_run = config.find("output_run");
        if (resuming && output_run == config.end())
            throw runtime_error("A restart requires output_run to preserve the old output.");
        if (output_run != config.end())
        {
            const std::filesystem::path run_name(output_run->second);
            bool invalid_run_path = run_name.empty()
                || run_name.is_absolute() || run_name.has_root_name()
                || run_name.has_root_directory();
            for (const auto& component : run_name)
            {
                if (component == "." || component == "..")
                    invalid_run_path = true;
            }
            if (invalid_run_path)
                throw runtime_error(
                    "output_run must be a safe relative folder path.");
            output_dir /= run_name;
            if (std::filesystem::exists(output_dir))
                throw runtime_error("Output folder already exists: "
                    + output_dir.string());
        }
        const double pressure_end = stod(config.at("pressure_end"));
        const auto start_pressure = config.find("pressure_start");
        if (resuming && start_pressure == config.end())
            throw runtime_error("A restart requires pressure_start.");
        const double pressure_start = (start_pressure == config.end())
            ? 0.0 : stod(start_pressure->second);
        const double packing_fraction_end =
            stod(config.at("packing_fraction_end"));
        const int legacy_mc_sweeps = stoi(config.at("mc_sweeps"));
        const auto npt_sweep_setting = config.find("mc_sweeps_npt");
        const auto nvt_sweep_setting = config.find("mc_sweeps_nvt");
        const int mc_sweeps_npt = (npt_sweep_setting == config.end())
            ? legacy_mc_sweeps : stoi(npt_sweep_setting->second);
        const int mc_sweeps_nvt = (nvt_sweep_setting == config.end())
            ? legacy_mc_sweeps : stoi(nvt_sweep_setting->second);

        System simulation(config);
        if (resuming) simulation.load_last_structure(restart_file.string());
        else simulation.set_config_random();
        std::filesystem::create_directories(output_dir);
        std::filesystem::current_path(output_dir);
        simulation.mc_npt_annealing(
            pressure_end, packing_fraction_end, mc_sweeps_npt,
            mc_sweeps_nvt, pressure_start);
    }
    catch (const exception& error)
    {
        cerr << "Simulation error: " << error.what() << '\n';
        return 1;
    }

    cout << "NPT simulation used "
        << static_cast<double>(clock() - start) / CLOCKS_PER_SEC / 60.0
        << " minutes.\n";
    return 0;
}
