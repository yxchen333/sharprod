#include "system.h"

#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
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

int main()
{
    const clock_t start = clock();

    try
    {
        const Config config = load_config("input/config.txt");

        const auto shape = config.find("particle_shape");
        std::string shape_suffix;
        if (shape == config.end() || shape->second == "EP"
            || shape->second == "ellipse")
        {
            shape_suffix = "EP";
        }
        else if (shape->second == "SRP" || shape->second == "sharp_rod")
        {
            shape_suffix = "SRP";
        }
        else
        {
            throw runtime_error("particle_shape must be EP or SRP.");
        }

        const int particle_count = stoi(config.at("N"));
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

        std::filesystem::path output_dir =
            std::filesystem::path("output")
            / (to_string(particle_length)+to_string(particle_count) + shape_suffix);
        const auto output_run = config.find("output_run");
        if (resuming && output_run == config.end())
            throw runtime_error("A restart requires output_run to preserve the old output.");
        if (output_run != config.end())
        {
            const std::filesystem::path run_name(output_run->second);
            if (run_name.empty() || run_name == "." || run_name == ".."
                || run_name.has_parent_path() || run_name.is_absolute())
                throw runtime_error("output_run must be a single folder name.");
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
        const int mc_sweeps = stoi(config.at("mc_sweeps"));

        System simulation(config);
        if (resuming) simulation.load_last_structure(restart_file.string());
        else simulation.set_config_random();
        std::filesystem::create_directories(output_dir);
        std::filesystem::current_path(output_dir);
        simulation.mc_npt_annealing(
            pressure_end, packing_fraction_end, mc_sweeps, pressure_start);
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
