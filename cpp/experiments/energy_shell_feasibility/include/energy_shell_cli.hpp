#pragma once

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "energy_shell_relaxation.hpp"
#include "lattices.hpp"
#include "spin_hamiltonians_TIsym.hpp"
#include "symmetries.hpp"

struct energy_shell_cli_options
{
  std::string model{"tfi1d"};
  int dimension{1};
  int L{4};
  int Lx{2};
  int Ly{2};
  std::string boundary{"periodic"};
  double E_low{-1.};
  double E_up{1.};
  int moment_level{2};
  int shell_level{1};
  stationarity_level stationarity{stationarity_level::basis};
  std::string symmetry_sector{"none"};
  std::string output;
  double solver_tolerance{1e-8};
  int solver_threads{0};
  double solver_max_time{0.};
  double J{-1.};
  double field{-1.};
  double Delta{1.};
  bool verbose{false};
  bool use_block_diagonalization{true};
};

inline stationarity_level parse_stationarity(const std::string &value)
{
  if (value == "none") return stationarity_level::none;
  if (value == "basis") return stationarity_level::basis;
  if (value == "pairwise") return stationarity_level::pairwise;
  throw std::invalid_argument(
      "--stationarity-level must be none, basis, or pairwise");
}

inline energy_shell_cli_options parse_energy_shell_cli(
    int argc, char **argv)
{
  energy_shell_cli_options options;
  const auto value_after = [&](int &index) -> std::string {
    if (++index >= argc)
      throw std::invalid_argument(std::string("missing value after ") +
                                  argv[index - 1]);
    return argv[index];
  };
  for (int index = 1; index < argc; ++index)
  {
    const std::string argument = argv[index];
    if (argument == "--model") options.model = value_after(index);
    else if (argument == "--dimension")
      options.dimension = std::stoi(value_after(index));
    else if (argument == "--L") options.L = std::stoi(value_after(index));
    else if (argument == "--Lx") options.Lx = std::stoi(value_after(index));
    else if (argument == "--Ly") options.Ly = std::stoi(value_after(index));
    else if (argument == "--boundary") options.boundary = value_after(index);
    else if (argument == "--E-low") options.E_low = std::stod(value_after(index));
    else if (argument == "--E-up") options.E_up = std::stod(value_after(index));
    else if (argument == "--moment-level")
      options.moment_level = std::stoi(value_after(index));
    else if (argument == "--shell-level")
      options.shell_level = std::stoi(value_after(index));
    else if (argument == "--stationarity-level")
      options.stationarity = parse_stationarity(value_after(index));
    else if (argument == "--symmetry-sector")
      options.symmetry_sector = value_after(index);
    else if (argument == "--output") options.output = value_after(index);
    else if (argument == "--solver-tolerance")
      options.solver_tolerance = std::stod(value_after(index));
    else if (argument == "--solver-threads")
      options.solver_threads = std::stoi(value_after(index));
    else if (argument == "--solver-max-time")
      options.solver_max_time = std::stod(value_after(index));
    else if (argument == "--J") options.J = std::stod(value_after(index));
    else if (argument == "--field")
      options.field = std::stod(value_after(index));
    else if (argument == "--Delta")
      options.Delta = std::stod(value_after(index));
    else if (argument == "--verbose") options.verbose = true;
    else if (argument == "--no-block-diagonalization")
      options.use_block_diagonalization = false;
    else if (argument == "--help")
      throw std::invalid_argument(
          "options: --model tfi1d|xxz1d|xxz2d --dimension 1|2 "
          "--L N --Lx N --Ly N --boundary periodic --E-low E --E-up E "
          "--moment-level N --shell-level N --stationarity-level "
          "none|basis|pairwise --symmetry-sector none --output FILE "
          "--solver-tolerance T --solver-threads N --solver-max-time SECONDS "
          "--J J --field H --Delta D --verbose "
          "--no-block-diagonalization");
    else
      throw std::invalid_argument("unknown option: " + argument);
  }
  if (options.boundary != "periodic")
    throw std::invalid_argument(
        "only periodic boundaries are supported by the current lattice path");
  if (options.solver_threads < 0 || !std::isfinite(options.solver_max_time) ||
      options.solver_max_time < 0.)
    throw std::invalid_argument("solver threads and maximum time must be nonnegative");
  if (options.symmetry_sector != "none")
    throw std::invalid_argument(
        "physical Hilbert-space symmetry-sector targeting is not supported");
  if (options.moment_level < 1 || options.moment_level > 4 ||
      options.shell_level < 1 || options.shell_level > options.moment_level)
    throw std::invalid_argument(
        "require 1 <= shell-level <= moment-level <= 4");
  if ((options.model == "xxz2d" && options.dimension != 2) ||
      (options.model != "xxz2d" && options.dimension != 1))
    throw std::invalid_argument(
        "--dimension must agree with the selected 1D or 2D model");
  return options;
}

inline basis_structure_with_sub build_energy_shell_basis(
    const energy_shell_cli_options &options)
{
  const int Lx = options.model == "xxz2d" ? options.Lx : 1;
  const int Ly = options.model == "xxz2d" ? options.Ly : options.L;
  auto sectors = get_sector_map();
  auto states = get_states_with_sub();
  get_order_one_monomials_double(states, sectors, Lx, Ly, true);
  if (options.moment_level >= 2)
  {
    if (options.model == "xxz2d")
      get_order_two_monomials_double(
          states, sectors, Lx, Ly, Ly - 1, Lx - 1, 0, 0, true);
    else
      get_order_two_monomials_1d_double(
          states, sectors, Lx, Ly, Ly / 2, true);
  }
  if (options.moment_level >= 3)
  {
    if (options.model == "xxz2d")
      get_order_three_monomials_double(states, sectors, Lx, Ly, true);
    else
      get_order_three_monomials_1d_double(states, sectors, Lx, Ly, true);
  }
  if (options.moment_level >= 4)
  {
    if (options.model == "xxz2d")
      get_order_four_monomials_double(states, sectors, Lx, Ly, true);
    else
      get_order_four_monomials_1d_double(states, sectors, Lx, Ly, true);
  }

  if (options.model == "tfi1d" && options.use_block_diagonalization)
  {
    basis_structure_with_sub parity_states;
    for (int sector = 0; sector < 2; ++sector)
      for (int subsector = 0; subsector < 2; ++subsector)
        parity_states[sector][subsector] = {};
    for (const auto &sector : states)
      for (const auto &subsector : sector.second)
        for (const auto &op : subsector.second)
          parity_states[get_sec_tfi(op) == 1 ? 0 : 1][subsector.first]
              .push_back(op);
    return parity_states;
  }
  if (!options.use_block_diagonalization)
  {
    basis_structure_with_sub merged;
    merged[0][0] = {};
    merged[0][1] = {};
    for (const auto &sector : states)
      for (const auto &subsector : sector.second)
        merged[0][subsector.first].insert(
            merged[0][subsector.first].end(), subsector.second.begin(),
            subsector.second.end());
    return merged;
  }
  return states;
}

inline std::string format_block_sizes(const std::vector<int> &sizes)
{
  std::ostringstream output;
  for (std::size_t index = 0; index < sizes.size(); ++index)
  {
    if (index) output << ';';
    output << sizes[index];
  }
  return output.str();
}

// Own all objects for the callback lifetime. Scans update only the endpoints.
template <typename Callback>
inline auto with_energy_shell_case(
    const energy_shell_cli_options &options, Callback &&callback)
{
  if (options.model != "tfi1d" && options.model != "xxz1d" &&
      options.model != "xxz2d")
    throw std::invalid_argument("unknown model: " + options.model);
  auto states = build_energy_shell_basis(options);
  const int Lx = options.model == "xxz2d" ? options.Lx : 1;
  const int Ly = options.model == "xxz2d" ? options.Ly : options.L;
  SumOfOperators hamiltonian = options.model == "tfi1d"
      ? build_periodic_tfi_1d_operator(options.L, options.J, options.field)
      : options.model == "xxz1d"
          ? build_periodic_xxz_1d_operator(options.L, options.J, options.Delta)
          : build_periodic_xxz_2d_operator(
                options.Lx, options.Ly, options.J, options.Delta);

  // square=true also selects the dedicated 1D reflection path whenever one
  // lattice extent is one; square=false would use the 2D axis-swap mirror.
  const bool square_symmetry = true;
  const std::string permutations =
      (options.model == "tfi1d" || !options.use_block_diagonalization)
          ? "None" : "xyz";
  const std::string sign_symmetry = !options.use_block_diagonalization
      ? "None" : options.model == "tfi1d" ? "xy" : "xyz";
  SquareLattice lattice(
      states, Lx, Ly, square_symmetry, false, permutations, sign_symmetry,
      {}, std::nullopt, options.shell_level, hamiltonian,
      options.shell_level, options.stationarity);

  mosek::fusion::Model::t model =
      new mosek::fusion::Model("energy_shell_feasibility");
  auto dispose = monty::finally([&]() { model->dispose(); });
  if (options.solver_threads > 0)
    model->setSolverParam("numThreads", options.solver_threads);
  if (options.solver_max_time > 0.)
    model->setSolverParam("optimizerMaxTime", options.solver_max_time);
  if (options.verbose)
    model->setLogHandler([](const std::string &message) {
      std::cout << message << std::flush;
    });
  energy_shell_options relaxation_options;
  relaxation_options.E_low = options.E_low;
  relaxation_options.E_up = options.E_up;
  relaxation_options.stationarity = options.stationarity;
  relaxation_options.solver_tolerance = options.solver_tolerance;
  relaxation_options.verbose = options.verbose;
  energy_shell_relaxation relaxation(
      lattice, model, relaxation_options, rdms_struct{}, false);
  return callback(relaxation);
}

inline energy_shell_result run_energy_shell_case(
    const energy_shell_cli_options &options)
{
  return with_energy_shell_case(options, [](auto &relaxation) {
    return relaxation.solve_feasibility();
  });
}
