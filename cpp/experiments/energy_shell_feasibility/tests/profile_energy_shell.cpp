// Build this same source against a preserved pre-change include tree to compare
// the actual coefficients, indexing, block sizes, peak RSS and solve results.
// Usage: profile_energy_shell L MOMENT SHELL DUMP_OR_DASH coefficients|build|solve
#include <fstream>
#include <iomanip>
#include <sys/resource.h>
#include "energy_shell_cli.hpp"

void report_peak(const char *stage)
{
  rusage usage{};
  if (getrusage(RUSAGE_SELF, &usage) != 0)
    throw std::runtime_error("getrusage failed");
  // macOS reports bytes, Linux reports KiB.
#ifdef __APPLE__
  const double mib = usage.ru_maxrss / (1024. * 1024.);
#else
  const double mib = usage.ru_maxrss / 1024.;
#endif
  std::cout << "peak_rss_mib," << stage << ',' << mib << std::endl;
}

void dump_matrix(std::ostream &out, const std::string &kind,
                 const std::string &moment, int sector, int kx, int ky,
                 const matrix_organizer &matrix)
{
  std::map<int_pair, double> ordered;
  for (std::size_t i = 0; i < matrix.matrix_values.size(); ++i)
    if (std::abs(matrix.matrix_values[i]) > 1e-9)
      ordered[matrix.matrix_positions[i]] = matrix.matrix_values[i];
  for (const auto &[position, value] : ordered)
    out << kind << ',' << moment << ',' << sector << ',' << kx << ',' << ky
        << ',' << position.first << ',' << position.second << ',' << value << '\n';
}

void dump_coefficients(std::ostream &out, const std::string &kind,
                       const std::map<std::string, symmetry_sector> &table)
{
  for (const auto &[moment, sectors] : table)
    for (const auto &[sector, by_x] : sectors)
      for (std::size_t kx = 0; kx < by_x.size(); ++kx)
        for (std::size_t ky = 0; ky < by_x[kx].size(); ++ky)
          dump_matrix(out, kind, moment, sector, kx, ky, by_x[kx][ky]);
}

#ifndef ENERGY_SHELL_LEGACY_STORAGE
void dump_coefficients(std::ostream &out, const std::string &kind,
                       const shell_coefficients &table)
{
  for (const auto &[moment, blocks] : table)
    for (const auto &[position, matrix] : blocks)
    {
      const auto &[sector, kx, ky] = position;
      dump_matrix(out, kind, moment, sector, kx, ky, matrix);
    }
}
#endif

int main(int argc, char **argv)
{
  try
  {
    if (argc != 6 && argc != 7)
      throw std::invalid_argument(
          "usage: profile_energy_shell L MOMENT SHELL DUMP_OR_DASH "
          "coefficients|build|solve [tfi1d|xxz1d|xxz2d]");
    energy_shell_cli_options options;
    options.L = std::stoi(argv[1]);
    options.moment_level = std::stoi(argv[2]);
    options.shell_level = std::stoi(argv[3]);
    options.J = -1.;
    options.field = -0.7;
    if (argc == 7) options.model = argv[6];
    if (options.model == "xxz2d") options.dimension = 2;
    auto states = build_energy_shell_basis(options);
    auto hamiltonian = options.model == "tfi1d"
        ? build_periodic_tfi_1d_operator(options.L, options.J, options.field)
        : options.model == "xxz1d"
            ? build_periodic_xxz_1d_operator(options.L, options.J, options.Delta)
            : build_periodic_xxz_2d_operator(2, 2, options.J, options.Delta);
    SquareLattice lattice(states, options.dimension == 2 ? 2 : 1,
        options.dimension == 2 ? 2 : options.L, true, false,
        options.model == "tfi1d" ? "None" : "xyz",
        options.model == "tfi1d" ? "xy" : "xyz", {}, std::nullopt,
        options.shell_level, hamiltonian, options.shell_level, options.stationarity);
    mosek::fusion::Model::t model = new mosek::fusion::Model("profile_shell");
    auto dispose = monty::finally([&]() { model->dispose(); });
    energy_shell_options bounds;
    // This interval lies below the elementary operator-norm lower bound.
    // No exact spectrum is needed for a known-empty benchmark window.
    bounds.E_low = -2. * options.L - 2.;
    bounds.E_up = -2. * options.L - 1.;
    energy_shell_relaxation relaxation(lattice, model, bounds);
    model->setSolverParam("numThreads", 1);
    report_peak("coefficients");
    if (std::string(argv[4]) != "-")
    {
      std::ofstream out(argv[4]);
      if (!out) throw std::runtime_error("cannot open coefficient dump");
      out << std::setprecision(17);
      for (const auto &[moment, index] : lattice.variable_map_)
        out << "variable," << moment << ',' << index << '\n';
      for (const auto &[sector, block] : relaxation.sectors_)
        for (int kx = 0; kx < lattice.Lx_; ++kx)
          for (int ky = 0; ky < lattice.Ly_; ++ky)
            out << "dimension," << sector << ',' << kx << ',' << ky << ','
                << block.block_shifts[kx][ky] << ','
                << block.energy_shell_block_shifts[kx][ky] << '\n';
      dump_coefficients(out, "ordinary", relaxation.As_);
      dump_coefficients(out, "moment", relaxation.energy_shell_moment_As_);
      dump_coefficients(out, "inserted", relaxation.energy_shell_As_);
      if (!out) throw std::runtime_error("cannot write coefficient dump");
    }
    const std::string action = argv[5];
    if (action != "coefficients" && action != "build" && action != "solve")
      throw std::invalid_argument("invalid profile action");
    if (action != "coefficients")
    {
      relaxation.build_constraints();
      report_peak("constraints");
    }
    if (action == "solve")
    {
      const auto result = relaxation.solve_feasibility();
      report_peak("solve");
      std::cout << to_string(result.status) << ',' << result.scalar_moments
                << ',' << result.stationarity_constraints << ','
                << result.primal_residual << ',' << result.dual_residual << '\n';
      if (result.status != energy_shell_status::certified_empty) return 1;
    }
    return 0;
  }
  catch (const std::exception &error)
  {
    std::cerr << error.what() << '\n';
    return 2;
  }
}
