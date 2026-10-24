#include <algorithm>
#include <cassert>
#include <complex>
#include <iostream>
#include <vector>

#include <Eigen/Dense>

#include "../include/energy_shell_cli.hpp"

Eigen::MatrixXcd exact_matrix(const SumOfOperators &hamiltonian, int sites)
{
  const int dimension = 1 << sites;
  Eigen::MatrixXcd matrix = Eigen::MatrixXcd::Zero(dimension, dimension);
  for (const auto &[label, term] : hamiltonian.get_terms())
  {
    (void)label;
    for (int column = 0; column < dimension; ++column)
    {
      int row = column;
      std::complex<double> amplitude = term.get_coeff();
      for (const auto &factor : term.get_op())
      {
        const int site = factor.pos();
        const bool bit = ((row >> site) & 1) != 0;
        if (factor.get_dir() == "x") row ^= (1 << site);
        else if (factor.get_dir() == "y")
        {
          amplitude *= bit ? std::complex<double>{0., -1.}
                           : std::complex<double>{0., 1.};
          row ^= (1 << site);
        }
        else if (factor.get_dir() == "z") amplitude *= bit ? -1. : 1.;
      }
      matrix(row, column) += amplitude;
    }
  }
  return matrix;
}

std::vector<double> exact_eigenvalues(const SumOfOperators &hamiltonian,
                                      int sites)
{
  const auto matrix = exact_matrix(hamiltonian, sites);
  assert((matrix - matrix.adjoint()).norm() < 1e-10);
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(matrix);
  assert(solver.info() == Eigen::Success);
  return {solver.eigenvalues().data(),
          solver.eigenvalues().data() + solver.eigenvalues().size()};
}

bool exact_shell_occupied(const std::vector<double> &eigenvalues,
                          double low, double up, double tolerance = 1e-10)
{
  return std::any_of(eigenvalues.begin(), eigenvalues.end(),
      [&](double energy) {
        return energy >= low - tolerance && energy <= up + tolerance;
      });
}

void test_operator_insertion_hermiticity()
{
  const auto hamiltonian = build_periodic_tfi_1d_operator(3, -1., -0.7);
  const auto hamiltonian_matrix = exact_matrix(hamiltonian, 3);
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> eigensolver(
      hamiltonian_matrix);
  assert(eigensolver.info() == Eigen::Success);
  const int eigen_index = 3;
  const double energy = eigensolver.eigenvalues()[eigen_index];
  const Eigen::VectorXcd eigenstate = eigensolver.eigenvectors().col(
      eigen_index);
  const std::vector<int> offset{1, 3};
  const std::vector<op_vec> basis{
      {spin_op("x", {0, 0}, offset)},
      {spin_op("y", {0, 1}, offset)},
      {spin_op("z", {0, 2}, offset)}};
  Eigen::MatrixXcd moment = Eigen::MatrixXcd::Zero(
      basis.size(), basis.size());
  Eigen::MatrixXcd inserted = Eigen::MatrixXcd::Zero(
      basis.size(), basis.size());
  for (std::size_t a = 0; a < basis.size(); ++a)
    for (std::size_t b = 0; b < basis.size(); ++b)
    {
      SumOfOperators left_sum;
      left_sum.insert(operator_and_coeff({1., 0.}, basis[a]));
      SumOfOperators right_sum;
      right_sum.insert(operator_and_coeff({1., 0.}, basis[b]));
      const auto left_matrix = exact_matrix(left_sum, 3);
      const auto right_matrix = exact_matrix(right_sum, 3);
      const auto expansion = build_hamiltonian_insertion_entry(
          basis[a], basis[b], hamiltonian);
      const auto expanded_matrix = exact_matrix(expansion, 3);
      const auto expected = left_matrix.adjoint() * right_matrix *
                            hamiltonian_matrix;
      assert((expanded_matrix - expected).norm() < 1e-10);
      moment(a, b) = (eigenstate.adjoint() * left_matrix.adjoint() *
                      right_matrix * eigenstate)(0, 0);
      inserted(a, b) = (eigenstate.adjoint() * expanded_matrix *
                        eigenstate)(0, 0);
    }
  assert((moment - moment.adjoint()).norm() < 1e-10);
  assert((inserted - inserted.adjoint()).norm() < 1e-10);
  assert((inserted - energy * moment).norm() < 1e-9);
}

void test_exact_indexing()
{
  const auto chain = build_periodic_tfi_1d_operator(3, -1., -0.5);
  assert(chain.get_terms().size() == 6);
  int xx_terms = 0;
  int z_terms = 0;
  for (const auto &[label, term] : chain.get_terms())
  {
    if (term.get_op().size() == 2)
    {
      assert(term.get_op()[0].get_dir() == "x");
      assert(term.get_op()[1].get_dir() == "x");
      ++xx_terms;
    }
    else
    {
      assert(term.get_op().size() == 1);
      assert(term.get_op()[0].get_dir() == "z");
      ++z_terms;
    }
    for (const auto &factor : term.get_op())
      assert(factor.pos() >= 0 && factor.pos() < 3);
  }
  assert(xx_terms == 3 && z_terms == 3);

  const std::vector<int> offset{1, 3};
  const op_vec x{{spin_op("x", {0, 0}, offset)}};
  const op_vec y{{spin_op("y", {0, 0}, offset)}};
  const op_vec z{{spin_op("z", {0, 0}, offset)}};
  assert(get_sec_tfi(x) == -1 && get_sec_tfi(y) == -1);
  assert(get_sec_tfi(z) == 1);
  assert(is_zero_signsym_xy(x));
  assert(!is_zero_signsym_xy(op_vec{
      spin_op("x", {0, 0}, offset), spin_op("y", {0, 1}, offset)}));

  const auto square = build_periodic_xxz_2d_operator(2, 2, 1., 0.8);
  assert(!square.get_terms().empty());
  for (const auto &[label, term] : square.get_terms())
    for (const auto &factor : term.get_op())
      assert(factor.pos() >= 0 && factor.pos() < 4);
}

void test_sdp_against_exact_1d()
{
  const auto hamiltonian = build_periodic_tfi_1d_operator(2, -1., -0.6);
  const auto eigenvalues = exact_eigenvalues(hamiltonian, 2);
  energy_shell_cli_options options;
  options.model = "tfi1d";
  options.L = 2;
  options.moment_level = 1;
  options.shell_level = 1;
  options.stationarity = stationarity_level::basis;
  options.solver_tolerance = 1e-7;
  options.J = -1.;
  options.field = -0.6;

  options.E_low = eigenvalues.front() - 1e-6;
  options.E_up = eigenvalues.front() + 1e-6;
  assert(exact_shell_occupied(eigenvalues, options.E_low, options.E_up));
  const auto ground = run_energy_shell_case(options);
  assert(ground.status == energy_shell_status::feasible_inconclusive);
  options.use_block_diagonalization = false;
  const auto unblocked_ground = run_energy_shell_case(options);
  assert(unblocked_ground.status == ground.status);
  options.use_block_diagonalization = true;

  options.E_low = eigenvalues.back() + 2.;
  options.E_up = eigenvalues.back() + 3.;
  assert(!exact_shell_occupied(eigenvalues, options.E_low, options.E_up));
  const auto outside = run_energy_shell_case(options);
  assert(outside.status == energy_shell_status::certified_empty);

  options.E_low = eigenvalues.front();
  options.E_up = eigenvalues.front();
  assert(exact_shell_occupied(eigenvalues, options.E_low, options.E_up));
  const auto zero_width = run_energy_shell_case(options);
  assert(zero_width.status != energy_shell_status::certified_empty);

  const double between = 0.5 * (eigenvalues[1] + eigenvalues[2]);
  assert(!exact_shell_occupied(eigenvalues, between, between));
  options.E_low = between;
  options.E_up = between;
  const auto zero_width_empty = run_energy_shell_case(options);
  // A weak relaxation may be feasible; only infeasibility is a certificate.
  assert(zero_width_empty.status != energy_shell_status::numerical_unknown);
}

void test_sdp_against_exact_2d()
{
  const auto hamiltonian = build_periodic_xxz_2d_operator(2, 2, 1., 0.7);
  const auto eigenvalues = exact_eigenvalues(hamiltonian, 4);
  energy_shell_cli_options options;
  options.model = "xxz2d";
  options.dimension = 2;
  options.Lx = 2;
  options.Ly = 2;
  options.moment_level = 1;
  options.shell_level = 1;
  options.stationarity = stationarity_level::basis;
  options.solver_tolerance = 1e-7;
  options.J = 1.;
  options.Delta = 0.7;
  const double excited = eigenvalues[eigenvalues.size() / 2];
  options.E_low = excited - 1e-6;
  options.E_up = excited + 1e-6;
  assert(exact_shell_occupied(eigenvalues, options.E_low, options.E_up));
  const auto result = run_energy_shell_case(options);
  assert(result.status == energy_shell_status::feasible_inconclusive);
  options.use_block_diagonalization = false;
  const auto unblocked = run_energy_shell_case(options);
  assert(unblocked.status == result.status);
}

void test_coefficient_compaction()
{
  matrix_organizer matrix;
  matrix.add_values({0, 0}, 1.);
  matrix.add_values({0, 0}, -1.);
  matrix.add_values({0, 1}, 1e-9); // make_matrix excludes the boundary
  matrix.add_values({1, 0}, 2e-9);
  matrix.add_values({1, 1}, -3.);
  matrix.compact();
  assert(matrix.has_elements_);
  assert((matrix.matrix_positions == std::vector<int_pair>{{1, 0}, {1, 1}}));
  assert((matrix.matrix_values == std::vector<double>{2e-9, -3.}));
  matrix.compact(); // idempotent
  assert(matrix.matrix_values.size() == 2);
  matrix_organizer zero;
  zero.add_values({0, 0}, 1.);
  zero.add_values({0, 0}, -1.);
  zero.compact();
  assert(!zero.has_elements_ && zero.matrix_values.empty());
}

void test_repeated_windows()
{
  for (int length : {3, 4, 5})
    for (int shell_level : {1, 2})
    {
      energy_shell_cli_options options;
      options.L = length;
      options.J = -1.;
      options.field = -0.7;
      options.moment_level = 2;
      options.shell_level = shell_level;
      const auto energies = exact_eigenvalues(
          build_periodic_tfi_1d_operator(length, options.J, options.field), length);
      const double ground = energies.front();
      const double middle = energies[energies.size() / 2];
      const double top = energies.back();
      const std::vector<std::pair<double, double>> windows{
          {ground - 1e-4, ground + 1e-4}, // A: occupied
          {top + 1., top + 2.},           // B: provably empty
          {ground - 1e-4, ground + 1e-4}, // A again
          {middle - 1e-4, middle + 1e-4},
          {top - 1e-4, top + 1e-4},
          {ground, ground}};             // zero width
      std::vector<energy_shell_result> fresh;
      for (const auto &[low, up] : windows)
      {
        options.E_low = low;
        options.E_up = up;
        fresh.push_back(with_energy_shell_case(options, [](auto &relaxation) {
          relaxation.M_->setSolverParam("numThreads", 1);
          return relaxation.solve_feasibility();
        }));
      }
      with_energy_shell_case(options, [&](auto &relaxation) {
        relaxation.M_->setSolverParam("numThreads", 1);
        // Invalid updates must leave both parameters unchanged.
        for (const auto &[low, up] : std::vector<std::pair<double, double>>{
                 {1., -1.}, {0., std::numeric_limits<double>::infinity()},
                 {std::numeric_limits<double>::quiet_NaN(), 0.}})
        {
          bool rejected = false;
          try { relaxation.set_window(low, up); }
          catch (const std::invalid_argument &) { rejected = true; }
          assert(rejected);
        }
        for (std::size_t i = 0; i < windows.size(); ++i)
        {
          relaxation.set_window(windows[i].first, windows[i].second);
          const auto reused = relaxation.solve_feasibility();
          assert(reused.status == fresh[i].status);
          assert(reused.scalar_moments == fresh[i].scalar_moments);
          assert(reused.stationarity_constraints == fresh[i].stationarity_constraints);
          assert(reused.ordinary_block_sizes == fresh[i].ordinary_block_sizes);
          assert(reused.lower_block_sizes == fresh[i].lower_block_sizes);
          assert(reused.upper_block_sizes == fresh[i].upper_block_sizes);
          assert(reused.status == (i == 1
              ? energy_shell_status::certified_empty
              : energy_shell_status::feasible_inconclusive));
          assert(relaxation.As_.empty());
          assert(relaxation.energy_shell_As_.empty());
          assert(relaxation.energy_shell_moment_As_.empty());
          assert(relaxation.lattice_.energy_shell_entry_cache_.empty());
        }
      });
    }
}

int main()
{
  test_operator_insertion_hermiticity();
  test_exact_indexing();
  test_sdp_against_exact_1d();
  test_sdp_against_exact_2d();
  test_coefficient_compaction();
  test_repeated_windows();
  std::cout << "energy-shell tests passed\n";
  return 0;
}
