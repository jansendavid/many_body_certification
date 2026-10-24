#pragma once

#include <chrono>
#include <cmath>
#include <limits>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "fusion.h"
#include "operator_operations.hpp"
#include "sos/complex_momentum_dual_double.hpp"

enum class energy_shell_status
{
  certified_empty,
  feasible_inconclusive,
  numerical_unknown
};

inline const char *to_string(energy_shell_status status)
{
  switch (status)
  {
    case energy_shell_status::certified_empty:
      return "certified_empty";
    case energy_shell_status::feasible_inconclusive:
      return "feasible_inconclusive";
    default:
      return "numerical_unknown";
  }
}

struct energy_shell_options
{
  double E_low{0.};
  double E_up{0.};
  stationarity_level stationarity{stationarity_level::basis};
  double solver_tolerance{1e-8};
  bool verbose{false};
};

struct energy_shell_result
{
  energy_shell_status status{energy_shell_status::numerical_unknown};
  mosek::fusion::ProblemStatus solver_status{
      mosek::fusion::ProblemStatus::Unknown};
  double runtime_seconds{0.};
  std::size_t scalar_moments{0};
  std::vector<int> ordinary_block_sizes;
  std::vector<int> lower_block_sizes;
  std::vector<int> upper_block_sizes;
  std::size_t stationarity_constraints{0};
  double primal_residual{std::numeric_limits<double>::quiet_NaN()};
  double dual_residual{std::numeric_limits<double>::quiet_NaN()};
  std::string message;
};

template <typename Lattice>
class energy_shell_relaxation
    : public momentum_symmetry_solver_dual_double<Lattice>
{
  using base_type = momentum_symmetry_solver_dual_double<Lattice>;
  energy_shell_options options_;
  bool constraints_built_{false};
  std::size_t stationarity_constraints_{0};
  std::vector<int> shell_block_sizes_;
  mosek::fusion::Parameter::t E_low_parameter_;
  mosek::fusion::Parameter::t E_up_parameter_;

  std::vector<SumOfOperators> stationarity_operator_sums() const
  {
    std::vector<SumOfOperators> constraints;
    if (options_.stationarity == stationarity_level::none)
      return constraints;

    const auto append_commutator = [&](const op_vec &op,
                                       auto &destination) {
      SumOfOperators observable;
      observable.insert(operator_and_coeff({1., 0.}, op));
      auto commutator = compute_commutator(
          *this->lattice_.energy_shell_hamiltonian_, observable);
      if (!commutator.get_terms().empty())
        destination.push_back(std::move(commutator));
    };

    if (options_.stationarity == stationarity_level::basis)
    {
      for (const auto &sector : this->lattice_.states_)
        for (const auto &subsector : sector.second)
          for (const auto &op : subsector.second)
            append_commutator(op, constraints);
      return constraints;
    }

    for (const auto &sector : this->lattice_.energy_shell_states_)
    {
      std::vector<op_vec> operators;
      for (const auto &subsector : sector.second)
        operators.insert(operators.end(), subsector.second.begin(),
                         subsector.second.end());
      for (const auto &left : operators)
        for (const auto &right : operators)
          for (int dx = 0; dx < this->lattice_.Lx_; ++dx)
            for (int dy = 0; dy < this->lattice_.Ly_; ++dy)
            {
              op_vec product = dagger_operator(left);
              for (const auto &factor : right)
              {
                auto translated = factor;
                auto site = translated.get_site();
                site[site.size() - 2] =
                    (site[site.size() - 2] + dx) % this->lattice_.Lx_;
                site[site.size() - 1] =
                    (site[site.size() - 1] + dy) % this->lattice_.Ly_;
                translated.set_site(site);
                product.push_back(std::move(translated));
              }
              auto [phase, normal] = get_normal_form(std::move(product));
              SumOfOperators observable;
              observable.insert(operator_and_coeff(phase, std::move(normal)));
              auto commutator = compute_commutator(
                  *this->lattice_.energy_shell_hamiltonian_, observable);
              if (!commutator.get_terms().empty())
                constraints.push_back(std::move(commutator));
            }
    }
    return constraints;
  }

  std::set<std::vector<double>> stationarity_rows() const
  {
    auto sums = stationarity_operator_sums();
    auto rows = convert_linear_constraints(this->lattice_, sums);
    std::set<std::vector<double>> unique;
    for (auto &row : rows)
    {
      bool nonzero = false;
      for (const double value : row)
        nonzero = nonzero || std::abs(value) > 1e-12;
      if (nonzero)
        unique.insert(std::move(row));
    }
    if (options_.verbose)
    {
      std::cout << "Stationarity: operator equations=" << sums.size()
                << ", real/imaginary rows=" << rows.size()
                << ", unique nonzero rows=" << unique.size() << std::endl;
      if (unique.empty() && !sums.empty())
      {
        std::cout << "First reduced stationarity equation:" << std::endl;
        for (const auto &[label, term] : sums.front().get_terms())
        {
          (void)label;
          const auto relation = this->lattice_.TI_map_.at(
              key_dir_pos(term.get_op()));
          std::cout << "  " << term.get_coeff() << " "
                    << print_op(term.get_op()) << " -> "
                    << relation.second << " "
                    << op_key_label(relation.first) << std::endl;
        }
      }
    }
    return unique;
  }

  template <typename Lookup>
  mosek::fusion::Expression::t sparse_linear_block(int dimension, Lookup lookup)
  {
    if (dimension <= 0 || dimension > 46340)
      throw std::overflow_error("invalid PSD block dimension");
    std::vector<int> rows, columns;
    std::vector<double> values;
    for (const auto &[moment, index] : this->lattice_.variable_map_)
    {
      if (moment == "0")
        continue;
      const matrix_organizer *matrix = lookup(moment);
      if (!matrix || !matrix->has_elements_)
        continue;
      for (std::size_t i = 0; i < matrix->matrix_values.size(); ++i)
      {
        const double value = matrix->matrix_values[i];
        if (std::abs(value) <= 1e-9)
          continue;
        const auto [row, column] = matrix->matrix_positions[i];
        if (row < 0 || column < 0 || row >= dimension || column >= dimension)
          throw std::out_of_range("coefficient outside PSD block");
        rows.push_back(row * dimension + column);
        columns.push_back(index);
        values.push_back(value);
      }
    }
    if (values.empty()) return nullptr;
    // vec(sum_j y_j A_j) = C y, using Fusion's row-major reshape.
    // A single sparse multiplication avoids one expression tree per moment.
    const auto coefficients = mosek::fusion::Matrix::sparse(
        dimension * dimension, this->lattice_.variable_map_.size(),
        monty::new_array_ptr<int>(rows), monty::new_array_ptr<int>(columns),
        monty::new_array_ptr<double>(values));
    return mosek::fusion::Expr::reshape(
        mosek::fusion::Expr::mul(coefficients, this->y_), dimension, dimension);
  }

  mosek::fusion::Expression::t linear_block(
      const shell_coefficients &coefficients,
      int sector, int kx, int ky, int dimension)
  {
    return sparse_linear_block(dimension,
        [&](const std::string &moment) -> const matrix_organizer * {
      const auto found = coefficients.find(moment);
      if (found == coefficients.end()) return nullptr;
      const auto block = found->second.find({sector, kx, ky});
      return block == found->second.end() ? nullptr : &block->second;
    });
  }

public:
  energy_shell_relaxation(
      Lattice &lattice, mosek::fusion::Model::t model,
      const energy_shell_options &options, rdms_struct rdms = {},
      bool U1 = false)
      : base_type(lattice, model, rdms, U1, false, true),
        options_(options)
  {
    if (!lattice.energy_shell_hamiltonian_)
      throw std::invalid_argument(
          "energy-shell relaxation requires an operator Hamiltonian");
    E_low_parameter_ = this->M_->parameter("shell_E_low");
    E_up_parameter_ = this->M_->parameter("shell_E_up");
    set_window(options.E_low, options.E_up);
  }

  void set_window(double low, double up)
  {
    if (!std::isfinite(low) || !std::isfinite(up) || low > up)
      throw std::invalid_argument("require finite E_low <= E_up");
    E_low_parameter_->setValue(low);
    E_up_parameter_->setValue(up);
    options_.E_low = low;
    options_.E_up = up;
  }

  void build_constraints()
  {
    if (constraints_built_)
      return;
    const auto rows = stationarity_rows();
    stationarity_constraints_ = rows.size();
    if (!rows.empty())
      this->set_linear_constraints_vec(rows);

    for (const auto &[sector, block] : this->sectors_)
      for (int kx = 0; kx < this->lattice_.Lx_; ++kx)
        for (int ky = 0; ky < this->lattice_.Ly_; ++ky)
        {
          const int dimension = 2 * block.block_shifts[kx][ky];
          if (dimension == 0) continue;
          auto ordinary = sparse_linear_block(dimension,
              [&](const std::string &moment) -> const matrix_organizer * {
            const auto found = this->As_.find(moment);
            if (found == this->As_.end()) return nullptr;
            return &found->second.at(sector).at(kx).at(ky);
          });
          if (ordinary.get() != nullptr)
            this->M_->constraint(ordinary, mosek::fusion::Domain::inPSDCone());
        }
    // RDM and stationarity constraints retain their existing implementation.
    base_type::fix_constrains(false);

    for (auto &sector : this->sectors_)
      for (int kx = 0; kx < this->lattice_.Lx_; ++kx)
        for (int ky = 0; ky < this->lattice_.Ly_; ++ky)
        {
          const int complex_dimension =
              sector.second.energy_shell_block_shifts[kx][ky];
          if (complex_dimension == 0)
            continue;
          const int dimension = 2 * complex_dimension;
          auto moment = linear_block(this->energy_shell_moment_As_,
                                     sector.first, kx, ky, dimension);
          if (moment.get() == nullptr)
            continue;
          auto inserted = linear_block(this->energy_shell_As_,
                                       sector.first, kx, ky, dimension);
          if (inserted.get() == nullptr)
            inserted = mosek::fusion::Expr::mul(0., moment);

          auto lower = mosek::fusion::Expr::sub(
              inserted, mosek::fusion::Expr::mul(E_low_parameter_, moment));
          auto upper = mosek::fusion::Expr::sub(
              mosek::fusion::Expr::mul(E_up_parameter_, moment), inserted);
          this->M_->constraint(lower, mosek::fusion::Domain::inPSDCone());
          this->M_->constraint(upper, mosek::fusion::Domain::inPSDCone());
          shell_block_sizes_.push_back(complex_dimension);
        }

    this->M_->objective(mosek::fusion::ObjectiveSense::Minimize,
                        mosek::fusion::Expr::constTerm(0.));
    this->M_->setSolverParam("intpntCoTolPfeas", options_.solver_tolerance);
    this->M_->setSolverParam("intpntCoTolDfeas", options_.solver_tolerance);
    constraints_built_ = true;
    // make_matrix and new_array_ptr copy the coefficient data into Fusion.
    // The assembled model and its endpoint parameters no longer use these
    // construction tables. Keep TI relations for callers adding RDMs later.
    this->As_.clear();
    this->energy_shell_As_.clear();
    this->energy_shell_moment_As_.clear();
    this->linear_constraint_rows_.clear();
    this->linear_constraint_rows_.shrink_to_fit();
    this->lattice_.energy_shell_entry_cache_.clear();
    this->lattice_.energy_shell_entry_cache_.rehash(0);
    this->lattice_.clear_caches();
  }

  energy_shell_result solve_feasibility()
  {
    build_constraints();
    energy_shell_result result;
    result.scalar_moments = this->lattice_.variable_map_.size();
    result.stationarity_constraints = stationarity_constraints_;
    result.lower_block_sizes = shell_block_sizes_;
    result.upper_block_sizes = shell_block_sizes_;
    for (const auto &[sector, block] : this->sectors_)
    {
      (void)sector;
      for (const auto &by_y : block.block_shifts)
        for (const int size : by_y)
          if (size > 0)
            result.ordinary_block_sizes.push_back(size);
    }

    const auto start = std::chrono::steady_clock::now();
    try
    {
      this->M_->solve();
      result.solver_status = this->M_->getProblemStatus();
      try
      {
        result.primal_residual =
            this->M_->getSolverDoubleInfo("intpntPrimalFeas");
        result.dual_residual =
            this->M_->getSolverDoubleInfo("intpntDualFeas");
      }
      catch (const std::exception &)
      {
        // Some termination paths do not expose interior-point residuals.
      }
      if (result.solver_status ==
          mosek::fusion::ProblemStatus::PrimalInfeasible)
      {
        result.status = energy_shell_status::certified_empty;
        result.message =
            "SDP infeasible: the shell is certified empty, assuming the "
            "relaxation and solver certificate are correct.";
      }
      else
      {
        const auto primal = this->M_->getPrimalSolutionStatus();
        if (primal == mosek::fusion::SolutionStatus::Optimal ||
            primal == mosek::fusion::SolutionStatus::Feasible)
        {
          result.status = energy_shell_status::feasible_inconclusive;
          result.message =
              "SDP feasible: inconclusive at finite relaxation level; this "
              "does not prove that an eigenvalue exists in the shell.";
        }
        else
        {
          result.status = energy_shell_status::numerical_unknown;
          result.message = "Solver returned no trustworthy feasibility or "
                           "primal-infeasibility certificate.";
        }
      }
    }
    catch (const std::exception &error)
    {
      result.status = energy_shell_status::numerical_unknown;
      result.message = error.what();
    }
    result.runtime_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    return result;
  }
};
