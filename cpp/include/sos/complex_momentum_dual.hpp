#pragma once
#include "fusion.h"
#include "spins.hpp"
#include "symmetries.hpp"
#include <unordered_map>
#include <memory>
#include "util.hpp"
#include "lattices.hpp"
#include <cassert>
#include "reduced_dms.hpp"
#include "operator_operations.hpp"
#include <chrono>
#include <stdexcept>
#include <Eigen/Sparse>
#include <Eigen/SparseQR>
using namespace mosek::fusion;
using namespace monty;

using symmetry_sector = std::map<int, std::vector<std::vector<matrix_organizer>>>;

template <typename Lattice>
class momentum_block
{
public:
  int sign_sector_{0};
  std::vector<std::vector<int>> block_shifts;
	std::vector<std::vector<int>> state_optimality_block_shifts;
  Lattice &lattice_;

  Eigen::MatrixXcd &FTx_;
  Eigen::MatrixXcd &FTy_;

  momentum_block(Lattice &lattice, int sign_sector, Eigen::MatrixXcd &FTx, Eigen::MatrixXcd &FTy)
      : lattice_(lattice), sign_sector_(sign_sector), FTy_(FTy), FTx_(FTx)
  {
  }
  void initialize_blocks_zero(std::map<std::string, symmetry_sector> &As)
  {

    int dim_0 = lattice_.states_[sign_sector_].size() + 1;
    int dim_x = lattice_.states_[sign_sector_].size();
    block_shifts.push_back({});

    // initializing block shifts
    block_shifts[0].push_back(dim_0);
    for (int i = 1; i < lattice_.Ly_; i++)
    {

      block_shifts[0].push_back(dim_x);
    }
   
    for (int i = 1; i < lattice_.Lx_; i++)
    {
      block_shifts.push_back({});
      for (int j = 0; j < lattice_.Ly_; j++)
      {
        block_shifts[i].push_back(dim_x);
      }
    }
 
    As["1"][sign_sector_][0][0].add_values({0, 0}, 1. / 2);
    As["1"][sign_sector_][0][0].add_values({dim_0, dim_0}, 1. / 2);

    int i = 0;
   
    for (auto it = lattice_.states_[sign_sector_].begin(); it != lattice_.states_[sign_sector_].end(); ++it)
    {
      auto op = *it;

      // get normal form
      auto [coeff, nf] = lattice_.get_form_of_TI_map(op);
      // get translation invariant representation

      auto ti_key = op_key_label(lattice_.TI_map_.at(key_dir_pos(nf)).first);

      if (std::abs(coeff.real()) > 1e-9)
      {
        As[ti_key][sign_sector_][0][0].add_values({0, i + 1}, 1. / 2 * coeff.real() * std::sqrt(lattice_.Lx_) * std::sqrt(lattice_.Ly_));
        As[ti_key][sign_sector_][0][0].add_values({i + 1, 0}, 1. / 2 * coeff.real() * std::sqrt(lattice_.Lx_) * std::sqrt(lattice_.Ly_));
        As[ti_key][sign_sector_][0][0].add_values({dim_0, i + 1 + dim_0}, 1. / 2 * coeff.real() * std::sqrt(lattice_.Lx_) * std::sqrt(lattice_.Ly_));
        As[ti_key][sign_sector_][0][0].add_values({i + 1 + dim_0, dim_0}, 1. / 2 * coeff.real() * std::sqrt(lattice_.Lx_) * std::sqrt(lattice_.Ly_));
      }
      else if (std::abs(coeff.imag()) > 1e-9)
      {
        As[ti_key][sign_sector_][0][0].add_values({0, i + 1+dim_0}, -1. / 2 * coeff.imag() * std::sqrt(lattice_.Lx_) * std::sqrt(lattice_.Ly_));
        As[ti_key][sign_sector_][0][0].add_values({i + 1+dim_0, 0}, -1. / 2 * coeff.imag() * std::sqrt(lattice_.Lx_) * std::sqrt(lattice_.Ly_));
        As[ti_key][sign_sector_][0][0].add_values({dim_0, i + 1 }, 1. / 2 * coeff.imag() * std::sqrt(lattice_.Lx_) * std::sqrt(lattice_.Ly_));
        As[ti_key][sign_sector_][0][0].add_values({i + 1 , dim_0}, 1. / 2 * coeff.imag() * std::sqrt(lattice_.Lx_) * std::sqrt(lattice_.Ly_));
      }
      //assert(std::abs(coeff.imag()) < 1e-9);

      i++;
    }
 
    return;
  }
  void initialize_blocks_general()
  {

    int dim_x = lattice_.states_[sign_sector_].size();

    for (int j = 0; j < lattice_.Lx_; j++)
    {
      block_shifts.push_back({});

      for (int i = 0; i < lattice_.Ly_; i++)
      {
        block_shifts[j].push_back(dim_x);
      }
    }

    return;
  }
  void initialize_blocks(std::map<std::string, symmetry_sector> &As)
  {
    if (sign_sector_ == 0)
    {
      initialize_blocks_zero(As);
    }
    else
    {
      initialize_blocks_general();
    }
    return;
  }

	void initialize_state_optimality_block_shifts()
	{
	  const int dimension = static_cast<int>(
		  lattice_.state_optimality_states_[sign_sector_].size());
	  state_optimality_block_shifts.assign(
		  lattice_.Lx_, std::vector<int>(lattice_.Ly_, dimension));
	}

	void generate_state_optimality_block(
		std::map<std::string, symmetry_sector> &state_optimality_As)
	{
	  const int Ly = lattice_.Ly_;
	  const int Lx = lattice_.Lx_;
	  const auto &operators = lattice_.state_optimality_states_[sign_sector_];
	  int row = 0;
	  for (auto first = operators.begin(); first != operators.end(); ++first)
	  {
		int col = row;
		for (auto second = first; second != operators.end(); ++second)
		{
		  for (int pos_y = 0; pos_y < Ly; ++pos_y)
		  {
			for (int pos_x = 0; pos_x < Lx; ++pos_x)
			{
			  const auto &entry = lattice_.get_state_optimality_entry(
				  *first, *second, pos_x, pos_y);
			  for (const auto &[label, term] : entry.get_terms())
			  {
				(void)label;
				const auto normal_key = key_dir_pos(term.get_op());
				const auto relation = lattice_.TI_map_.find(normal_key);
				if (relation == lattice_.TI_map_.end())
				  throw std::logic_error(
					  "missing regular state-optimality TI-map entry: " +
					  op_key_label(normal_key));
				const std::string moment = op_key_label(relation->second.first);
				if (moment == "0")
				  continue;
				const auto canonical_coefficient =
					term.get_coeff() * relation->second.second;

				for (int momentum_y = 0; momentum_y < Ly; ++momentum_y)
				{
				  const auto fourier_y = FTy_(pos_y, momentum_y);
				  for (int momentum_x = 0; momentum_x < Lx; ++momentum_x)
				  {
					const int dim = state_optimality_block_shifts
						[momentum_x][momentum_y];
					const auto total = canonical_coefficient *
						FTx_(pos_x, momentum_x) * fourier_y;
					auto &cell = state_optimality_As[moment][sign_sector_]
						[momentum_x][momentum_y];
					const double re = 0.5 * total.real();
					if (std::abs(re) > 1e-9)
					{
					  cell.add_values({row, col}, re);
					  cell.add_values({row + dim, col + dim}, re);
					  if (row != col)
					  {
						cell.add_values({col, row}, re);
						cell.add_values({col + dim, row + dim}, re);
					  }
					}
					const double im = 0.5 * total.imag();
					if (std::abs(im) > 1e-9)
					{
					  cell.add_values({row, col + dim}, -im);
					  cell.add_values({col, row + dim}, im);
					  if (row != col)
					  {
						cell.add_values({row + dim, col}, im);
						cell.add_values({col + dim, row}, -im);
					  }
					}
				  }
				}
			  }
			}
		  }
		  ++col;
		}
		++row;
	  }
	}

  void generate_block(std::map<std::string, symmetry_sector> &As)
  {
    const int Ly = lattice_.Ly_;
    const int Lx = lattice_.Lx_;
    std::cout<<"start generate block"<<std::endl;
    const int n_states = static_cast<int>(lattice_.states_[sign_sector_].size());
    int i = 0;
    for (auto it1 = lattice_.states_[sign_sector_].begin(); it1 != lattice_.states_[sign_sector_].end(); ++it1)
    {
      int j = i;
      for (auto it2 = it1; it2 != lattice_.states_[sign_sector_].end(); ++it2)
      {
        // generate_G_element_sos depends only on (it1,it2,pos_y,pos_x), not on mat_pos.
        for (int pos_y = 0; pos_y < Ly; ++pos_y)
        {
          for (int pos_x = 0; pos_x < Lx; ++pos_x)
          {
            const auto construct = lattice_.generate_G_element_sos(*it1, *it2, pos_x, pos_y);
            if (construct.op_ == "0")
              continue;

            for (int mat_pos_y = 0; mat_pos_y < Ly; ++mat_pos_y)
            {
              const std::complex<double> ft_y = FTy_(pos_y, mat_pos_y);

              for (int mat_pos_x = 0; mat_pos_x < Lx; ++mat_pos_x)
              {
                const int shift = block_shifts[mat_pos_x][mat_pos_y] % n_states;
                const int dim = block_shifts[mat_pos_x][mat_pos_y];
                const int ii = i + shift;
                const int jj = j + shift;
                const int ii_dim = ii + dim;
                const int jj_dim = jj + dim;

                const std::complex<double> total_prefactor =
                    construct.prefac_ * FTx_(pos_x, mat_pos_x) * ft_y;

                auto &cell = As[construct.op_][sign_sector_][mat_pos_x][mat_pos_y];

                const double re = 0.5 * total_prefactor.real();
                if (std::abs(re) > 1e-9)
                {
                  cell.add_values({ii, jj}, re);
                  cell.add_values({ii_dim, jj_dim}, re);
                  if (i != j)
                  {
                    cell.add_values({jj, ii}, re);
                    cell.add_values({jj_dim, ii_dim}, re);
                  }
                }

                const double im = 0.5 * total_prefactor.imag();
                if (std::abs(im) > 1e-9)
                {
                  cell.add_values({ii, jj + dim}, -im);
                  cell.add_values({jj, ii + dim}, im);
                  if (i != j)
                  {
                    cell.add_values({ii_dim, jj}, im);
                    cell.add_values({jj_dim, ii}, -im);
                  }
                }
              }
            }
          }
        }

        j += 1;
      }
      i += 1;
    }
std::cout<< "out generating block "<<std::endl;
    return;
  }
};
template <typename Lattice>
class momentum_basis
{
  // note, the first sector must contain the unit element
  // solves min(by), with sum_i y_i A_i <<C
public:
  Model::t M_;
  std::map<int, momentum_block<Lattice>> sectors_;

  Eigen::MatrixXcd FTx_;
  Eigen::MatrixXcd FTy_;
  Parameter::t b_;
  Parameter::t energy_vec_; // if b is observable then the energy is stored here
  bool bounding_observable_{false};
  std::map<std::string, Parameter::t> energy_bounds_; // contains two elements, upper bound lower bound
  Lattice &lattice_;
  // enforcing constarans ye nergy_vec_<=E_upper
  // contains the matrices As, for each sign symmetrye we have LxL blocks
  std::map<std::string, symmetry_sector> As_;
	std::map<std::string, symmetry_sector> state_optimality_As_;
  // for the reduced density matrix
  std::map<rdm_operator, std::vector<std::map<std::string, Matrix::t>>> sigmas_;
 
  //Parameter::t P;
  Matrix::t Psp;
  int nr_of_linear_constraints{0};
  bool U1;
	bool enable_state_optimality_conditions_{false};
  momentum_basis(Lattice &lattice, Model::t M, rdms_struct rdms,
				 bool U1=false, bool enable_state_optimality_conditions=false)
		: lattice_(lattice), M_(M), U1(U1),
		  enable_state_optimality_conditions_(enable_state_optimality_conditions)
  {
    std::cout << "start" << std::endl;
    FTx_ = Eigen::MatrixXcd(lattice_.Lx_, lattice_.Lx_);
    for (int i = 0; i < lattice_.Lx_; i++)
    {
      for (int j = 0; j < lattice_.Lx_; j++)
      {
        std::complex<double> phase(0., -2. * i * j * pi / lattice_.Lx_);

        FTx_(i, j) = std::exp(phase);
      }
    }
    FTy_ = Eigen::MatrixXcd(lattice_.Ly_, lattice_.Ly_);
    for (int i = 0; i < lattice_.Ly_; i++)
    {
      for (int j = 0; j < lattice_.Ly_; j++)
      {
        std::complex<double> phase(0., -2. * i * j * pi / lattice_.Ly_);

        FTy_(i, j) = std::exp(phase);
      }
    }
    std::cout << "start initializeing blocks" << std::endl;
    for (auto it = lattice_.states_.begin(); it != lattice_.states_.end(); ++it)
    {

      auto Block = momentum_block(lattice_, it->first, FTx_, FTy_);
      sectors_.insert({it->first, Block});
    }
    std::cout << "start initializeing maps" << std::endl;
    initialize_all_maps(rdms);

    std::cout << "size TI map " << lattice_.TI_map_.size() << std::endl;
    std::cout << "size total refs " << lattice.variable_map_.size() << std::endl;

    for (auto it = lattice.variable_map_.begin(); it != lattice.variable_map_.end(); it++)
    {
      As_.insert({it->first, symmetry_sector()});
	  if (enable_state_optimality_conditions_)
		state_optimality_As_.insert({it->first, symmetry_sector()});
      for (auto it_sign_sector = sectors_.begin(); it_sign_sector != sectors_.end(); ++it_sign_sector)
      {
        As_[it->first][it_sign_sector->first] = {};
		if (enable_state_optimality_conditions_)
		  state_optimality_As_[it->first][it_sign_sector->first] = {};

        for (int i = 0; i < lattice_.Lx_; i++)
        {
          As_[it->first][it_sign_sector->first].push_back({});
		  if (enable_state_optimality_conditions_)
			state_optimality_As_[it->first][it_sign_sector->first].push_back({});
          for (int j = 0; j < lattice_.Ly_; j++)
          {
            As_[it->first][it_sign_sector->first][i].push_back(matrix_organizer());
			if (enable_state_optimality_conditions_)
			  state_optimality_As_[it->first][it_sign_sector->first][i]
				  .push_back(matrix_organizer());
          }
        }
      }
    }
     
    std::cout << "initialze blocks " << std::endl;
    for (auto &sector : sectors_)
    {
    
      sector.second.initialize_blocks(As_);
	  if (enable_state_optimality_conditions_)
		sector.second.initialize_state_optimality_block_shifts();
   
    }
    std::cout << "finished initializeing blocks" << std::endl;
    for (auto it_2 = sectors_.begin(); it_2 != sectors_.end(); ++it_2)
    {
      it_2->second.generate_block(As_);
  
    }
	if (enable_state_optimality_conditions_)
	{
	  std::cout << "Regular state-optimality basis maximum degree: "
				<< lattice_.state_optimality_basis_degree_ << std::endl;
	  for (auto &sector : sectors_)
	  {
		std::cout << "Regular state-optimality sector " << sector.first
				  << " basis dimension: "
				  << sector.second.state_optimality_block_shifts[0][0]
				  << std::endl;
		sector.second.generate_state_optimality_block(state_optimality_As_);
	  }
	  report_state_optimality_matrix_diagnostics();
	}
    std::cout << "finished making the As matrices" << std::endl;

    return;
  };

	void report_state_optimality_matrix_diagnostics() const
	{
	  std::size_t referenced_moments = 0;
	  std::size_t nonzero_blocks = 0;
	  std::size_t stored_entries = 0;
	  double largest_symmetry_discrepancy = 0.;
	  for (const auto &[moment, by_sector] : state_optimality_As_)
	  {
		(void)moment;
		bool referenced = false;
		for (const auto &[sector, by_x] : by_sector)
		{
		  (void)sector;
		  for (const auto &by_y : by_x)
			for (const auto &matrix : by_y)
			{
			  if (!matrix.has_elements_) continue;
			  referenced = true;
			  ++nonzero_blocks;
			  stored_entries += matrix.matrix_positions.size();
			  std::map<int_pair, double> values;
			  for (std::size_t i = 0; i < matrix.matrix_positions.size(); ++i)
				values[matrix.matrix_positions[i]] += matrix.matrix_values[i];
			  for (const auto &[position, value] : values)
			  {
				const auto transposed = values.find(
					{position.second, position.first});
				const double transpose_value =
					transposed == values.end() ? 0. : transposed->second;
				largest_symmetry_discrepancy = std::max(
					largest_symmetry_discrepancy,
					std::abs(value - transpose_value));
			  }
			}
		}
		if (referenced) ++referenced_moments;
	  }
	  std::cout << "Regular state-optimality coefficient matrices: moments="
				<< referenced_moments << ", nonzero blocks=" << nonzero_blocks
				<< ", stored entries=" << stored_entries
				<< ", largest realified symmetry discrepancy="
				<< largest_symmetry_discrepancy << std::endl;
	  if (largest_symmetry_discrepancy > 1e-7)
		throw std::logic_error(
			"regular state-optimality coefficient matrix is not Hermitian");
	}
  void initialize_all_maps(rdms_struct rdms)
  {
	this->lattice_.generate_TI_map(enable_state_optimality_conditions_);
    //this->lattice_.generate_TI_map_canonical();
    std::cout<< "started generating rdm map"<<std::endl;
    if (rdms.size() > 0)
    {

      generate_rdms(rdms);
    }
    std::cout<< "finished generating rdm map"<<std::endl;
    this->lattice_.make_map();

    b_ = M_->parameter("b", lattice_.variable_map_.size());
  }
  void set_b(std::vector<double> b)
  {

    auto a = monty::new_array_ptr<double>(b);
    b_->setValue(a);
    return;
  }
  void set_energy_vec(std::vector<double> energy_vec, double E_upper, double E_lower)
  {
    if (energy_bounds_.size() < 2)
    {
      bounding_observable_ = true;
      energy_vec_ = M_->parameter("energy vec", lattice_.variable_map_.size());
      energy_bounds_["E_upper"] = M_->parameter("E_upper");
      energy_bounds_["E_lower"] = M_->parameter("E_lower");
    }

    auto a = monty::new_array_ptr<double>(energy_vec);
    energy_vec_->setValue(a);

    std::cout << "bounding " << bounding_observable_ << std::endl;
    energy_bounds_["E_upper"]->setValue(E_upper);
    energy_bounds_["E_lower"]->setValue(E_lower);
    std::cout << "bounds up " << *(energy_bounds_["E_upper"]->getValue()) << std::endl;
    std::cout << "bounds low " << *(energy_bounds_["E_lower"]->getValue()) << std::endl;
    std::cout << "diff " << (*(energy_bounds_["E_upper"]->getValue()))[0] - (*(energy_bounds_["E_lower"]->getValue()))[0] << std::endl;

    return;
  }

  void set_linear_constraints_vec(
      const std::set<std::vector<double>> &linear_constraints,
      bool allow_resize = false)
  {
    std::cout<< "start "<<nr_of_linear_constraints<<std::endl;
    const int new_constraint_count =
        static_cast<int>(linear_constraints.size());
    if(nr_of_linear_constraints < 1 || allow_resize)
    {
      nr_of_linear_constraints = new_constraint_count;
    }
    else if (new_constraint_count != nr_of_linear_constraints)
    {
      throw std::logic_error(
          "linear constraint count changed after solver initialization");
    }
  const int m = static_cast<int>(lattice_.variable_map_.size());
const int n = nr_of_linear_constraints;
std::cout<< "m,n="<<m<<","<<n<<std::endl;
// std::vector<double> flat(m * n, 0.0);
  std::vector<int> rows;
  std::vector<int> cols;
  std::vector<double> vals;
int i=0;
for(auto it=linear_constraints.begin(); it!=linear_constraints.end(); ++it)
  {
    if (static_cast<int>(it->size()) != m)
    {
      throw std::invalid_argument(
          "linear constraint length does not match the moment vector");
    }
    for (int j = 0; j < m; ++j)
  {
        // flat[j * n + i] =(*it)[j];
        double v =(*it)[j];

        if (std::abs(v) > 1e-15)
          {
              rows.push_back(j);
              cols.push_back(i);
              vals.push_back(v);
          }
  }
  i++;
}
std::cout<<"end "<<std::endl;
Psp=Matrix::t(Matrix::sparse(
        m,
        n,
        monty::new_array_ptr<int>(rows),
        monty::new_array_ptr<int>(cols),
        monty::new_array_ptr<double>(vals)));
        std::cout<<"mape P "<<std::endl;
//P->setValue(monty::new_array_ptr<double>(flat));
// Eigen::SparseMatrix<double> A(m, n);

// std::vector<Eigen::Triplet<double>> triplets;
// for (size_t k = 0; k < vals.size(); ++k)
// {
//     triplets.emplace_back(rows[k], cols[k], vals[k]);
// }

// A.setFromTriplets(triplets.begin(), triplets.end());

// Eigen::SparseQR<
//     Eigen::SparseMatrix<double>,
//     Eigen::COLAMDOrdering<int>
// > qr;

// qr.compute(A);

// if (qr.info() != Eigen::Success)
// {
//     std::cerr << "Factorization failed\n";
// }

// int r = qr.rank();
// int full = std::min(m, n);
// std::cout<< "size "<<m << " and "<<n <<std::endl;
// std::cout << "rank = " << r << "\n";
// std::cout << "full rank = " << full << "\n";
// std::cout << "is full rank = "
//           << (r == full ? "true" : "false")
//           << std::endl;
  }

  void set_sparse_linear_constraints(
      const sparse_linear_constraints &linear_constraints,
      bool allow_resize = false)
  {
    std::cout << "start " << nr_of_linear_constraints << std::endl;
    const int new_constraint_count =
        static_cast<int>(linear_constraints.size());
    if (nr_of_linear_constraints < 1 || allow_resize)
    {
      nr_of_linear_constraints = new_constraint_count;
    }
    else if (new_constraint_count != nr_of_linear_constraints)
    {
      throw std::logic_error(
          "linear constraint count changed after solver initialization");
    }

    const int m = static_cast<int>(lattice_.variable_map_.size());
    const int n = nr_of_linear_constraints;
    std::cout << "m,n=" << m << "," << n << std::endl;

    std::size_t nonzero_count = 0;
    for (const auto &constraint : linear_constraints)
      nonzero_count += constraint.size();

    std::vector<int> rows;
    std::vector<int> cols;
    std::vector<double> vals;
    rows.reserve(nonzero_count);
    cols.reserve(nonzero_count);
    vals.reserve(nonzero_count);

    int column = 0;
    for (const auto &constraint : linear_constraints)
    {
      for (const auto &[row, value] : constraint)
      {
        if (row < 0 || row >= m)
          throw std::invalid_argument(
              "sparse linear constraint index is outside the moment vector");
        if (std::abs(value) > 1e-15)
        {
          rows.push_back(row);
          cols.push_back(column);
          vals.push_back(value);
        }
      }
      ++column;
    }

    Psp = Matrix::t(Matrix::sparse(
        m,
        n,
        monty::new_array_ptr<int>(rows),
        monty::new_array_ptr<int>(cols),
        monty::new_array_ptr<double>(vals)));
    std::cout << "sparse P: " << vals.size() << " nonzeros" << std::endl;
  }

  void generate_rdms(rdms_struct rdms)
  {
    auto offset = lattice_.states_[0][0][0].offset_;

    std::cout << "rdms size " << rdms.rdms.size() << std::endl;
    for (auto site : rdms.rdms)
    {
      // U1 splits the corrected fermionic density matrix into fixed-number
      // blocks; otherwise impose the corrected full (CP) density matrix.
      auto sigmas_temp = U1
          ? lattice_.generate_rdms_primal_U1(site, offset)
          : lattice_.generate_rdms_primal_cp(site, offset);
      sigmas_.insert({site, std::move(sigmas_temp)});
    
    }
    return;
  }
};
template <typename Lattice>
class momentum_symmetry_solver_dual : public momentum_basis<Lattice>
{
public:
  Variable::t y_;
  Constraint::t linear_constraints_constraint_ = nullptr;
  momentum_symmetry_solver_dual(
	  Lattice &lattice, Model::t M, rdms_struct rdms, bool U1=false,
	  bool enable_state_optimality_conditions=false)
	  : momentum_basis<Lattice>(lattice, M, rdms, U1,
							enable_state_optimality_conditions)
  {
    std::cout << "start " << std::endl;
    y_ = this->M_->variable("T", this->lattice_.variable_map_.size());
    this->M_->constraint(y_, Domain::lessThan(1.0));
    this->M_->constraint(y_, Domain::greaterThan(-1.0));
  
    // fix 1
    std::cout << "start fix one" << std::endl;
    auto el = this->lattice_.variable_map_.at("1");
    this->M_->constraint(y_->index(el), Domain::equalsTo(1.0));
    std::cout << "start fix zero " << std::endl;
    // fix zero
    auto it=this->lattice_.variable_map_.find("0");
    if(it!=this->lattice_.variable_map_.end())
    {
    el = this->lattice_.variable_map_.at("0");
    this->M_->constraint(y_->index(el), Domain::equalsTo(0.0));
    std::cout << "start " << std::endl;
    }
  }

  // The primal moment formulation imposes P^T y = 0, where each column of
  // P is one linear constraint.  Keep this as one vector-valued Fusion
  // constraint so the sparse matrix is never expanded into m*n dense storage.
  void set_linear_constraints_vec(
      const std::vector<std::vector<double>> &linear_constraints)
  {
    momentum_basis<Lattice>::set_linear_constraints_vec(
        linear_constraints, false);
  }

  void set_linear_constraints_vec(
      const std::set<std::vector<double>> &linear_constraints)
  {
    momentum_basis<Lattice>::set_linear_constraints_vec(
        linear_constraints, true);
  }

  void set_sparse_linear_constraints(
      const sparse_linear_constraints &linear_constraints)
  {
    momentum_basis<Lattice>::set_sparse_linear_constraints(
        linear_constraints, true);
  }

  void update_constrains()
  {
    const int n = this->nr_of_linear_constraints;
    if (n == 0)
    {
      if (linear_constraints_constraint_.get() != nullptr)
      {
        linear_constraints_constraint_->remove();
        linear_constraints_constraint_ = nullptr;
      }
      return;
    }

    auto expression = Expr::mul(this->Psp->transpose(), y_);
    if (linear_constraints_constraint_.get() == nullptr)
    {
      linear_constraints_constraint_ = this->M_->constraint(
          expression, Domain::equalsTo(0.0));
    }
    else if (linear_constraints_constraint_->getSize() == n)
    {
      linear_constraints_constraint_->update(expression);
    }
    else
    {
      // The number of independent/deduplicated constraints can change at
      // special parameter values (for example J2=0). Fusion cannot update a
      // constraint to a different shape, so replace only this constraint.
      linear_constraints_constraint_->remove();
      linear_constraints_constraint_ = this->M_->constraint(
          expression, Domain::equalsTo(0.0));
    }
  }

  void fix_constrains()
  {
    // iterate over sign sector
    for (auto sign_symm_sector : this->sectors_)
    {

      for (int i = 0; i < this->lattice_.Lx_; i++)
      {
        for (int j = 0; j < this->lattice_.Ly_; j++)
        {
          std::vector<Expression::t> matrices;

          for (auto op : this->lattice_.variable_map_)
          {
            if (op.first == "0")
            {
              continue;
            }
            if (this->As_[op.first][sign_symm_sector.first][i][j].has_elements_)
            {
              int matrix_dimension = 2 * sign_symm_sector.second.block_shifts[i][j];

              matrices.push_back(Expr::mul(y_->index(op.second), this->As_[op.first][sign_symm_sector.first][i][j].make_matrix(matrix_dimension, matrix_dimension)));
            }
          }

          if (matrices.size() > 0)
          {

            Expression::t ee = matrices[0];
            for (int n = 1; n < matrices.size(); n++)
            {
              ee = Expr::add(ee, matrices[n]);
            }

            this->M_->constraint(ee, Domain::inPSDCone());
          }
        }
      }
    }
    std::cout << "Finished generating the PSD constraints" << std::endl;
	if (this->enable_state_optimality_conditions_)
	{
	  for (auto &sector : this->sectors_)
		for (int i = 0; i < this->lattice_.Lx_; ++i)
		  for (int j = 0; j < this->lattice_.Ly_; ++j)
		  {
			const int dimension =
				2 * sector.second.state_optimality_block_shifts[i][j];
			std::vector<Expression::t> matrices;
			for (const auto &op : this->lattice_.variable_map_)
			{
			  if (op.first == "0") continue;
			  auto &cell = this->state_optimality_As_[op.first]
				  [sector.first][i][j];
			  if (cell.has_elements_)
				matrices.push_back(Expr::mul(
					y_->index(op.second), cell.make_matrix(dimension, dimension)));
			}
			if (matrices.empty()) continue;
			auto expression = matrices.front();
			for (std::size_t k = 1; k < matrices.size(); ++k)
			  expression = Expr::add(expression, matrices[k]);
			this->M_->constraint(expression, Domain::inPSDCone());
		  }
	}
    for(auto& psd_mat:this->sigmas_ )
    {
      for(auto& elements: psd_mat.second)
      {
        const int dim = elements.begin()->second->numRows();
        const int number_of_moments =
            static_cast<int>(this->lattice_.variable_map_.size());
        std::vector<int> rows;
        std::vector<int> cols;
        std::vector<double> vals;

        for (auto& op_string : elements)
        {
          const auto& matrix = op_string.second;
          const int nnz = static_cast<int>(matrix->numNonzeros());
          auto matrix_rows = monty::new_array_ptr<int>(std::vector<int>(nnz));
          auto matrix_cols = monty::new_array_ptr<int>(std::vector<int>(nnz));
          auto matrix_vals = monty::new_array_ptr<double>(std::vector<double>(nnz));
          matrix->getDataAsTriplets(matrix_rows, matrix_cols, matrix_vals);
          const int moment =
              this->lattice_.variable_map_.at(op_string.first);

          for (int k = 0; k < nnz; ++k)
          {
            rows.push_back((*matrix_rows)[k] * dim + (*matrix_cols)[k]);
            cols.push_back(moment);
            vals.push_back((*matrix_vals)[k]);
          }
        }

        auto coefficient_matrix = Matrix::sparse(
            dim * dim, number_of_moments,
            monty::new_array_ptr(rows),
            monty::new_array_ptr(cols),
            monty::new_array_ptr(vals));
        auto rdm = Expr::reshape(
            Expr::mul(coefficient_matrix, y_), dim, dim);
        this->M_->constraint(rdm, Domain::inPSDCone());
    }
  }
    std::cout << "Finished density matrices " << std::endl;

    if (this->nr_of_linear_constraints > 0)
    {
      std::cout << "adding linear constrains "
                << this->nr_of_linear_constraints << std::endl;
      update_constrains();
    }
    if (this->bounding_observable_)
    {
      auto energy = Expr::dot(this->energy_vec_, y_);
      this->M_->constraint(
          Expr::sub(energy, this->energy_bounds_["E_upper"]->index(0)),
          Domain::lessThan(0.0));
      this->M_->constraint(
          Expr::sub(energy, this->energy_bounds_["E_lower"]->index(0)),
          Domain::greaterThan(0.0));
    }
    return;
  }
  Expression::t get_costfunction()
  {

    return Expr::dot(this->b_, y_);
  }
};
template <typename Lattice>
class momentum_symmetry_solver_sos : public momentum_basis<Lattice>
{
public:
  std::map<int, std::vector<std::vector<Expression::t>>> Xs_;
	std::map<int, std::vector<std::vector<Expression::t>>>
		state_optimality_Xs_;
  // Lambdas are the Lagrangian stemmeing from psd density matrices
  std::map<rdm_operator, std::vector<Expression::t>> Lambdas_;

  // variables introduced to bound the energy
  std::vector<Variable::t> energy_bouding_variables_;
  bool maximize_{true}; // if cost function is a maximization problem
  Variable::t epsilon;
  Variable::t upper_box_multiplier_;
  Variable::t lower_box_multiplier_;
  // Free multiplier for the primal equality y["0"] = 0.  Its right-hand
  // side is zero, so it contributes to stationarity but not the objective.
  Variable::t zero_moment_multiplier_ = nullptr;
  Variable::t linear_constraints_variable2_;
  Constraint::t final_constraint_;
  Expression::t A_vector=nullptr;
	Expression::t state_optimality_A_vector=nullptr;
  Expression::t Lamba_vector=nullptr;
  Expression::t LC_vector=nullptr;
  Expression::t epsilon_vec_flat=nullptr;

  momentum_symmetry_solver_sos(
	  Lattice &lattice, Model::t M, rdms_struct rdms, bool maximize = true,
	  bool U1=false, bool enable_state_optimality_conditions=false)
	  : maximize_(maximize), momentum_basis<Lattice>(
			lattice, M, rdms, U1, enable_state_optimality_conditions)
  {
    epsilon = this->M_->variable("epsilon");
    const int number_of_moments =
        static_cast<int>(this->lattice_.variable_map_.size());
    upper_box_multiplier_ = this->M_->variable(
        "upper box multipliers", number_of_moments,
        Domain::greaterThan(0.0));
    lower_box_multiplier_ = this->M_->variable(
        "lower box multipliers", number_of_moments,
        Domain::greaterThan(0.0));
    for (auto sign_symm_sector : this->sectors_)
    {
      Xs_[sign_symm_sector.first] = {};
	  if (this->enable_state_optimality_conditions_)
		state_optimality_Xs_[sign_symm_sector.first] = {};

      for (int i = 0; i < this->lattice_.Lx_; i++)
      {
        Xs_[sign_symm_sector.first].push_back({});
		if (this->enable_state_optimality_conditions_)
		  state_optimality_Xs_[sign_symm_sector.first].push_back({});

        for (int j = 0; j < this->lattice_.Ly_; j++)
        {

          int matrix_dimension = 2 * sign_symm_sector.second.block_shifts[i][j];

          auto X = this->M_->variable("X_" + std::to_string(sign_symm_sector.first) + "_" + std::to_string(i) + std::to_string(j), Domain::inPSDCone(matrix_dimension));

          if (maximize_)
          {
            Xs_[sign_symm_sector.first][i].push_back(Expr::neg(X));
          }
          else
          {
            Xs_[sign_symm_sector.first][i].push_back((X));
          }
		  if (this->enable_state_optimality_conditions_)
		  {
			const int state_dimension = 2 *
				sign_symm_sector.second.state_optimality_block_shifts[i][j];
			auto state_X = this->M_->variable(
				"state_optimality_X_" +
					std::to_string(sign_symm_sector.first) + "_" +
					std::to_string(i) + "_" + std::to_string(j),
				Domain::inPSDCone(state_dimension));
			state_optimality_Xs_[sign_symm_sector.first][i].push_back(
				maximize_ ? Expr::neg(state_X) : state_X);
		  }
        }
      }
    }

    int i = 0;
    for (auto  psd_mat : this->sigmas_ )
    {
    //  std::cout<< "psd sites "<<psd_mat.first.op_.size()<<std::endl;
      Lambdas_.insert({psd_mat.first, {}});
      std::cout<<"first "<<std::endl;
      for(auto& elements: psd_mat.second)
      {
//     // for (auto& state : elements)
//     // {
     auto it=elements.begin();
      auto rows=it->second->numRows();
      std::cout<<"rows "<< rows<<std::endl;


     
// {
      auto beta = this->M_->variable("betas_" + std::to_string(i), Domain::inPSDCone(rows));
      i++;
      if (maximize_)
      {
        Lambdas_[psd_mat.first].push_back(Expr::neg(beta));
      }
      else
      {
        Lambdas_[psd_mat.first].push_back(beta);
      }
     
//     //}
  


//   }
 }
  }
  
}
  void update_constrains()
 {
	Expression::t totalvec = A_vector;
	if (state_optimality_A_vector.get() != nullptr)
	  totalvec = Expr::add(totalvec, state_optimality_A_vector);
	if (Lamba_vector.get() != nullptr)
	  totalvec = Expr::add(totalvec, Lamba_vector);
  if(this->nr_of_linear_constraints > 0)
  {
    LC_vector=Expr::mul(this->Psp, linear_constraints_variable2_);
    totalvec=Expr::add(totalvec, LC_vector);
  }
  if (this->bounding_observable_)
  {
    auto energy_contribution = Expr::mul(
        Expr::add(energy_bouding_variables_[0],
                  energy_bouding_variables_[1]),
        this->energy_vec_);
    totalvec = Expr::add(totalvec, energy_contribution);
  }
  // Adjoint contributions of y <= 1 and y >= -1.  For the lower
  // certificate (maximize_ == true) they enter as +u-v; for the upper
  // certificate they enter with the opposite sign.
  auto box_contribution = maximize_
      ? Expr::sub(upper_box_multiplier_, lower_box_multiplier_)
      : Expr::sub(lower_box_multiplier_, upper_box_multiplier_);
  totalvec = Expr::add(totalvec, box_contribution);
  if (zero_moment_multiplier_.get() != nullptr)
  {
    const int zero_index = this->lattice_.variable_map_.at("0");
    auto zero_selector = Matrix::sparse(
        static_cast<int>(this->lattice_.variable_map_.size()), 1,
        monty::new_array_ptr(std::vector<int>{zero_index}),
        monty::new_array_ptr(std::vector<int>{0}),
        monty::new_array_ptr(std::vector<double>{1.0}));
    totalvec = Expr::add(
        totalvec, Expr::mul(zero_selector, zero_moment_multiplier_));
  }
  auto updated_expression =
      Expr::add(Expr::add(totalvec, epsilon_vec_flat), this->b_);
  if (this->lattice_.uses_1d_reflection())
  {
    // Fusion/MOSEK 11.2.0 can leave an invalid presolve representation when
    // updating this constraint with a new reflected sparse product. Recreate
    // only this constraint; the mathematical model is unchanged.
    final_constraint_->remove();
    final_constraint_ = this->M_->constraint(
        updated_expression, Domain::equalsTo(0.0));
  }
  else
  {
    final_constraint_->update(updated_expression);
  }
 
 }
  void fix_constrains()
  {
    if (this->lattice_.variable_map_.find("0") !=
        this->lattice_.variable_map_.end())
    {
      zero_moment_multiplier_ = this->M_->variable("zero moment multiplier");
    }

    if (this->bounding_observable_)
    {
      std::cout << "true bounding observable " << std::endl;
      if (maximize_)
      {
        energy_bouding_variables_.push_back(this->M_->variable("upper energy", Domain::greaterThan(0.)));
        energy_bouding_variables_.push_back(this->M_->variable("lower energy", Domain::lessThan(0.)));
      }
      else
      {
        energy_bouding_variables_.push_back(this->M_->variable("upper energy", Domain::lessThan(0.)));
        energy_bouding_variables_.push_back(this->M_->variable("lower energy", Domain::greaterThan(0.)));
      }
    }

    if (this->nr_of_linear_constraints > 0)
    {
      linear_constraints_variable2_ = this->M_->variable(this->nr_of_linear_constraints);
    }

    int n_constraints = this->lattice_.variable_map_.size();

    for (auto &sign_symm_sector : this->sectors_)
{
    for (int i = 0; i < this->lattice_.Lx_; i++)
    {
        for (int j = 0; j < this->lattice_.Ly_; j++)
        {
            int block_size = 2 * sign_symm_sector.second.block_shifts[i][j];
            if (block_size == 0) continue;

            int n_vars_block = block_size * block_size;
            auto x_block = Expr::reshape(Xs_[sign_symm_sector.first][i][j], n_vars_block);

            std::vector<int>    rows_b, cols_b;
            std::vector<double> vals_b;

            for (auto& op : this->lattice_.variable_map_)
            {
                if (op.first == "0") continue;
                auto& A_block = this->As_[op.first][sign_symm_sector.first][i][j];
                if (!A_block.has_elements_) continue;

                int el    = op.second;
                auto mat  = A_block.make_matrix(block_size, block_size);
                auto data = mat->getDataAsArray();

                for (int r = 0; r < block_size; r++)
                    for (int c = 0; c < block_size; c++)
                    {
                        double v = (*data)[r * block_size + c];
                        if (std::abs(v) > 1e-15)
                        {
                            rows_b.push_back(el);
                            cols_b.push_back(r * block_size + c);
                            vals_b.push_back(v);
                        }
                    }
            }

            if (vals_b.empty()) continue;

            auto A_block_sparse = Matrix::sparse(
                n_constraints, n_vars_block,
                monty::new_array_ptr(rows_b),
                monty::new_array_ptr(cols_b),
                monty::new_array_ptr(vals_b)
            );

            auto contribution = Expr::mul(A_block_sparse, x_block);
            if (A_vector.get() == nullptr)
              A_vector = contribution;
            else
              A_vector = Expr::add(A_vector, contribution);
        }
    }
}

	if (this->enable_state_optimality_conditions_)
	{
	  for (auto &sector : this->sectors_)
		for (int i = 0; i < this->lattice_.Lx_; ++i)
		  for (int j = 0; j < this->lattice_.Ly_; ++j)
		  {
			const int block_size =
				2 * sector.second.state_optimality_block_shifts[i][j];
			if (block_size == 0) continue;
			const int block_variables = block_size * block_size;
			auto x_block = Expr::reshape(
				state_optimality_Xs_[sector.first][i][j], block_variables);
			std::vector<int> rows, cols;
			std::vector<double> values;
			for (const auto &op : this->lattice_.variable_map_)
			{
			  if (op.first == "0") continue;
			  auto &cell = this->state_optimality_As_[op.first]
				  [sector.first][i][j];
			  if (!cell.has_elements_) continue;
			  auto data = cell.make_matrix(block_size, block_size)
				  ->getDataAsArray();
			  for (int row = 0; row < block_size; ++row)
				for (int col = 0; col < block_size; ++col)
				{
				  const double value = (*data)[row * block_size + col];
				  if (std::abs(value) > 1e-15)
				  {
					rows.push_back(op.second);
					cols.push_back(row * block_size + col);
					values.push_back(value);
				  }
				}
			}
			if (values.empty()) continue;
			auto map = Matrix::sparse(
				n_constraints, block_variables, monty::new_array_ptr(rows),
				monty::new_array_ptr(cols), monty::new_array_ptr(values));
			auto contribution = Expr::mul(map, x_block);
			if (state_optimality_A_vector.get() == nullptr)
			  state_optimality_A_vector = contribution;
			else
			  state_optimality_A_vector =
				  Expr::add(state_optimality_A_vector, contribution);
		  }
	}

    std::cout << "start generating constarins for rdms " << std::endl;
int i=0;

    for (auto &[key, lambda_vec] : Lambdas_)
{
  int ll=0;
for(auto& lambda_expr: lambda_vec)
{
    const int sigma_index = ll++;
    int block_size = (int)std::round(std::sqrt(lambda_expr->getSize()));
    int n_vars_block = block_size * block_size;
    auto l_block = Expr::reshape(lambda_expr, n_vars_block);
  //std::cout<< "matrix size "<<block_size <<std::endl;
    std::vector<int>    rows_b, cols_b;
    std::vector<double> vals_b;
//for(auto& elements: this->sigmas_[key])
auto elements= this->sigmas_[key][sigma_index];

    for (auto& [op_string, mat] : elements)
    {
        if (op_string == "1") continue;

        int el    = this->lattice_.variable_map_.at(op_string);
        auto data = mat->getDataAsArray();

        for (int r = 0; r < block_size; r++)
            for (int c = 0; c < block_size; c++)
            {
                double v_entry = (*data)[r * block_size + c];
                if (std::abs(v_entry) > 1e-15)
                {
                    rows_b.push_back(el);
                    cols_b.push_back(r * block_size + c);
                    vals_b.push_back(v_entry);
                }
            }
    }
  
i++;
    if (vals_b.empty()) continue;

    auto S_block_sparse = Matrix::sparse(
        n_constraints, n_vars_block,
        monty::new_array_ptr(rows_b),
        monty::new_array_ptr(cols_b),
        monty::new_array_ptr(vals_b)
    );

    auto contribution = Expr::mul(S_block_sparse, l_block);
  
    if (Lamba_vector.get() == nullptr)
      Lamba_vector = contribution;
    else
      Lamba_vector = Expr::add(Lamba_vector, contribution);
    }
}

    int el = this->lattice_.variable_map_.at("1");

// sparse vector with 1.0 at position el, 0 elsewhere
auto e_vec = Matrix::sparse(
    n_constraints, 1,
    monty::new_array_ptr(std::vector<int>{el}),
    monty::new_array_ptr(std::vector<int>{0}),
    monty::new_array_ptr(std::vector<double>{1.0})
);

auto epsilon_vec = Expr::mul(e_vec, epsilon);  // shape [n_constraints, 1]
epsilon_vec_flat = Expr::reshape(epsilon_vec, n_constraints);  // shape [n_constraints]

  const std::size_t vm_total = this->lattice_.variable_map_.size();
  std::cout << "A_vector     = " << (A_vector.get() != nullptr) << std::endl;
std::cout << "Lamba_vector = " << (Lamba_vector.get() != nullptr) << std::endl;
  std::cout << "equality constraints: " << vm_total << " variables" << std::endl;
  auto start = std::chrono::high_resolution_clock::now();
  auto totalvec=A_vector;
	if (state_optimality_A_vector.get() != nullptr)
	  totalvec = Expr::add(totalvec, state_optimality_A_vector);
  if(Lamba_vector.get()!=nullptr)
	{ totalvec = Expr::add(totalvec, Lamba_vector);}
  if (this->nr_of_linear_constraints > 0)
  {
    std::cout<< "apply linear constarints "<<std::endl;
    LC_vector = Expr::mul(this->Psp, linear_constraints_variable2_);
    totalvec = Expr::add(totalvec, LC_vector);
  }
  if (this->bounding_observable_)
  {
    auto energy_contribution = Expr::mul(
        Expr::add(energy_bouding_variables_[0],
                  energy_bouding_variables_[1]),
        this->energy_vec_);
    totalvec = Expr::add(totalvec, energy_contribution);
  }
  auto box_contribution = maximize_
      ? Expr::sub(upper_box_multiplier_, lower_box_multiplier_)
      : Expr::sub(lower_box_multiplier_, upper_box_multiplier_);
  totalvec = Expr::add(totalvec, box_contribution);
  if (zero_moment_multiplier_.get() != nullptr)
  {
    const int zero_index = this->lattice_.variable_map_.at("0");
    auto zero_selector = Matrix::sparse(
        n_constraints, 1,
        monty::new_array_ptr(std::vector<int>{zero_index}),
        monty::new_array_ptr(std::vector<int>{0}),
        monty::new_array_ptr(std::vector<double>{1.0}));
    totalvec = Expr::add(
        totalvec, Expr::mul(zero_selector, zero_moment_multiplier_));
  }
  final_constraint_=this->M_->constraint(Expr::add(Expr::add(totalvec, epsilon_vec_flat), this->b_),
           Domain::equalsTo(0.));
        
  if (vm_total > 0)
    std::cout << std::endl;
    std::cout << "Finished generating the PSD constraints ones " << std::endl;
    auto end = std::chrono::high_resolution_clock::now();

auto duration =
    std::chrono::duration_cast<std::chrono::milliseconds>(
        end - start);

std::cout << "Time: "
          << duration.count()
          << " ms"
          << std::endl;
    return;
  }
  Expression::t get_costfunction()
  {
    Expression::t ee = Expr::constTerm(0.);
    ee = Expr::add(ee, Expr::neg(epsilon));

    auto box_constant = Expr::sum(
        Expr::add(upper_box_multiplier_, lower_box_multiplier_));
    if (maximize_)
    {
      ee = Expr::sub(ee, box_constant);
    }
    else
    {
      ee = Expr::add(ee, box_constant);
    }

    // Adding matrices for the positive definite constrain of the RDMs
    for (auto lambda_ : Lambdas_)
    {
      for (int i=0; i<lambda_.second.size(); i++)
      {
  
      ee = Expr::add(ee, Expr::dot(lambda_.second[i], this->sigmas_[lambda_.first][i]["1"]));
    }
  }
    if (this->bounding_observable_)
    {

      ee = Expr::add(ee, Expr::neg(Expr::mul(this->energy_bounds_["E_upper"], this->energy_bouding_variables_[0])));
      ee = Expr::add(ee, Expr::neg(Expr::mul(this->energy_bounds_["E_lower"], this->energy_bouding_variables_[1])));
    }
    return ee;
  }
};
