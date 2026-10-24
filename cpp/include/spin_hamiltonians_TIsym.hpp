#pragma once
#include <string>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include "fusion.h"
#include "spins.hpp"
#include "operator_operations.hpp"
#include <unordered_map>
#include <Eigen/Dense>
#include "symmetries.hpp"
using namespace mosek::fusion;
using namespace monty;
using string_pair = std::pair<std::string, std::string>;

// Full periodic Hamiltonians used when an operator-valued Hamiltonian is
// required (for example by localizing matrices or exact diagonalization).
// The existing define_*_sos functions below remain the intensive objective
// builders used by ground-state calculations.
inline SumOfOperators build_periodic_tfi_1d_operator(
      int L, double J, double h)
{
      if (L < 2)
            throw std::invalid_argument("periodic TFI requires L >= 2");
      SumOfOperators hamiltonian;
      const std::vector<int> offset{1, L};
      for (int site = 0; site < L; ++site)
      {
            const int next = (site + 1) % L;
            hamiltonian.insert(operator_and_coeff(
                  J, {spin_op("x", {0, site}, offset),
                      spin_op("x", {0, next}, offset)}));
            hamiltonian.insert(operator_and_coeff(
                  h, {spin_op("z", {0, site}, offset)}));
      }
      return hamiltonian;
}

inline SumOfOperators build_periodic_xxz_1d_operator(
      int L, double J, double Delta)
{
      if (L < 2)
            throw std::invalid_argument("periodic XXZ chain requires L >= 2");
      SumOfOperators hamiltonian;
      const std::vector<int> offset{1, L};
      for (int site = 0; site < L; ++site)
      {
            const int next = (site + 1) % L;
            for (const auto &direction : {"x", "y", "z"})
            {
                  const double coupling =
                        std::string(direction) == "z" ? Delta : J;
                  hamiltonian.insert(operator_and_coeff(
                        coupling / 4.,
                        {spin_op(direction, {0, site}, offset),
                         spin_op(direction, {0, next}, offset)}));
            }
      }
      return hamiltonian;
}

inline SumOfOperators build_periodic_xxz_2d_operator(
      int Lx, int Ly, double J, double Delta)
{
      if (Lx < 2 || Ly < 2)
            throw std::invalid_argument(
                  "periodic 2D XXZ requires Lx,Ly >= 2");
      SumOfOperators hamiltonian;
      const std::vector<int> offset{Lx, Ly};
      for (int x = 0; x < Lx; ++x)
            for (int y = 0; y < Ly; ++y)
            {
                  const std::vector<int> site{x, y};
                  const std::vector<int> right{(x + 1) % Lx, y};
                  const std::vector<int> up{x, (y + 1) % Ly};
                  for (const auto &direction : {"x", "y", "z"})
                  {
                        const double coupling =
                              std::string(direction) == "z" ? Delta : J;
                        for (const auto &neighbor : {right, up})
                              hamiltonian.insert(operator_and_coeff(
                                    coupling / 4.,
                                    {spin_op(direction, site, offset),
                                     spin_op(direction, neighbor, offset)}));
                  }
            }
      return hamiltonian;
}

// file with spin hamiltonians for translation invariant system

// HAMILTONIANS WHEN USING TRANSLATION SYMMETRY
// NOTE: all are of the form vec{S_i}vec{S_j}
template<typename Lattice>
std::vector<double> define_correlation_function_sos(
      const Lattice &lattice,
      const std::pair<std::string, std::string> &dirs,
      const std::pair<std::vector<int>, std::vector<int>> &pos)
{

      std::vector<double> vals(lattice.variable_map_.size(), 0);
      auto offset_vector = lattice.get_offset_vec();

            op_vec v_p = {spin_op(dirs.first, pos.first, offset_vector),spin_op(dirs.second, pos.second, offset_vector)};
            // auto [fac_p, nf_p] = get_normal_form(v_p);

            auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(v_p));

            assert(abs(coeff_map_p.imag()) < 1e-8);

            auto el_p = lattice.variable_map_.at(op_key_label(key_p));

  

                  vals[el_p] += coeff_map_p.real();
          
   

      return vals;
}
template<typename Lattice>
std::vector<double> define_bilayer_correlation_sos(std::map<std::string, int> refs, Lattice lattice, std::pair<std::string, std::string> dirs, std::pair<std::vector<int>, std::vector<int>> pos)
{

      std::vector<double> vals(refs.size(), 0);
      auto offset_vector = lattice.get_offset_vec();
      op_vec v_p = {spin_op(dirs.first, pos.first, offset_vector), spin_op(dirs.second, pos.second, offset_vector)};

      auto [fac_p, nf_p] = get_normal_form(v_p);
      assert(abs(fac_p.imag()) < 1e-9);
      auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(nf_p));
      assert(abs(coeff_map_p.imag()) < 1e-9);
      auto el_p = refs.at(op_key_label(key_p));

      vals[el_p] += fac_p.real() * coeff_map_p.real() / 4.;

      return vals;
}
template<typename Lattice>
std::vector<double> define_xxz2d_sos(Lattice lattice, double J, double Delta)
{
      std::vector<string_pair> dirs{string_pair("x", "x"), string_pair("z", "z"), string_pair("y", "y")};
      std::vector<double> vals(lattice.variable_map_.size(), 0);
      auto offset_vector = lattice.get_offset_vec();
      for (auto term : dirs)
      {

            op_vec v_p = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {1, 0}, offset_vector)};
            // auto [fac_p, nf_p] = get_normal_form(v_p);

            auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(v_p));

            assert(abs(coeff_map_p.imag()) < 1e-8);

            auto el_p = lattice.variable_map_.at(op_key_label(key_p));

            double coeff = J;
            if (term == string_pair("z", "z"))
            {
                  coeff = Delta;
            }

            // if (std::abs(fac_p.imag()) > 1e-9 or std::abs(coeff_map_p.imag()) > 1e-9)
            // {
            //       std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            // }
            {

                  vals[el_p] += coeff * coeff_map_p.real() / 4.;
            }

            op_vec v_t = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {0, 1}, offset_vector)};
            // auto [fac_t, nf_t] = get_normal_form(v_t);
            auto [key_t, coeff_map_t] = lattice.TI_map_.at(key_dir_pos(v_t));
            auto el_t = lattice.variable_map_.at(op_key_label(key_t));
            coeff = J;
            if (term == string_pair("z", "z"))
            {
                  coeff = Delta;
            }

            // if (std::abs(fac_t.imag()) > 1e-9 or std::abs(coeff_map_t.imag()) > 1e-9)
            // {
            //       std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            // }

            {

                  vals[el_t] += coeff * coeff_map_t.real() / 4.;
            }
      }

      return vals;
}
template<typename Lattice>
std::vector<double> define_J1J22d_sos(std::map<std::string, int> refs,Lattice lattice, double J1, double J2)
{
      std::vector<string_pair> dirs{string_pair("x", "x"), string_pair("z", "z"), string_pair("y", "y")};
      std::vector<double> vals(refs.size(), 0);
      auto offset_vector = lattice.get_offset_vec();
      // J1 nearest neighbour interaction
      for (auto term : dirs)
      {

            op_vec v_p = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {1, 0}, offset_vector)};
            auto [fac_p, nf_p] = get_normal_form(v_p);

            auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(nf_p));

            auto el_p = refs.at(op_key_label(key_p));

            double coeff = J1;

            if (std::abs(fac_p.imag()) > 1e-9 or std::abs(coeff_map_p.imag()) > 1e-9)
            {
                  std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            }
            {

                  vals[el_p] += coeff * fac_p.real() * coeff_map_p.real() / 4.;
            }

            op_vec v_t = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {0, 1}, offset_vector)};
            auto [fac_t, nf_t] = get_normal_form(v_t);
            auto [key_t, coeff_map_t] = lattice.TI_map_.at(key_dir_pos(nf_t));
            auto el_t = refs.at(op_key_label(key_t));

            if (std::abs(fac_t.imag()) > 1e-9 or std::abs(coeff_map_t.imag()) > 1e-9)
            {
                  std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            }

            {

                  vals[el_t] += coeff * fac_t.real() * coeff_map_t.real() / 4.;
            }
      }
      // J2 next nearest neighbour interaction
      for (auto term : dirs)
      {

            op_vec v_p = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {1, 1}, offset_vector)};
            auto [fac_p, nf_p] = get_normal_form(v_p);

            auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(nf_p));

            auto el_p = refs.at(op_key_label(key_p));

            double coeff = J2;

            if (std::abs(fac_p.imag()) > 1e-9 or std::abs(coeff_map_p.imag()) > 1e-9)
            {
                  std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            }
            {

                  vals[el_p] += coeff * fac_p.real() * coeff_map_p.real() / 4.;
            }

            op_vec v_t = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {1, lattice.Lx_ - 1}, offset_vector)};
            auto [fac_t, nf_t] = get_normal_form(v_t);
            auto [key_t, coeff_map_t] = lattice.TI_map_.at(key_dir_pos(nf_t));
            auto el_t = refs.at(op_key_label(key_t));

            if (std::abs(fac_t.imag()) > 1e-9 or std::abs(coeff_map_t.imag()) > 1e-9)
            {
                  std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            }

            {

                  vals[el_t] += coeff * fac_t.real() * coeff_map_t.real() / 4.;
            }
      }

      return vals;
}

// 1d models
template<typename Lattice>
std::vector<double> define_xxz1d_sos(Lattice lattice, double J, double Delta)
{
      std::vector<string_pair> dirs{string_pair("x", "x"), string_pair("z", "z"), string_pair("y", "y")};
      std::vector<double> vals(lattice.variable_map_.size(), 0);
      auto offset_vector = lattice.get_offset_vec();
      for (auto term : dirs)
      {

            op_vec v_p = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {1, 0}, offset_vector)};
            // auto [fac_p, nf_p] = get_normal_form(v_p);

            auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(v_p));

            assert(abs(coeff_map_p.imag()) < 1e-8);

            auto el_p = lattice.variable_map_.at(op_key_label(key_p));

            double coeff = J;
            if (term == string_pair("z", "z"))
            {
                  coeff = Delta;
            }

            // if (std::abs(fac_p.imag()) > 1e-9 or std::abs(coeff_map_p.imag()) > 1e-9)
            // {
            //       std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            // }
            {

                  vals[el_p] += coeff * coeff_map_p.real() / 4.;
            }

         
      }

      return vals;
}
template<typename Lattice>
std::vector<double> define_J1J2_1d_sos(std::map<std::string, int> refs, Lattice lattice, double J1, double J2)
{
      std::vector<string_pair> dirs{string_pair("x", "x"), string_pair("z", "z"), string_pair("y", "y")};
      std::vector<double> vals(refs.size(), 0);
      auto offset_vector = lattice.get_offset_vec();
      // J1 nearest neighbour interaction
      for (auto term : dirs)
      {

            op_vec v_t = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {0, 1}, offset_vector)};
            auto [fac_t, nf_t] = get_normal_form(v_t);
            auto [key_t, coeff_map_t] = lattice.TI_map_.at(key_dir_pos(nf_t));
            auto el_t = refs.at(op_key_label(key_t));
            double coeff = J1;
            if (std::abs(fac_t.imag()) > 1e-9 or std::abs(coeff_map_t.imag()) > 1e-9)
            {
                  std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            }

            {

                  vals[el_t] += coeff * fac_t.real() * coeff_map_t.real() / 4.;
            }
      }
      // J2 next nearest neighbour interaction
      for (auto term : dirs)
      {

            op_vec v_p = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {0, 2}, offset_vector)};
            auto [fac_p, nf_p] = get_normal_form(v_p);

            auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(nf_p));

            auto el_p = refs.at(op_key_label(key_p));

            double coeff = J2;

            if (std::abs(fac_p.imag()) > 1e-9 or std::abs(coeff_map_p.imag()) > 1e-9)
            {
                  std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            }
            {

                  vals[el_p] += coeff * fac_p.real() * coeff_map_p.real() / 4.;
            }
      }

      return vals;
}
template<typename Lattice>
std::vector<double> define_TFI_1d_sos(std::map<std::string, int> refs, Lattice lattice, double J, double h)
{
      std::vector<string_pair> dirs{string_pair("z", "z")};
      std::vector<double> vals(refs.size(), 0);
      auto offset_vector = lattice.get_offset_vec();
      // J1 nearest neighbour interaction
      for (auto term : dirs)
      {

            op_vec v_t = {spin_op(term.first, {0, 0}, offset_vector), spin_op(term.second, {0, 1}, offset_vector)};
            auto [fac_t, nf_t] = get_normal_form(v_t);
            auto [key_t, coeff_map_t] = lattice.TI_map_.at(key_dir_pos(nf_t));
            auto el_t = refs.at(op_key_label(key_t));

            if (std::abs(fac_t.imag()) > 1e-9 or std::abs(coeff_map_t.imag()) > 1e-9)
            {
                  std::cout << "error: Hamiltonian contains complex elements " << std::endl;
            }

            {

                  vals[el_t] += J * fac_t.real() * coeff_map_t.real();
            }
      }
      // J2 next nearest neighbour interaction
      std::string term = "x";
      op_vec v_p = {spin_op(term, {0, 0}, offset_vector)};
      auto [fac_p, nf_p] = get_normal_form(v_p);

      auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(nf_p));

      auto el_p = refs.at(op_key_label(key_p));

      if (std::abs(fac_p.imag()) > 1e-9 or std::abs(coeff_map_p.imag()) > 1e-9)
      {
            std::cout << "error: Hamiltonian contains complex elements " << std::endl;
      }
      {

            vals[el_p] += h * fac_p.real() * coeff_map_p.real();
      }

      return vals;
}
template<typename Lattice>
std::vector<double> define_magnetization_sos(
      const Lattice &lattice, const std::string &term)
{
     
      std::vector<double> vals(lattice.variable_map_.size(), 0);
      auto offset_vector = lattice.get_offset_vec();

            op_vec v_p = {spin_op(term, {0, 0}, offset_vector)};
            // auto [fac_p, nf_p] = get_normal_form(v_p);

            auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(v_p));

            assert(abs(coeff_map_p.imag()) < 1e-8);

            auto el_p = lattice.variable_map_.at(op_key_label(key_p));

  

                  vals[el_p] += coeff_map_p.real();
          
   

      return vals;
}


// template<typename Lattice>
// std::vector<double> define_magnetization_sos(std::map<std::string, int> refs, Lattice lattice, std::string term)
// {

//       auto offset_vector = lattice.get_offset_vec();
//       std::vector<double> vals(refs.size(), 0);
//       op_vec v_p = {spin_op(term, {0, 0}, offset_vector)};

//       auto [fac_p, nf_p] = get_normal_form(v_p);

//       auto [key_p, coeff_map_p] = lattice.TI_map_.at(key_dir_pos(nf_p));

//       auto el_p = refs.at(op_key_label(key_p));

//       if (std::abs(fac_p.imag()) > 1e-9 or std::abs(coeff_map_p.imag()) > 1e-9)
//       {
//             std::cout << "error: Hamiltonian contains complex elements " << std::endl;
//       }
//       {

//             vals[el_p] += fac_p.real() * coeff_map_p.real();
//       }

//       return vals;
// }
