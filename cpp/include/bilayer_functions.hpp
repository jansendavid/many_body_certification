#pragma once
#include "fusion.h"
#include "spins.hpp"
#include <unordered_map>
#include <memory>
#include "symmetries.hpp"
using namespace mosek::fusion;
using namespace monty;

void get_order_one_monomials_bilayer(basis_structure &states, std::map<std::pair<int, int>, int> &map_sec, int layers, int Ly, int Lx, bool use_symm)
{

  assert(Lx == Ly);
  std::vector<std::string> dirs = {"x", "y", "z"};

  for (int i = 0; i < layers; i++)
  {
    for (auto s : dirs)
    {

      op_vec v0 = {spin_op(s, {i, 0, 0}, {layers, Ly, Lx})};

      auto sign = get_sec(v0);

      if (use_symm)
      {
        add_state_with_symmetries(states, v0, map_sec, Ly, Lx);
      }
      else
      {
        add_state(states, v0, map_sec);
      }
    }
  }
}

void get_order_two_monomials_bilayer(basis_structure &states, std::map<std::pair<int, int>, int> &map_sec, int layers, int Ly, int Lx, int r, int start, bool use_symm)
{
  std::vector<std::string> dirs = {"x", "y", "z"};
  assert(Lx == Ly);

  for (int layer = 0; layer < layers; layer++)
  {
    for (int i = start; i <= r; i++)
    {

      for (int j = start; j <= r; j++)
      {
        for (auto s1 : dirs)
        {

          for (auto s2 : dirs)
          {

            if (i != 0 or j != 0)
            {
              int ind1 = (Ly + i) % Ly;
              int ind2 = (Lx + j) % Lx;
              op_vec v0 = {spin_op(s1, {0, 0, 0}, {layers, Ly, Lx}), spin_op(s2, {layer, ind1, ind2}, {layers, Ly, Lx})};

              auto [fac, vec] = get_normal_form(v0);

              if (use_symm)
              {
                add_state_with_symmetries(states, vec, map_sec, Ly, Lx);
              }
              else
              {
                add_state(states, vec, map_sec);
              }
            }
          }
        }
      }
    }
  }
}
void get_order_three_monomials_bilayer(basis_structure &states, std::map<std::pair<int, int>, int> &map_sec, int layers, int Ly, int Lx, bool use_symm)
{

  std::vector<std::string> dirs = {"x", "y", "z"};
  std::vector<int> offsets_ = {layers, Ly, Lx};
  for (auto s1 : dirs)
  {
    for (auto s2 : dirs)
    {
      for (auto s3 : dirs)
      {

        {
          op_vec v0 = {spin_op(s1, {0, 0, 0}, offsets_), spin_op(s2, {0, 0, 1}, offsets_), spin_op(s3, {0, 0, 2}, offsets_)};
          auto [fac, vec] = get_normal_form(v0);

          {

            if (use_symm)
            {
              add_state_with_symmetries(states, v0, map_sec, Ly, Lx);
            }
            else
            {
              add_state(states, v0, map_sec);
            }
          }
        }
        {
          op_vec v0 = {spin_op(s1, {0, 0, 0}, offsets_), spin_op(s2, {0, 0, 1}, offsets_), spin_op(s3, {1, 1, 1}, offsets_)};
          auto [fac, vec] = get_normal_form(v0);

          {

            if (use_symm)
            {
              add_state_with_symmetries(states, v0, map_sec, Ly, Lx);
            }
            else
            {
              add_state(states, v0, map_sec);
            }
          }
        }
        {
          op_vec v0 = {spin_op(s1, {1, 0, 0}, offsets_), spin_op(s2, {0, 1, 0}, offsets_), spin_op(s3, {1, 2, 1}, offsets_)};
          auto [fac, vec] = get_normal_form(v0);

          {

            if (use_symm)
            {
              add_state_with_symmetries(states, v0, map_sec, Ly, Lx);
            }
            else
            {
              add_state(states, v0, map_sec);
            }
          }
        }
      }
    }
  }
}
void get_order_four_monomials_bilayer(basis_structure &states, std::map<std::pair<int, int>, int> &map_sec, int layers, int Ly, int Lx, bool use_symm)
{
  std::vector<std::string> dirs = {"x", "y", "z"};
  std::vector<int> offsets_ = {layers, Ly, Lx};
  for (auto s1 : dirs)
  {
    for (auto s2 : dirs)
    {
      for (auto s3 : dirs)
      {

        {
          for (auto s4 : dirs)
          {

            {
              op_vec v0 = {spin_op(s1, {0, 0, 0}, offsets_), spin_op(s2, {1, 0, 0}, offsets_), spin_op(s3, {0, 1, 1}, offsets_), spin_op(s4, {1, 1, 1}, {offsets_})};
              auto [fac, vec] = get_normal_form(v0);

              if (use_symm)
              {
                add_state_with_symmetries(states, vec, map_sec, Ly, Lx);
              }
              else
              {
                add_state(states, vec, map_sec);
              }
            }
          }
        }
      }
    }
  }
}

bool see_if_rdm_is_included(std::vector<std::string> included_rdms, op_vec monomial, int Ly, int Lx, bool bilayer)
{

  assert(Ly == Lx);
  auto all_ty = generate_all_translations_y(monomial, Ly, 1);
  const int x_index = monomial.empty() ? 0 : static_cast<int>(monomial.front().get_site().size()) - 1;

  int cnt{0};

  for (auto op_ty : all_ty)
  {
    std::vector<op_vec> all_t;
    all_t.push_back(op_ty);
    for (int tx = 1; tx < Lx; tx++)
    {
      all_t.push_back(translation(op_ty, tx, Lx, x_index));
    }

    for (auto op_t : all_t)
    {
      cnt = count(included_rdms.begin(), included_rdms.end(), print_op(op_t));

      if (cnt > 0)
      {

        return true;
      }

      auto all_d8sym = generate_all_d8(op_t, Lx);

      for (auto d8s : all_d8sym)
      {
        cnt = count(included_rdms.begin(), included_rdms.end(), print_op(d8s));

        if (cnt > 0)
        {

          return true;
        }

        auto op_mirror = mirror(d8s);

        cnt = count(included_rdms.begin(), included_rdms.end(), print_op(op_mirror));

        if (cnt > 0)
        {

          return true;
        }
        if (bilayer)
        {
          auto op_flip_layer = flip_layer(d8s);
          cnt = count(included_rdms.begin(), included_rdms.end(), print_op(op_flip_layer));

          if (cnt > 0)
          {

            return true;
          }
          op_flip_layer = flip_layer(op_mirror);
          cnt = count(included_rdms.begin(), included_rdms.end(), print_op(op_flip_layer));

          if (cnt > 0)
          {

            return true;
          }
        }
      }
    }
  }
  return false;
}

void add_bilayer_rdm_candidate(
    rdms_struct &data, std::vector<std::string> &rdm_ops,
    const std::vector<std::vector<int>> &sites, int Ly, int Lx, int layers,
    bool bilayer, const std::string &s)
{
  std::set<std::vector<int>> unique_sites;
  for (const auto &site : sites)
  {
    if (site.size() != 3 || site[0] < 0 || site[0] >= layers ||
        site[1] < 0 || site[1] >= Ly || site[2] < 0 || site[2] >= Lx)
    {
      return;
    }
    unique_sites.insert(site);
  }

  if (unique_sites.size() != sites.size())
  {
    return;
  }

  op_vec candidate;
  for (const auto &site : sites)
  {
    candidate.push_back(spin_op(s, site, {layers, Ly, Lx}));
  }

  auto [coeff, nf] = get_normal_form(candidate);
  (void)coeff;
  auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
  if (!found)
  {
    rdm_ops.push_back(print_op(nf));
    rdm_operator newstate;
    for (auto site_op : nf)
    {
      newstate.op_.push_back(site_op.get_site());
    }
    data.add_operator(newstate);
  }
}

rdms_struct get_rdms_bilayer(int Ly, int Lx, int dim, bool bilayer)
{
  rdms_struct data;
  int layers = 2;
  std::vector<std::string> rdm_ops = {};

  std::string s = "x";
  if (dim >= 2)
  {
    for (int n = 0; n < layers; n++)
    {

      for (int m = 0; m < layers; m++)
      {
        int i = 0;
        for (int j = 0; j < Lx; j++)
        {
          for (int a = 0; a < Lx; a++)
          {
            for (int b = 0; b < Lx; b++)
            {
              std::set<std::vector<int>> set_with_vector;
              set_with_vector.insert({n, i, j});
              set_with_vector.insert({m, a, b});
              if (set_with_vector.size() == 2)
              {
                op_vec v0 = {spin_op(s, {n, i, j}, {layers, Ly, Lx}), spin_op(s, {m, a, b}, {layers, Ly, Lx})};
                auto [coeff, nf] = get_normal_form(v0);
                auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
                if (!found)
                {
                  rdm_ops.push_back(print_op(nf));
                  rdm_operator newstate;
                  for (auto site_op : nf)
                  {
                    newstate.op_.push_back(site_op.get_site());
                  }
                  data.add_operator(newstate);
                }
              }
            }
          }
        }
      }
    }
  }
  std::cout << "number of two site denisty matrices " << data.size() << std::endl;
  if (dim >= 3)
  {
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({0, 0, 1});
      set_with_vector.insert({0, 0, 2});
      if (set_with_vector.size() == 3)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Lx, Ly}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Lx, Ly}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Lx, Ly})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({0, 1, 0});
      set_with_vector.insert({0, 1, 1});
      if (set_with_vector.size() == 3)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({1, 0, 0});
      set_with_vector.insert({0, 1, 0});
      if (set_with_vector.size() == 3)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({1, 1, 1});
      set_with_vector.insert({0, 1, 0});
      if (set_with_vector.size() == 3)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({1, 0, 1});
      set_with_vector.insert({1, 2, 0});
      if (set_with_vector.size() == 3)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
  }
  std::cout << "after three " << data.size() << std::endl;
  if (dim >= 4)
  {
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({0, 1, 0});
      set_with_vector.insert({0, 2, 0});
      set_with_vector.insert({0, 3, 0});
      if (set_with_vector.size() == 4)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 3), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({1, 0, 0});
      set_with_vector.insert({0, 1, 1});
      set_with_vector.insert({1, 1, 1});
      if (set_with_vector.size() == 4)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 3), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({0, 1, 1});
      set_with_vector.insert({0, 2, 0});
      set_with_vector.insert({1, 3, 1});
      if (set_with_vector.size() == 4)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 3), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
  }
  std::cout << "after four " << data.size() << std::endl;

  if (dim >= 5)
  {
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({1, 0, 0});
      set_with_vector.insert({0, 1, 1});
      set_with_vector.insert({1, 1, 1});
      set_with_vector.insert({0, 2, 2});

      if (set_with_vector.size() == 5)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 3), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 4), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({1, 0, 0});
      set_with_vector.insert({0, 1, 1});
      set_with_vector.insert({1, 1, 1});
      set_with_vector.insert({1, 2, 2});
      if (set_with_vector.size() == 5)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 3), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 4), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
    {
      std::set<std::vector<int>> set_with_vector;
      set_with_vector.insert({0, 0, 0});
      set_with_vector.insert({1, 0, 0});
      set_with_vector.insert({0, 1, 1});
      set_with_vector.insert({1, 1, 1});
      set_with_vector.insert({1, 3, 2});
      if (set_with_vector.size() == 5)
      {
        op_vec v0 = {spin_op(s, *next(set_with_vector.begin(), 0), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 1), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 2), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 3), {layers, Ly, Lx}), spin_op(s, *next(set_with_vector.begin(), 4), {layers, Ly, Lx})};
        auto [coeff, nf] = get_normal_form(v0);
        auto found = see_if_rdm_is_included(rdm_ops, nf, Ly, Lx, bilayer);
        if (!found)
        {
          rdm_ops.push_back(print_op(nf));
          rdm_operator newstate;
          for (auto site_op : nf)
          {
            newstate.op_.push_back(site_op.get_site());
          }
          data.add_operator(newstate);
        }
      }
    }
  }

  std::cout << "after five " << data.size() << std::endl;

  if (dim >= 6)
  {
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0},
         {1, 1, 0}, {0, 2, 0}, {1, 2, 0}},
        Ly, Lx, layers, bilayer, s);
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 0, 1}, {0, 1, 0},
         {0, 1, 1}, {0, 2, 0}, {0, 2, 1}},
        Ly, Lx, layers, bilayer, s);
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 0, 1}, {1, 1, 1},
         {0, 2, 2}, {0, 2, 3}, {1, 3, 3}},
        Ly, Lx, layers, bilayer, s);
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{1, 0, 0}, {0, 1, 0}, {1, 2, 1},
         {1, 1, 1}, {0, 2, 1}, {1, 3, 2}},
        Ly, Lx, layers, bilayer, s);
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 1, 0}, {0, 2, 0},
         {0, 3, 0}, {0, 4, 0}, {0, 5, 0}},
        Ly, Lx, layers, bilayer, s);
  }
  if (dim >= 6)
  {
    std::cout << "after six " << data.size() << std::endl;
  }

  if (dim >= 7)
  {
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}, {1, 0, 1},
         {0, 1, 0}, {1, 1, 0}, {0, 1, 1}},
        Ly, Lx, layers, bilayer, s);
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 0, 1}, {0, 0, 2}, {0, 1, 0},
         {0, 1, 1}, {0, 1, 2}, {0, 2, 1}},
        Ly, Lx, layers, bilayer, s);
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0},
         {0, 2, 1}, {1, 2, 1}, {0, 3, 2}},
        Ly, Lx, layers, bilayer, s);
  }
  if (dim >= 7)
  {
    std::cout << "after seven " << data.size() << std::endl;
  }

  if (dim >= 8)
  {
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}, {1, 0, 1},
         {0, 1, 0}, {1, 1, 0}, {0, 1, 1}, {1, 1, 1}},
        Ly, Lx, layers, bilayer, s);
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 0, 1}, {0, 0, 2}, {0, 0, 3},
         {0, 1, 0}, {0, 1, 1}, {0, 1, 2}, {0, 1, 3}},
        Ly, Lx, layers, bilayer, s);
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}, {1, 0, 1},
         {0, 1, 1}, {1, 1, 1}, {0, 2, 2}, {1, 2, 2}},
        Ly, Lx, layers, bilayer, s);
  }
  if (dim >= 8)
  {
    std::cout << "after eight " << data.size() << std::endl;
  }

  if (dim >= 9)
  {
    // A complete 3x3 spatial cluster in one fermion layer.  With U(1)
    // RDMs this 2^9-dimensional density matrix is split into fixed local
    // particle-number blocks, while the global particle number remains free.
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 0, 1}, {0, 0, 2},
         {0, 1, 0}, {0, 1, 1}, {0, 1, 2},
         {0, 2, 0}, {0, 2, 1}, {0, 2, 2}},
        Ly, Lx, layers, bilayer, s);
    std::cout << "after nine " << data.size() << std::endl;
  }

  if (dim >= 10)
  {
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 0, 1}, {0, 0, 2},
         {0, 1, 0}, {0, 1, 1}, {0, 1, 2},
         {0, 2, 0}, {0, 2, 1}, {0, 2, 2}, {1, 0, 0}},
        Ly, Lx, layers, bilayer, s);
    std::cout << "after ten " << data.size() << std::endl;
  }
  if (dim >= 11)
  {
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 0, 1}, {0, 0, 2},
         {0, 1, 0}, {0, 1, 1}, {0, 1, 2},
         {0, 2, 0}, {0, 2, 1}, {0, 2, 2},
         {1, 0, 0}, {1, 0, 1}},
        Ly, Lx, layers, bilayer, s);
    std::cout << "after eleven " << data.size() << std::endl;
  }
  if (dim >= 12)
  {
    add_bilayer_rdm_candidate(
        data, rdm_ops,
        {{0, 0, 0}, {0, 0, 1}, {0, 0, 2},
         {0, 1, 0}, {0, 1, 1}, {0, 1, 2},
         {0, 2, 0}, {0, 2, 1}, {0, 2, 2},
         {1, 0, 0}, {1, 0, 1}, {1, 0, 2}},
        Ly, Lx, layers, bilayer, s);
    std::cout << "after twelve " << data.size() << std::endl;
  }

  std::cout << "total number of density operators= " << data.size() << std::endl;
  return data;
}
