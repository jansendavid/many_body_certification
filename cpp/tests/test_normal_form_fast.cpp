#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "spins.hpp"

namespace {

void compare_old_and_fast(const op_vec &op)
{
  const auto [old_phase, old_nf] = get_normal_form_old(op);
  const auto [fast_phase, fast_nf] = get_normal_form_fast(op);
  const auto [public_phase, public_nf] = get_normal_form(op);

  if (old_nf != fast_nf ||
      key_dir_pos(old_nf) != key_dir_pos(fast_nf) ||
      std::abs(old_phase - fast_phase) >= 1e-12)
  {
    std::cerr << "normal-form mismatch\n"
              << "input: " << print_op(op) << '\n'
              << "old:   " << old_phase << " * " << print_op(old_nf) << '\n'
              << "fast:  " << fast_phase << " * " << print_op(fast_nf) << '\n';
    std::abort();
  }

  assert(public_nf == fast_nf);
  assert(key_dir_pos(public_nf) == key_dir_pos(fast_nf));
  assert(std::abs(public_phase - fast_phase) < 1e-12);
}

void generate_same_site_words(op_vec &word, int remaining,
                              const std::vector<int> &site,
                              const std::vector<int> &offset)
{
  if (remaining == 0)
  {
    compare_old_and_fast(word);
    return;
  }

  for (const std::string &direction : {"x", "y", "z"})
  {
    word.push_back(spin_op(direction, site, offset));
    generate_same_site_words(word, remaining - 1, site, offset);
    word.pop_back();
  }
}

void run_exhaustive_same_site_cases()
{
  compare_old_and_fast({});
  op_vec word;
  for (int length = 1; length <= 7; ++length)
    generate_same_site_words(word, length, {1, 2, 0}, {2, 3, 4});
}

void run_structured_cases()
{
  const std::vector<int> offset{2, 4, 5};
  compare_old_and_fast({
      spin_op("x", {0, 0, 0}, offset),
      spin_op("y", {1, 3, 4}, offset),
      spin_op("z", {0, 0, 0}, offset),
      spin_op("x", {1, 3, 4}, offset),
      spin_op("y", {0, 0, 0}, offset),
      spin_op("z", {1, 3, 4}, offset)});

  // Different coordinate systems can encode the same linear position. The
  // old implementation groups by pos() and retains the first factor's site.
  compare_old_and_fast({
      spin_op("x", {1}, {4}),
      spin_op("y", {1, 0}, {2, 2}),
      spin_op("z", {3}, {4})});

  // If an early pair cancels, the old reducer retains the coordinate encoding
  // of the later surviving factor rather than that of the first factor.
  compare_old_and_fast({
      spin_op("x", {1}, {4}),
      spin_op("x", {1, 0}, {2, 2}),
      spin_op("y", {0, 1}, {1, 4})});
}

void run_random_cases(const std::vector<int> &offset, std::uint32_t seed)
{
  std::mt19937 generator(seed);
  std::uniform_int_distribution<int> direction_distribution(0, 2);
  std::uniform_int_distribution<int> length_distribution(0, 40);
  const std::vector<std::string> directions{"x", "y", "z"};

  for (int sample = 0; sample < 10000; ++sample)
  {
    op_vec op;
    const int length = length_distribution(generator);
    op.reserve(static_cast<std::size_t>(length));
    for (int factor = 0; factor < length; ++factor)
    {
      std::vector<int> site;
      site.reserve(offset.size());
      for (const int extent : offset)
      {
        std::uniform_int_distribution<int> site_distribution(0, extent - 1);
        site.push_back(site_distribution(generator));
      }
      op.push_back(spin_op(
          directions[static_cast<std::size_t>(
              direction_distribution(generator))],
          std::move(site), offset));
    }
    compare_old_and_fast(op);
  }
}

} // namespace

int main()
{
  run_exhaustive_same_site_cases();
  run_structured_cases();
  run_random_cases({5}, 1005u);
  run_random_cases({3, 4}, 2004u);
  run_random_cases({2, 4, 5}, 3045u);
  std::cout << "fast normal-form tests passed\n";
}
