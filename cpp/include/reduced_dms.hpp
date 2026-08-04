#pragma once
#include <array>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
// Import Eigen
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <unsupported/Eigen/KroneckerProduct>
using mat_type = Eigen::MatrixXcd;

inline std::vector<std::string> enumerate_pauli_words(int degree)
{
  if (degree < 0)
    throw std::invalid_argument("Pauli-word degree must be nonnegative");

  std::size_t word_count = 1;
  for (int site = 0; site < degree; ++site)
  {
    if (word_count > std::numeric_limits<std::size_t>::max() / 4)
      throw std::length_error("Pauli-word count overflows size_t");
    word_count *= 4;
  }

  static constexpr std::array<char, 4> paulis = {'1', 'x', 'y', 'z'};
  std::vector<std::string> words;
  words.reserve(word_count);
  for (std::size_t encoded = 0; encoded < word_count; ++encoded)
  {
    std::size_t value = encoded;
    std::string word(static_cast<std::size_t>(degree), '1');
    for (int site = degree - 1; site >= 0; --site)
    {
      word[static_cast<std::size_t>(site)] = paulis[value % 4];
      value /= 4;
    }
    words.push_back(std::move(word));
  }
  return words;
}

Matrix::t get_sparse_from_eigen(Eigen::MatrixXcd mat)
{
  std::vector<double> values;
  std::vector<int> rows;
  std::vector<int> cols;

  for (int i = 0; i < mat.rows(); i++)
  {

    for (int j = 0; j < mat.cols(); j++)
    {

      if (std::abs(mat.coeff(i, j)) > 1e-9)
      {
        // std::cout<< "her"<<std::endl;
        if (std::abs(mat.coeff(i, j).real()) > 1e-9)
        {
          values.push_back(mat.coeff(i, j).real());
          rows.push_back(i); // row index
          cols.push_back(j); // col index (here it is equal to k)
          values.push_back(mat.coeff(i, j).real());
          rows.push_back(i + mat.cols()); // row index
          cols.push_back(j + mat.cols()); // col index (here it is equal to k)
                                          // it.index(); // inner index, here it is equal to it.row()
        }

        if (std::abs(mat.coeff(i, j).imag()) > 1e-9)
        {
          // Realification of a complex Hermitian matrix H=A+iB:
          //
          //        [ A  -B ]
          //        [ B   A ]
          //
          // The previous second entry used (j+n,i+n), placing an
          // imaginary coefficient in the lower-right block.  That is not a
          // PSD-preserving realification and produces false RDM constraints.
          values.push_back(mat.coeff(i, j).imag());
          rows.push_back(i + mat.rows());
          cols.push_back(j);
          values.push_back(-1. * mat.coeff(i, j).imag());
          rows.push_back(i);
          cols.push_back(j + mat.cols());
        }
      }
    }
  }

  Matrix::t Alpha = Matrix::sparse(2 * mat.rows(), 2 * mat.cols(), nint(rows), nint(cols), ndou(values));
  return Alpha;
}
