#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

#include "include/energy_shell_cli.hpp"

int main(int argc, char **argv)
{
  try
  {
    const auto options = parse_energy_shell_cli(argc, argv);
    const auto result = run_energy_shell_case(options);
    std::ostringstream solver_status;
    solver_status << result.solver_status;
    std::ostringstream row;
    row << std::setprecision(17);
    row << "E_low,E_up,solver_status,interpretation,runtime_seconds,"
           "scalar_moments,ordinary_blocks,lower_blocks,upper_blocks,"
           "stationarity_constraints,primal_residual,dual_residual,message\n"
        << options.E_low << ',' << options.E_up << ','
        << solver_status.str() << ',' << to_string(result.status) << ','
        << result.runtime_seconds << ',' << result.scalar_moments << ",\""
        << format_block_sizes(result.ordinary_block_sizes) << "\",\""
        << format_block_sizes(result.lower_block_sizes) << "\",\""
        << format_block_sizes(result.upper_block_sizes) << "\","
        << result.stationarity_constraints << ',' << result.primal_residual
        << ',' << result.dual_residual << ",\"" << result.message
        << "\"\n";
    std::cout << row.str();
    if (!options.output.empty())
    {
      std::ofstream output(options.output);
      if (!output)
        throw std::runtime_error("cannot open output file: " +
                                 options.output);
      output << row.str();
    }
    return result.status == energy_shell_status::numerical_unknown ? 2 : 0;
  }
  catch (const std::exception &error)
  {
    std::cerr << "error: " << error.what() << '\n';
    return 2;
  }
}
