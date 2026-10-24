#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <utility>
#include <vector>

#include "include/energy_shell_cli.hpp"

int main(int argc, char **argv)
{
  try
  {
    double start = 0.;
    double stop = 0.;
    double delta = 0.;
    std::string intervals_file;
    bool fresh_model_per_window = false;
    std::vector<std::string> filtered{argv[0]};
    for (int index = 1; index < argc; ++index)
    {
      const std::string argument = argv[index];
      if (argument == "--fresh-model-per-window")
      {
        fresh_model_per_window = true;
        continue;
      }
      if (argument == "--E-start" || argument == "--E-stop" ||
          argument == "--delta" || argument == "--intervals")
      {
        if (++index >= argc)
          throw std::invalid_argument("missing scan option value");
        if (argument == "--E-start") start = std::stod(argv[index]);
        else if (argument == "--E-stop") stop = std::stod(argv[index]);
        else if (argument == "--delta") delta = std::stod(argv[index]);
        else intervals_file = argv[index];
      }
      else
        filtered.push_back(argument);
    }
    std::vector<char *> filtered_argv;
    for (auto &value : filtered) filtered_argv.push_back(value.data());
    auto options = parse_energy_shell_cli(
        static_cast<int>(filtered_argv.size()), filtered_argv.data());

    std::vector<std::pair<double, double>> intervals;
    if (!intervals_file.empty())
    {
      std::ifstream input(intervals_file);
      if (!input) throw std::runtime_error("cannot open intervals file");
      double low = 0., up = 0.;
      while (input >> low)
      {
        if (!(input >> up))
          throw std::invalid_argument("incomplete or invalid interval pair");
        intervals.push_back({low, up});
      }
      if (!input.eof())
        throw std::invalid_argument("invalid interval file");
    }
    else
    {
      if (!std::isfinite(start) || !std::isfinite(stop) ||
          !std::isfinite(delta) || !(delta > 0.) || !(stop > start))
        throw std::invalid_argument(
            "fixed scan requires --E-start, --E-stop, and positive --delta");
      for (double low = start; low < stop;)
      {
        const double up = std::min(low + delta, stop);
        if (!(up > low))
          throw std::invalid_argument("delta is too small to advance the scan");
        intervals.push_back({low, up});
        low = up;
      }
    }
    if (intervals.empty())
      throw std::invalid_argument("scan requires at least one interval");
    for (const auto &[low, up] : intervals)
      if (!std::isfinite(low) || !std::isfinite(up) || low > up)
        throw std::invalid_argument("require finite E_low <= E_up");

    std::ofstream output;
    if (!options.output.empty())
    {
      output.open(options.output);
      if (!output) throw std::runtime_error("cannot open output file");
    }
    const auto emit = [&](const std::string &text) {
      std::cout << text << std::flush;
      if (output.is_open())
      {
        output << text << std::flush;
        if (!output) throw std::runtime_error("cannot write output file");
      }
    };
    emit("E_low,E_up,solver_status,interpretation,runtime_seconds,"
           "scalar_moments,ordinary_blocks,lower_blocks,upper_blocks,"
           "stationarity_constraints,primal_residual,dual_residual,message\n");
    const auto write_result = [&](double low, double up,
                                   const energy_shell_result &result) {
      std::ostringstream csv;
      csv << std::setprecision(17);
      std::ostringstream solver_status;
      solver_status << result.solver_status;
      csv << low << ',' << up << ',' << solver_status.str() << ','
          << to_string(result.status) << ',' << result.runtime_seconds << ','
          << result.scalar_moments << ",\""
          << format_block_sizes(result.ordinary_block_sizes) << "\",\""
          << format_block_sizes(result.lower_block_sizes) << "\",\""
          << format_block_sizes(result.upper_block_sizes) << "\","
          << result.stationarity_constraints << ',' << result.primal_residual
          << ',' << result.dual_residual << ",\"";
      for (char character : result.message)
      {
        csv << character;
        if (character == '"') csv << '"';
      }
      csv << "\"\n";
      emit(csv.str());
    };
    if (fresh_model_per_window)
    {
      for (const auto &[low, up] : intervals)
      {
        options.E_low = low;
        options.E_up = up;
        write_result(low, up, run_energy_shell_case(options));
      }
    }
    else
      with_energy_shell_case(options, [&](auto &relaxation) {
        for (const auto &[low, up] : intervals)
        {
          relaxation.set_window(low, up);
          write_result(low, up, relaxation.solve_feasibility());
        }
      });
    return 0;
  }
  catch (const std::exception &error)
  {
    std::cerr << "error: " << error.what() << '\n';
    return 2;
  }
}
