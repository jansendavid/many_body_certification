INC = -I../../include -I../../include/sos -Iinclude -I$(MOSEK)/h -I$(EIGEN)
LIB = -L$(MOSEK)/bin -Wl,-rpath,$(MOSEK)/bin -lmosek64 -lfusion64
CXX = clang++
CXXFLAGS ?= -std=c++20 -O2
BIN = ../../bin
CORE_HEADERS = ../../include/lattices.hpp ../../include/operator_operations.hpp \
	../../include/util.hpp \
	../../include/spin_hamiltonians_TIsym.hpp \
	../../include/sos/complex_momentum_dual_double.hpp

.PHONY: all test clean
all: $(BIN)/run_energy_shell $(BIN)/scan_energy_shell

$(BIN)/run_energy_shell: run_energy_shell.cpp include/energy_shell_cli.hpp include/energy_shell_relaxation.hpp $(CORE_HEADERS)
	$(CXX) $(CXXFLAGS) -stdlib=libc++ $< -o $@ $(INC) $(LIB)

$(BIN)/scan_energy_shell: scan_spectrum.cpp include/energy_shell_cli.hpp include/energy_shell_relaxation.hpp $(CORE_HEADERS)
	$(CXX) $(CXXFLAGS) -stdlib=libc++ $< -o $@ $(INC) $(LIB)

$(BIN)/test_energy_shell: tests/test_energy_shell.cpp include/energy_shell_cli.hpp include/energy_shell_relaxation.hpp $(CORE_HEADERS)
	$(CXX) $(CXXFLAGS) -stdlib=libc++ $< -o $@ $(INC) $(LIB)

$(BIN)/profile_energy_shell: tests/profile_energy_shell.cpp include/energy_shell_cli.hpp include/energy_shell_relaxation.hpp $(CORE_HEADERS)
	$(CXX) $(CXXFLAGS) -stdlib=libc++ $< -o $@ $(INC) $(LIB)

test: $(BIN)/test_energy_shell
	DYLD_LIBRARY_PATH=$(MOSEK)/bin $(BIN)/test_energy_shell

clean:
	rm -f $(BIN)/run_energy_shell $(BIN)/scan_energy_shell $(BIN)/test_energy_shell
