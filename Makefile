CXX ?= g++
CXXFLAGS ?= -O3 -std=gnu++17 -Wall -Wextra
BIN_DIR := bin
SRC_DIR := src

.PHONY: all clean smoke stochastic

all: $(BIN_DIR)/deterministic_model $(BIN_DIR)/stochastic_model $(BIN_DIR)/WF_simulation $(BIN_DIR)/moran_simulation

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/deterministic_model: $(SRC_DIR)/deterministic_model.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN_DIR)/stochastic_model: $(SRC_DIR)/stochastic_model.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN_DIR)/WF_simulation: $(SRC_DIR)/WF_simulation.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN_DIR)/moran_simulation: $(SRC_DIR)/moran_simulation.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

stochastic: $(BIN_DIR)/stochastic_model

smoke: all
	bash scripts/smoke_test.sh

clean:
	rm -f $(BIN_DIR)/deterministic_model $(BIN_DIR)/stochastic_model \
		$(BIN_DIR)/WF_simulation $(BIN_DIR)/moran_simulation
