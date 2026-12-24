include ../common/compiler.mk

SRC_DIR := src
BUILD_DIR ?= build
OBJ_DIR := $(BUILD_DIR)/obj
MOD_DIR := $(BUILD_DIR)/mod
TARGET := $(BUILD_DIR)/bpqmc.out
PYTHON ?= python3
MPI_NP ?= 1

SOURCES := \
  calc_basic.f90 \
  lattice.f90 \
  fields.f90 \
  non_interact.f90 \
  operator_Hubbard.f90 \
  initial_state.f90 \
  model.f90 \
  process_matrix.f90 \
  multiply.f90 \
  stabilization.f90 \
  obser_equal.f90 \
  obser_tau.f90 \
  dynamics.f90 \
  localU.f90 \
  local_sweep.f90 \
  global_update.f90 \
  fourier_trans.f90 \
  main.f90

OBJECTS := $(OBJ_DIR)/mymats.o $(OBJ_DIR)/random.o $(addprefix $(OBJ_DIR)/,$(SOURCES:.f90=.o))

.PHONY: all build clean print-config help
.DEFAULT_GOAL := build
all: build
build: $(TARGET)

$(TARGET): $(OBJECTS)
	$(FC) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

$(OBJ_DIR)/mymats.o: ../common/mymats.f90 Makefile ../common/compiler.mk | $(OBJ_DIR) $(MOD_DIR)
	$(FC) -c $(FFLAGS) $(MOD_FLAG) -I$(MOD_DIR) -o $@ $<

$(OBJ_DIR)/random.o: ../common/random.f90 Makefile ../common/compiler.mk | $(OBJ_DIR) $(MOD_DIR)
	$(FC) -c $(FFLAGS) $(MOD_FLAG) -I$(MOD_DIR) -o $@ $<

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90 $(wildcard $(SRC_DIR)/*.f90) ../common/mymats.f90 ../common/random.f90 Makefile ../common/compiler.mk $(OBJ_DIR)/mymats.o | $(OBJ_DIR) $(MOD_DIR)
	$(FC) -c $(FFLAGS) $(MOD_FLAG) -I$(MOD_DIR) -o $@ $<

$(OBJ_DIR) $(MOD_DIR):
	mkdir -p $@

print-config:
	@echo "FC=$(FC)"
	@echo "COMPILER_VERSION=$(COMPILER_VERSION)"
	@echo "FFLAGS=$(FFLAGS)"
	@echo "LDLIBS=$(LDLIBS)"
	@echo "TARGET=$(TARGET)"

clean:
	rm -rf $(BUILD_DIR)

help:
	@echo "Targets: build print-config clean"
