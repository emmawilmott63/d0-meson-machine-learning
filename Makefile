# --------------------------------------------------
# Build configuration
# --------------------------------------------------

PYTHIA  ?= $(HOME)/Desktop/projects/pythia8318
FASTJET ?= $(HOME)/Desktop/projects/fastjet-install

CXX      ?= g++
ROOT     ?= root
CXXFLAGS ?= -O2 -std=c++17
CXXFLAGS += $(shell root-config --cflags) \
            -I$(PYTHIA)/include -I$(FASTJET)/include

LDFLAGS += $(shell root-config --libs) \
           -L$(PYTHIA)/lib -lpythia8 \
           -L$(FASTJET)/lib -lfastjet \
           -Wl,-rpath,$(PYTHIA)/lib \
           -Wl,-rpath,$(FASTJET)/lib

# --------------------------------------------------
# Executables
# --------------------------------------------------

PROGRAMS = jets-charm jets-inc \
           buildtree \
           features_jetbins \
           reconstruct-d0

HEADERS = $(wildcard macros/*.h)

.PHONY: all clean
all: $(PROGRAMS)

# All executables except reconstruct-d0 use macros/<target>.cc.
$(filter-out reconstruct-d0,$(PROGRAMS)): %: macros/%.cc $(HEADERS)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

reconstruct-d0: macros/reconstructD0.cc $(HEADERS)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

# --------------------------------------------------
# Data generation
# --------------------------------------------------

EVENTS ?= 1000000
JOBS   ?= 5

# The inclusive generation script writes this file.
PARTICLE_INPUT ?= data/d0_inc_5_100.root

.PHONY: generate generate-inclusive generate-charm
generate: generate-inclusive

generate-inclusive: jets-inc
	@mkdir -p data logs
	./scripts/run_generation.sh inc $(EVENTS) $(JOBS)

generate-charm: jets-charm
	@mkdir -p data logs
	./scripts/run_generation.sh charm $(EVENTS) $(JOBS)

# Allow candidate production to generate its default input when missing.
data/d0_inc_5_100.root: | jets-inc
	@mkdir -p data logs
	./scripts/run_generation.sh inc $(EVENTS) $(JOBS)

# --------------------------------------------------
# Candidate building and feature plots
# --------------------------------------------------

BDT_INPUT  ?= data/candidates_inc_5_100.root
BDT_OUTPUT ?= tmva
BUILD_OPTS ?=

# buildtree.cc requires sameJet==1 (K and pi constituents of the same
# anti-kT jet) before a row is ever written -- see the "if (!sameJet)
# continue;" guard ahead of out.Fill(). Every row in this file already
# satisfies sameJet==1 by construction; nothing downstream needs to
# re-apply that cut.
$(BDT_INPUT): $(PARTICLE_INPUT) | buildtree
	@mkdir -p data logs
	./buildtree $(PARTICLE_INPUT) --out=$@ $(BUILD_OPTS) \
	  > logs/buildtree_bdt.log 2>&1

.PHONY: candidates features-plots
candidates: $(BDT_INPUT)

# features_jetbins plots all three BDT preselection modes
# (inclusive/charge/kinematic) x three jet-pT bins from this single file
# in one tree pass -- see macros/bdtCommon.h for the shared cut
# definitions (also used by train_bdt_jetbins.C and
# macros/study_bdt_params.C, so the panels plotted here always match
# what each corresponding BDT actually trains on).
FEATURE_INPUT ?= $(BDT_INPUT)
features-plots: features_jetbins $(BDT_INPUT)
	./features_jetbins $(FEATURE_INPUT)

# --------------------------------------------------
# TMVA training
# --------------------------------------------------

.PHONY: check-tmva train-bdt-jetbins
check-tmva:
	@root-config --features 2>/dev/null | grep -qi tmva || { \
	  echo "ERROR: this ROOT installation does not advertise TMVA support."; \
	  echo "Check that ROOT was built with TMVA and root-config is on PATH."; \
	  exit 1; \
	}

train-bdt-jetbins: check-tmva train_bdt_jetbins.C $(BDT_INPUT)
	@mkdir -p $(BDT_OUTPUT)
	$(ROOT) -l -b -q 'train_bdt_jetbins.C("$(BDT_INPUT)","$(BDT_OUTPUT)")'

# --------------------------------------------------
# Cleaning
# --------------------------------------------------

.PHONY: clean clean-bdt clean-candidates
clean:
	rm -f $(PROGRAMS)

clean-bdt:
	rm -rf $(BDT_OUTPUT) dataset_BDT_*

clean-candidates:
	rm -f $(BDT_INPUT)

.PHONY: poster-plots
poster-plots:
	$(ROOT) -l -b -q 'tmva/poster_plots.C()'
	$(ROOT) -l -b -q 'tmva/export_poster_data.C()'
	python3 scripts/poster_final_summary.py
	python3 scripts/poster_working_point.py

.PHONY: confusion-matrix
confusion-matrix:
	$(ROOT) -l -b -q 'tmva/confusion_matrix.C("$(INPUT)","$(MODE)","$(BIN)",$(NTREES),$(MAXDEPTH),$(MINNODE),$(SHRINK),$(CUT))'

.PHONY: trace-splits
trace-splits:
	$(ROOT) -l -b -q 'tmva/trace_splits.C("$(MODE)","$(BIN)")'
	python3 scripts/plot_split_trace.py BDT_$(MODE)_$(BIN)