# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(if $(wildcard $(HOME)/workspace/WaterWaveLab/WaterWaveDocs/build.jl),$(abspath $(HOME)/workspace/WaterWaveLab/WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs)))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-ssgw tutorial-fourier-currents tutorial-asymptotics tutorial-continuation-kinematics conventions formulation ssgw fourier asymptotics continuation kinematics evidence reference
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_ssgw.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_fourier_currents.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_asymptotics.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_continuation_kinematics.jl
measure:
	$(JULIA) --startup-file=no --project=test docs/measure.jl
figures:
	$(PYTHON) -B docs/plots/draw.py
test:
	$(JULIA) --startup-file=no --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include(joinpath(pwd(), "test", "runtests.jl"))'
