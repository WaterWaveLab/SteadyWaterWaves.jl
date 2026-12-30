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
PAGES = index models tutorial-ssgw tutorial-fourier-currents tutorial-asymptotics tutorial-continuation-kinematics tutorial-capillary-wilton tutorial-vorticity tutorial-lagrangian-fenton conventions formulation ssgw fourier asymptotics continuation capillary-wilton vorticity lagrangian fenton-io kinematics evidence reference
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_ssgw.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_fourier_currents.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_asymptotics.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_continuation_kinematics.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_capillary_wilton.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_vorticity.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_lagrangian_fenton.jl
measure:
	$(JULIA) --startup-file=no --project=test docs/measure.jl
	$(JULIA) --startup-file=no --project=test docs/measure_tut_v1.jl
	$(JULIA) --startup-file=no --project=test docs/measure_tut_v4.jl
	$(JULIA) --startup-file=no --project=test docs/measure_v02_cv.jl
	$(JULIA) --startup-file=no --project=test docs/measure_v02_lag.jl
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(PYTHON) -B docs/plots/draw_tut_v1.py
	$(PYTHON) -B docs/plots/draw_tut_v4.py
	$(PYTHON) -B docs/plots/draw_v02_cv.py
	$(PYTHON) -B docs/plots/draw_v02_lag.py
test:
	$(JULIA) --startup-file=no --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include(joinpath(pwd(), "test", "runtests.jl"))'
