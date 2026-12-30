<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Documentation data, figures, and manual

Every number, table, vector figure, and animation in the `SteadyWaterWaves.jl`
mathematical manual and online pages is regenerated from deterministic scripts
under `docs/`:

- The script `docs/measure.jl` computes all benchmark, turning-point,
  current-frame, Stokes and cnoidal accuracy, subsurface kinematics, Stokes
  drift, literature-correction, and multi-precision CSV tables under
  `docs/data/`. Run it with `make measure`.
- The script `docs/plots/draw.py` reads `docs/data/*.csv`, writes the shared
  rounded values and tables to `docs/numbers.json`, and draws all ten
  transparent vector SVGs plus the synchronized steepening animation GIF under
  `docs/figures/` with automated label-overlap checks via `docs/plots/style.py`.
  Run it with `make figures`.
- The scripts `docs/examples/tut_*.jl` hold the four progressive five-act
  tutorials, verified standalone with `make tutorials` and in one combined
  session during `make docs check`.
- Running `make docs check` invokes `WaterWaveDocs` to compile the Typst PDF
  manual (`docs/build/manual.pdf`), its standalone Typst source archive
  (`docs/build/manual-source/`), and all fifteen synchronized online pages.
