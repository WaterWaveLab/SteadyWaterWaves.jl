<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Fenton file interchange

Read legacy `DATA.DAT` input decks into `SteadyWaveProblem` records and write any single-valued irrotational wave into Table 7-1 and Appendix B.6 solution tables.

Engineering archives and coastal benchmarks frequently store steady-wave specifications in the text format documented by [Fenton2015](@cite), Section 6.1 and Table 6-1. Clean-room readers and writers in `SteadyWaterWaves` translate directly between those decks and arbitrary-precision `SteadyWaveProblem` and `PeriodicWave` objects on our still-water datum (`z = 0`, bed at `z = −d`). See [sec-fenton-io](@manual) for the exact scaling divisors and harmonic conversion formulas.

## Reading and writing `DATA.DAT` decks

Each wave entry in a `DATA.DAT` file consists of eight lines: a one-line title, the relative wave height (`H_w/d > 0` in finite depth or negative `−H_w/λ < 0` in deep water), the horizontal selector (`Wavelength` or `Period`), the dimensionless scale (`λ/d` or `τ √(g/d)` in finite depth), the current criterion (`1` for Eulerian current `ū₁`, `2` for mass-transport current `ū₂`), the dimensionless current, the mode count or theory order `N ⩾ 1`, and the height-step count. Parsing stops at a `FINISH` terminator or end of stream, accepts Fortran `D`-exponent notation, and tolerates trailing comments after the first token on lines two through eight.

The September 2018 revision of [Fenton2015](@cite), p. 2, excludes a prescribed period in deep water. When reading deep-water entries (`raw_height < 0`), `read_fenton_data` infers the wave steepness `s = π H_w / λ` at unit wavenumber `k = 1` (`λ = 2π`) and retains the parsed tokens without inventing a finite depth. Following Sections 6.1.5, 8.1, and 9.1 of [Fenton2015](@cite), the returned record also exposes `stokes_order = min(N, 5)`, `cnoidal_order = min(N, 5)`, and `cnoidal_aitken = (N ⩾ 6)`.

```text
using SteadyWaterWaves

deck = """
Fenton Table 6-1 example
0.5
Wavelength
10.0
1
0.0
20
1
FINISH
"""
records = read_fenton_data(IOBuffer(deck); depth = 1.0, gravity = 1.0, density = 1.0)
wave = solve(records[1].problem, FourierSolver(modes = records[1].modes))
buf = IOBuffer()
write_fenton_data(buf, wave; title = records[1].title, modes = records[1].modes)
(records[1].title, round(wave.speed; digits = 6), length(String(take!(buf))))
```

## Exporting and parsing Table 7-1 solution tables

The functions `write_fenton_solution` and `read_fenton_solution` serialize and recover the nineteen global wave quantities of Table 7-1 of [Fenton2015](@cite) in both `(ρ, g, k)` and `(ρ, g, d)` dimensionless scalings alongside the dimensionless Fourier potential and elevation coefficients `(B_j, E_j)` of equations (A-5) and (B-9). Setting `flat = true` writes a tab-separated flat layout suited for spreadsheets and scripts (`SOLUTION-FLAT.RES` style), whereas `flat = false` writes a column-aligned report (`SOLUTION.RES` style).

Neither the June 2013 nor the December 2018 edition of [Fenton2015](@cite) documents the byte-level column format of `SOLUTION-FLAT.RES`. Our clean-room writer therefore uses a transparent `#`-comment header (recording the Williams–Fenton limiting height ratio of [Williams1981](@cite) and [Fenton1990](@cite) and the Stokes–Ursell number `SU`) followed by the nineteen Table 7-1 rows and the `(j, B_j, E_j)` harmonic rows. The parser accepts both our own layouts and classic whitespace- or tab-separated Table 7-1 outputs, and rejects rotational or overhanging waves whose fields do not admit a single-valued potential expansion.

In Appendix B.6 of [Fenton2015](@cite), equation (B-9) evaluates the free-surface elevation with a trapezoidal cosine sum whose Nyquist mode `j = N` carries weight one half, whereas the velocity-potential harmonics `B_1, ..., B_N` carry full weight and use the bed datum `Y = z + d`. Our writer converts crest-normalized Fourier, conformal, Stokes, and cnoidal waves to those exact `(B_j, E_j)` conventions without exponential overflow, and row 17 stores the true laboratory bed velocity mean square `D_b + U²` rather than the zero-current expression `B − c²` (see [kinematics and global integrals](kinematics.md)). Work through [Tutorial 7](tutorial-lagrangian-fenton.md) for a complete round-trip benchmark.
