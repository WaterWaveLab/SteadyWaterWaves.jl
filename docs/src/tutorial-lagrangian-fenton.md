<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 7. Track Lagrangian particles and exchange Fenton files

Predict whether a particle returns to its starting point, measure how far it travels, then recover a wave profile from two Fenton solution tables.

Run the five parts in order in one Julia session after [installation](index.md). The first three use `k = g = ρ = 1` and zero Eulerian current. Steepness means `ε = kH_w/2`, with `H_w` measured from trough to crest. See [sec-tut-lagrangian-fenton](@manual) for the complete exercise.

## Predict where a particle returns

Imagine marking a particle below the surface of the deep-water wave of [Gerstner1809](@cite). After one period the crest has travelled one wavelength. The marked particle has traced a circle and returned home. In the material coordinates of [Bennett2006a](@cite), keep the labels `α` and `β` fixed as time advances. The label `β = 0` marks the surface.

Set `ε = 0.5` and follow a particle at `β = −0.5`. Its radius is `q/k` with `q = ε exp(kβ)`. The determinant `J = 1 − q²` stays positive and the vorticity `ω = w_x − u_z = 2kcq²/J` increases towards the surface. The sign follows our choice of upward vertical coordinate and curl component. See [Henry2008](@cite) for the rotational wave and [sec-lagrangian](@manual) for the map and the energy calculation.

[tut_lagrangian_fenton-1](@example)

Zero impulse leaves room for energy transport. The mean kinetic energy `K`, potential energy `V` and radiation stress `S_xx` each equal `7/128`. The total energy `K + V` is `7/64`. The pressure work contributes to the wave power `F = cK`. Independent integration checks all five quantities, including the zero impulse.

## Distinguish a wave period from a particle passage

Now choose irrotational waves of steepness `0.2`. The particle advances a little as each crest passes. The next crest takes `T_p = λ/(c − u_D)` to catch up, where `u_D` is the mean drift in these units. Predict an advance of `u_D T_p` for each passage.

Compare the seventh-order series of [Clamond2007a](@cite) and the fifth-order construction of [Buldakov2006](@cite) with the converged conformal solution of [Clamond2018b](@cite). Include the fifth-order Eulerian expansion of [Fenton1985](@cite) for the waves of [Stokes1847](@cite).

[tut_lagrangian_fenton-2](@example)

The reference speed is about `1.020203` and the crest elevation is `0.221159`. All three speed errors are below `0.04` percent. The surface drift is more sensitive. The reference gives `0.040913` and the Buldakov approximation gives `0.040235`. For both material maps, [`particle_trajectory`](@ref) finds the initial labels once. Each additional time costs `O(1)` operations, even when the requested times skip many passages.

For the animation, place three markers at `kα = 0, 0.78, 1.45` and `kβ = 0, −0.5, −1.2` respectively. Open symbols mark starting positions and filled symbols follow the particles. The horizontal axis of each lower plot counts local passage periods, which vary with depth in the irrotational wave.

[Particle tracks at steepness 0.35 over two passages. Each clock counts passages at its own depth. The Gerstner particles close their circles on the left. The Clamond particles on the right advance most at the surface. The lower traces show accumulated mean drift.](@animation:anim-lagrangian-orbits)

## Check a printed profile against its prescribed height

Use `kd = π/4` and `ε = π/20` for the irrotational wave in Figures 4 and 5 of [Clamond2007a](@cite). Figure 6 compares this wave with the rotational Gerstner-like approximation. Predict `H_w/d = 2ε/(kd) = 0.4` before calling a solver. The printed equation (7.3b) gives about `0.52539`. With `S = sech(2kd)`, the first harmonic needs `−17S³` in its cubic numerator and the third needs `(1 − S)³` in its denominator. The two cubic contributions then cancel at both extrema.

[tut_lagrangian_fenton-3](@example)

Both third-order approximations recover the predicted height. To check the net drift, compare the surface particle's position at the start and end of one passage. It returns to its original elevation in both waves. It advances by about `0.25469` in the irrotational wave and returns to its starting point in the rotational wave. The [Lagrangian guide](lagrangian.md) gives their depth and order limits.

## Read two wave specifications

Use the finite-depth example from Table 6-1 of [Fenton2015](@cite) with `d = g = ρ = 1`. The second record encodes deep water by writing `−H_w/λ = −0.05`. Its fourth line is a placeholder and the reader sets `k = 1`. Use `Wavelength` for deep water. The revised instructions exclude a prescribed period in this case.

[tut_lagrangian_fenton-4](@example)

The Fourier method of [Rienecker1981](@cite) and [Fenton1988](@cite) starts with the specified 20 harmonics. The finite case refines to 80 modes and gives a speed of about `1.017759`. The deep case retains 20 and gives `1.012414`. Writing the original records preserves both input counts. Replace the in-memory buffers with paths to exchange files on disk.

## Recover the finite-depth surface

Export the refined finite-depth solution twice. The flat layout uses tabs and the report aligns columns for reading. Both layouts follow the quantities and scales in Table 7-1. The [file guide](fenton-io.md) explains which layout details the published instructions leave open.

The two columns use length scales `1/k` and `d`. For a divisor proportional to `Lᵖ`, multiply the depth column by `(kd)ᵖ` to obtain the wavenumber column. Multiplication also checks the zero current without dividing by zero. See [sec-fenton-io](@manual) for all nineteen exponents.

[tut_lagrangian_fenton-5](@example)

The cosine sum in equation (B-9) of Fenton's Appendix B.6 gives `kη`. Halve only its last coefficient `E_N` and divide the sum by `k`. The final term of the refined series is already near roundoff. End a second table at mode 20 and check that half its final entry equals the interior coefficient `0.000001913485` of the full table. Both full layouts recover the original elevation to within `10⁻¹²` over 257 points. This check uses a single-valued irrotational wave. A rotational Gerstner wave has no velocity potential to export in the same harmonic table.
