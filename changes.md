# Changes

## Unreleased

### Added: `BoundaryDriving` supports BCS baths (left/right same family)

`BoundaryDriving` previously restricted both baths to `AbstractDiscreteNormalBath`. The
struct now accepts `AbstractDiscreteBCSBath` as well; the left and right baths must be of
the same family (both normal or both BCS — mixed combinations throw `MethodError`), and
BCS baths must have `μ = 0` (`ArgumentError`), mirroring `Toulouse`.

For BCS baths the fermion modes are doubled into particle/hole branches following the
`Toulouse`/BCS-bath conventions: the system occupies sites `1:2L` (the `L` particle-branch
bands followed by their hole-branch copies, both carrying `hsys`), each bath frequency
occupies the two sites `(2k-1, 2k)` with the pairing `-Δ` between them; the system
particle branch couples to the bath particle modes and the hole branch to the hole modes.
`hamiltonian` returns a `GenericQuadraticHamiltonian`; `cmatrix`, `thermocdm` and
`separablecdm` return the Bogoliubov-de Gennes doubled form of size `2·num_sites(m)` (see
`bcs_cmatrix`). The current operators act on both branch contacts; their operator matrix
is over the model sites `1:num_sites(m)` and contracts with the particle-branch block of
the BdG cdm.

For BCS baths `fermionicseparabledm(m, sysdm)` initializes BOTH system copies in
`sysdm`; `sysdm` should be number conserving (vanishing one-point functions), so that the
dm and `separablecdm` describe the same quadratic observables — the cdm formalism cannot
encode cross-copy one-point correlations.

All normal-bath behavior is unchanged (the `NormalBoundaryDriving` /
`BCSBoundaryDriving` aliases dispatch the two families; `eltype` / `particletype` of the
model are now read from the fields, since the bath type parameter is a `Union` when the
two baths have different concrete types, e.g. a BCS bath and a BCS vacuum bath). New ED
cross-checks in `test/exactdiagonalizations/boundarydriving.jl` pin the conventions
against full Fock-space references, including the `Δ = 0` reduction to the normal model
and a mixed finite-β BCS / BCS-vacuum construction smoke test.

### Fixed: stale `spectrumshift` expectation aborted the test suite

Commit 1b27e5e defined the discrete-family `spectrumshift` convention as ω − μ
(grand-canonical chemical-potential absorption) but left one stale expectation
(`ws .+ μ`) in `test/spectrumfuncs/spectrumfuncs.jl`; a top-level testset failure aborts
the `runtests.jl` include chain, so the suite died at the first file. The expectation now
follows the committed convention (`ws .- μ`).

### Fixed: silent spectral-mass loss in continuous-bath discretization (precision bug)

`spectrum_couplings` (and the four constructors that call it: `discretebath` /
`discretevacuum` / `discretebcsbath` / `discretebcsvacuum`, the `discretebath(b; δw)`
path included) dropped every cell whose integrated spectral weight `∫f ≤ atol` with the
default `atol = 1e-6`. For smooth spectra vanishing at the band edges, refining the grid
δw pushes more edge cells below the threshold, so the silently lost spectral mass grew
superlinearly with refinement (measured 8e-7 → 4e-5 for δw 0.02 → 0.00125 on the
bug-report spectrum), and phase-sensitive real-time observables evaluated on the
discretized bath **diverged instead of converging** (impurity ⟨n(t)⟩ error worsened
30× from δw = 0.02 to 0.00125). Equilibrium-type observables are diluted by the smooth
thermal weights but drift as well once δw is fine enough. See
`bugreports/2026-11-16-discretebath-spectral-mass-loss-and-coupling-convention.md`.

**Fix.** The default `atol` is now `0.0`: only nonpositive cells are dropped, and the
total spectral weight `Σ fs` equals `∫f` up to quadrature error (measured at machine
precision, ≤ 1.2e-16 relative, for every δw). The `atol` keyword keeps its meaning
(absolute lower threshold on the per-cell weight), so code passing `atol` explicitly
keeps its old truncation behavior exactly.

**Migration.** Fine-grid discretizations (δw ≲ 0.05) now return more modes and slightly
different (convergent) values; downstream references/anchors built on fine `discretebath`
grids should be regenerated. Coarse grids (δw ≳ 0.1) are unaffected at the 1e-16 level.

Also corrected the `spectrum_couplings` docstring, which wrongly documented the return
value as hybridizations `Vn` with `|Vn|² = ∫ f²`: the function integrates the spectral
density `f` itself and returns the per-cell spectral weights `Wn = ∫f` (the paper's
`|Vn|²`), which feed `DiscreteSpectrum.fs`; the hybridizations of the resulting bath are
`spectrumcouplings(::DiscreteBath) = sqrt.(fs)`. The misleading commented-out
`sqrt(v1)` line was removed. The function name is kept for compatibility.

### Internal: `src/quadraticsystems` split from `src/exactdiagonalizations` (no interface change)

The source folder `src/exactdiagonalizations` previously mixed the two solution routes
of quadratic Hamiltonians. It is now split so that each folder holds one route; all
exported names and signatures are unchanged, only the file layout moved:

- `src/quadraticsystems/` (new) — the fast code based on the quadratic Hamiltonian
  representation: term types, Hamiltonian containers and the coefficient matrix
  (`hamiltonians.jl`), the `EigenCache` / `timeevo` / cdm machinery (`cache.jl`), the
  BCS coefficient matrices (`bcscache.jl`), the bath-level `hamiltonian` / `cmatrix` /
  `thermocdm` constructors (`baths.jl`), the free-particle Green's functions
  (`greenfunctions.jl`, `contourgreenfunctions.jl`) and the quadratic Toulouse /
  Bogoliubov / boundary-driven models (`toulouse.jl`, `bogoliubov.jl`,
  `boundarydriving.jl`).
- `src/exactdiagonalizations/` — only the brute-force full-Fock-space constructions
  (matrix representations of the fermionic/bosonic operators of dimension 2^L / d^L and
  the thermal many-body density matrices, `operators.jl`) plus the full-space
  correlation functions and Lindblad dynamics (`correlations.jl`); kept as the
  benchmark reference for the fast quadratic-systems methods.

`src/quadraticsystems` is included before `src/exactdiagonalizations` in
`src/ImpurityModelBase.jl`, so the benchmark code may build on the quadratic-systems
infrastructure, but not vice versa.

### New: contour-ordered Green's functions (Keldysh / Kadanoff / Matsubara containers)

New container types for the contour-ordered single-particle Green's functions of
free-particle baths, with uniform `branch` accessors and Fock-benchmarked
constructors, intended as the ED reference for downstream TEMPO / GTEMPO
benchmarks (all in `src/exactdiagonalizations/contourgreenfunctions.jl`):

- `RealGreenFunctions` — closed real-time (Keldysh) contour; stores the lesser
  (`G₊₋`) and greater (`G₋₊`) cross blocks over the real-time nodes;
  `branch(x; b1, b2)` with `b1, b2 ∈ (:+, :-)` derives all four contour blocks
  (the diagonal blocks through the contour-ordering sector rule).
- `MixedGreenFunctions` — L-shaped (Kadanoff–Baym) contour; additionally stores
  the mixed (`G₊τ`, `Gτ₊`) and Matsubara (`Gττ`) blocks; `branch` accepts
  `b1, b2 ∈ (:+, :-, :τ)`.
- `ImagGreenFunctions{T}` — Matsubara-only container with a single field
  `data::Matrix{T}`, `data[m, n] = −i⟨T̂ x(τₘ) x†(τₙ)⟩`; the data equals the
  `(τ,τ)` Kadanoff block, so
  `branch(kadanoff, :τ, :τ) == matsubara.data` on matching grids.
- `branches(x)` — the contour branches carried by the container
  (`(:+, :-)` / `(:+, :-, :τ)` / `(:τ,)`).

Constructors (thermal equilibrium; the lesser/greater weights and statistics
signs follow the existing `free*_greater_lesser` conventions):

- `freefermions_keldysh_gfs(h, ts, i, j=i, cache; β, μ=0)` /
  `freebosons_keldysh_gfs(h, ts, i, j=i, cache; β, μ=0)` → `RealGreenFunctions`
- `freefermions_kadanoff_gfs(h, ts, τs, i, j=i, cache; β, μ=0)` /
  `freebosons_kadanoff_gfs(h, ts, τs, i, j=i, cache; β, μ=0)` → `MixedGreenFunctions`
- `freefermions_matsubara_gfs(h, τs, i, j=i, cache; β, μ=0)` /
  `freebosons_matsubara_gfs(h, τs, i, j=i, cache; β, μ=0)` → `ImagGreenFunctions`

All benchmarks (single- and two-mode baths; Keldysh, Kadanoff and Matsubara
blocks; KMS identities; retarded-function consistency with `freefermions_Gt` /
`freebosons_Gt`) live in `test/exactdiagonalizations/greenfunctions.jl`.

### `freebosons_Gt` now returns the physical retarded Green's function (interface change)

`freebosons_Gt` (both the equilibrium and the `ρ₀` variants) returned the wrong object:
it applied the fermionic formula `G>(t) − G<(t)` verbatim, but the codebase bosonic
lesser carries the correlation convention

    G<(t) = +i⟨b†(0)b(t)⟩ = −(physical, Haug–Jauho lesser)

so the old return value was `G>(t) − G<(t) = −i(1 + 2n̄ₖ)e^{−iεₖt}` per mode — *not* a
Green's function of the commutator. It is now the physical retarded function

    Gᴿ(t) = −iθ(t)⟨[b(t), b†(0)]⟩ = G>(t) + G<(t) = −i e^{−iεₖt} per mode,

computed as the **sum** of the two outputs of `freebosons_greater_lesser`, consistent
with the analytic solutions, which already used
`freeboson_Gt = freeboson_greater + freeboson_lesser`.

**Migration.** Code that relied on the old return value should replace it with
`G>(t) − G<(t)` built from `freebosons_greater_lesser` directly:

```julia
# old (buggy) behaviour, recoverable as:
gl = freebosons_greater_lesser(h, i, j; β=β, μ=μ)
old_gt(t) = gl(t)[1] - gl(t)[2]
# new behaviour:
gt = freebosons_Gt(h, i, j; β=β, μ=μ)   # gt(t) == gl(t)[1] + gl(t)[2] == Gᴿ(t)
```

i.e. `new = old + 2·(second output of freebosons_greater_lesser)`.

**Unaffected:** `freefermions_Gt` (its `G> − G<` was already the physical retarded
function), the outputs of `freebosons_greater_lesser` / `freefermions_greater_lesser`
(convention unchanged, now documented), `free*_Gτ`, and all analytic solutions.
The contour Green's functions (`free*_keldysh_gfs`) were already built on the physical
convention and are unaffected.

### BCS contour Green's functions: attempted and withdrawn

An implementation of `BCSGreenFunctions{C}` (normal uu / pair-creation ud /
pair-annihilation du families over the particle-hole doubled BdG space, with
`bcs_keldysh_gfs` / `bcs_kadanoff_gfs` / `bcs_matsubara_gfs`) was attempted and
**removed again**: the normal family (uu) and the Δ = 0 reduction validate against
a Fock-space benchmark, but the conventions of the anomalous families (the ud/du
Wick contractions and their Kadanoff τ-sectors) could not be pinned down — the
directly computed slot-slot covariance disagrees with every assembly formula
derivable from the extended cdm's particle-hole blocks. The benchmark (kept as a
reference for a future attempt) can be recovered from the git history of
`test/exactdiagonalizations/greenfunctions.jl`. Completing this requires
confirming the conventions against the Fock-tested BCS machinery of the QuAPI
package.

### Test environment: `Pkg.test()` fixed

`[extras]`/`[targets]` sections were added to `Project.toml` declaring the `Test` and
`Random` stdlibs, so `Pkg.test()` no longer fails with "Package Test not found".
