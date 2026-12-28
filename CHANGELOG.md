# Changelog

All notable changes to CTDirect will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [2.1.1] - 2026-12-28

### 📦 Dependencies

- **ExaModels 0.15 is supported** alongside 0.12, and DocStringExtensions 0.10 alongside 0.9
  ([#694](https://github.com/control-toolbox/CTDirect.jl/pull/694)).
- Tests: MadNLP 0.11, MadNLPGPU 0.11 and CUDSS 1 are allowed.

### ✅ Compatibility

- **No breaking changes**: bounds are extended, none is removed. See [BREAKING.md](BREAKING.md).

## [2.1.0] - 2026-12-02

### ✨ New Features

- **Readable display of `DOCP`, `DOCPCache` and `ExaBuildCache`**
  ([#685](https://github.com/control-toolbox/CTDirect.jl/issues/685)). They fell back to
  Julia's default display, which printed the full `CTModels.Model` type, the time grid and
  every bound vector. They now show the scheme, the number of steps and the NLP sizes, in
  a tree (`text/plain`) or on one line, without type parameters; the length no longer
  depends on the grid size:

  ```text
  DOCPCache
  ├─ scheme: Trapeze (Implicit Trapeze aka Crank-Nicolson, 2nd order, A-stable)
  ├─ steps: 100
  └─ NLP: 303 variables, 204 constraints
  ```

  `ExaBuildCache` is shown as `ExaBuildCache(getter)`.

### 🧪 Testing

- Display of `DOCP`, `DOCPCache` and `ExaBuildCache`: exact output on the double
  integrator, every collocation scheme, direct shooting, the Exa build cache, output size
  independent of the grid, and colors.

### 📦 Dependencies

- CTSolvers lower bound raised from `0.7` to `0.7.1`: the first release that keeps
  `show(docp)` of a `DiscretizedModel` short once the cache is displayed
  ([CTSolvers.jl#341](https://github.com/control-toolbox/CTSolvers.jl/pull/341)).

### ✅ Compatibility

- **No breaking changes**: the display of `DOCP`, `DOCPCache` and `ExaBuildCache` changes,
  the API does not. See [BREAKING.md](BREAKING.md).

## [2.0.0] - 2026-11-13

### 🐛 Bug Fixes

- With the `:exa` modeler, `dual(sol, ocp, :label)` of a path or boundary constraint returned
  `0`, a value nobody computed: the `:exa` getter does not return these multipliers yet
  ([CTParser.jl#414](https://github.com/control-toolbox/CTParser.jl/issues/414)). They are
  now unknown: `dual` throws a `PreconditionError` whose message says so, and points to the
  `:adnlp` modeler ([#672](https://github.com/control-toolbox/CTDirect.jl/issues/672)).

### 🛠 Enhancements

- The path and boundary duals are given to `CTModels.build_solution` by label
  (`duals=Dict(label => value)`), no longer by position: a solve no longer prints the
  deprecation warning of CTModels 0.21.1. The duals read with `dual(sol, ocp, :label)` are
  unchanged with `:adnlp` ([#672](https://github.com/control-toolbox/CTDirect.jl/issues/672)).

### 🔄 Refactoring

- `import` is replaced by `using` in `src/` ([#617](https://github.com/control-toolbox/CTDirect.jl/issues/617)); no change for callers.

### 🧪 Testing

- `test/ci/test_duals.jl`: the duals by label with `:adnlp` (path labels of one and two
  rows, boundary labels), no deprecation warning, the unknown duals of `:exa`, and the
  backend-agnostic figure of an `:exa` solution with its path constraints.

- Release workflows: `ReleaseGate.yml` (the gate of a release PR, `REL1`–`REL7`) and
  `ReleaseTag.yml` (tag and GitHub release of a merged release PR) call CTActions;
  `Breakage.yml` moves to `breakage-suite.yml` (one report, the `REL1` check of a release
  PR) and also runs on push to `main`; `Documentation.yml` accepts `workflow_dispatch`.

### 📚 Documentation

- ct-conventions pinned at 0.5.0 in `AGENTS.md` (read from a git-ignored clone in
  `.conventions/`); `AGENTS.md` cites rules by identifier, `CLAUDE.md` redirects to it, and
  the references to the former Handbook become rule identifiers. One `.markdownlint.json`
  (`GEN2`) replaces the `markdownlint-disable MD024` comment of this changelog (`CHG2`).
- ct-conventions pinned at `v0.7.0` in `AGENTS.md`: the release rules `REL1`–`REL7` in the
  index, and a *Recurring tasks* section pointing to the release recipe of ct-agents.
- ct-agents pinned at `v0.2.0` and ct-conventions at `v0.7.1` in `AGENTS.md`: the recipes (the
  release) are read from a git-ignored clone in `.ct-agents/` at that tag, not from `main`
  of ct-agents, and the proposal of a release states the versions applied. The clone of the
  conventions is now `.ct-conventions/` (it was `.conventions/`), like `.ct-agents/`.
- ct-agents pinned at `v0.3.0` in `AGENTS.md`: at the close of a release the agent runs
  `release.jl audit`, which checks the trail the release left.
- ct-conventions pinned at `v0.13.0` and ct-agents at `v0.5.0` in `AGENTS.md`; the `Release` workflow of CTActions is called from `.github/workflows/Release.yml`.

### 📦 Dependencies

- The bounds of the GPU packages keep only the newest major
  ([#625](https://github.com/control-toolbox/CTDirect.jl/issues/625)): CUDA `6`, CUDSS `0.8`,
  MadNLP `0.10`, MadNLPGPU `0.10`.
- `[compat]` moves to the current releases of the ecosystem, all in General: CTModels
  `0.19` → `0.21`, CTSolvers `0.5` → `0.7`, CTParser `0.9` → `0.9.6` (the first CTParser
  `0.9` in General). CTBase stays at `0.30`.
- CTModels lower bound `0.21.1`: the first version that takes the duals by label.
- With CTSolvers `0.7`, the multipliers of a **maximisation** problem follow the convention of
  the equivalent minimisation (`min f` and `max -f` give the same costate and duals): the
  costate, the path duals and the boundary duals of a `max` problem change sign. A `min`
  problem is unchanged. CTDirect passes the multipliers on as they are; the change comes from
  CTSolvers ([BREAKING.md of CTSolvers, v0.7.0](https://github.com/control-toolbox/CTSolvers.jl/blob/main/BREAKING.md)).

### ✅ Compatibility

- **First stable release of the 1.1 line. Breaking relative to `1.0.12`**, through `1.1.0-beta` and `1.1.1-beta` (see their entries
  and [BREAKING.md](BREAKING.md)); **this entry itself adds no breaking change**: the public API
  is unchanged. Two near-breaking changes, see [BREAKING.md](BREAKING.md): the sign of the costate and of the path and boundary duals of a
  maximisation problem (CTSolvers 0.7), and, with `:exa`, the dual of a path or boundary
  label throwing instead of returning a wrong `0`.

## [1.1.6-beta] - 2026-08-30

Fixes two more unresolved cross-references in inherited discretization docstrings, same shape
as 1.1.4-beta's `DOCPCache` fix.

### Documentation

- Replace the local `@ref` links to `CTDirect.Collocation` / `CTDirect.DirectShooting` in the
  `default_parameter` / `available_parameters` docstrings (and a handful of others) with inline
  code, so they remain valid when only those docstrings — not the type docstrings themselves —
  are transcluded by a downstream package's docs build
  ([#631](https://github.com/control-toolbox/CTDirect.jl/issues/631)).

## [1.1.5-beta] - 2026-08-30

Widens compatibility with the current CTBase, CTModels, and CTParser beta releases.

### ✅ Compatibility

- **CTBase** compatibility now includes `0.29` and `0.30`, and **CTModels** compatibility now
  includes `0.18` and `0.19` ([#629](https://github.com/control-toolbox/CTDirect.jl/issues/629)).
- CTParser remains at the `0.9` compatibility range and is verified with `0.9.4-beta`, which
  supports CTBase 0.30.
- **No breaking changes.** This release only widens accepted dependency versions; no CTDirect
  source or public API changes are included.

## [1.1.4-beta] - 2026-08-30

Fixes the unresolved `DOCPCache` cross-reference in inherited discretization docstrings.

### Documentation

- Replace the local `@ref` links to the internal `DOCPCache` type with inline code so the
  docstrings remain valid when rendered by downstream packages ([#630](https://github.com/control-toolbox/CTDirect.jl/issues/630)).

## [1.1.3-beta] - 2026-08-28

Aligns every error site in `src/` on the CTBase exception types and documents every
undocumented `src/` symbol. Dependency-wise it is identical to 1.1.1-beta.

### 🔧 Changed

- **Every error site in `src/` now raises a typed `CTBase.Exceptions` subtype**
  ([#627](https://github.com/control-toolbox/CTDirect.jl/issues/627)), the same alignment
  CTParser did in 0.9.0. Six untyped `error(...)` / `ArgumentError` throws in
  `src/DOCP_data.jl` and `src/ode/common.jl` become `IncorrectArgument` (non-strictly-increasing
  `time_grid`, unknown discretization scheme, unknown getter value) and `NotImplemented`
  (the `DOCP_Jacobian_pattern` / `DOCP_Hessian_pattern` interface stubs), each with
  `got` / `expected` / `suggestion` / `context` fields so callers can `catch` precisely and
  the user gets the structured `Reason / Context / Hint` block. The unknown-scheme
  `expected` is derived from the real dispatch branches rather than a hand-written list
  (the string that drifted in [#624](https://github.com/control-toolbox/CTDirect.jl/issues/624)),
  and the `suggestion` points at the smaller `:exa` set, which CTParser validates
  separately. See the non-breaking note in [BREAKING.md](BREAKING.md).

### 🧪 Testing

- The `:variable`-scheme regression test (`test/ci/test_discretization.jl`) is tightened
  to `@test_throws Exceptions.IncorrectArgument`; new `@test_throws` for a non-increasing
  `time_grid`; `Exceptions` imported in `test/test_common.jl`.
- The `:truck_trailer` `:manual`-backend ADNLP test is disabled, same
  [ADNLPModels.jl#383](https://github.com/JuliaSmoothOptimizers/ADNLPModels.jl/issues/383)
  root cause as `:moonlander` / `:quadrotor` in 1.1.2-beta. Re-enable tracked by
  [#626](https://github.com/control-toolbox/CTDirect.jl/issues/626).

### 📚 Documentation

- **`Collocation` and `DirectShooting` now carry docstrings**
  ([#623](https://github.com/control-toolbox/CTDirect.jl/issues/623)). Both discretizer
  structs were undocumented, so OptimalControl.jl's API reference produced a "no docs
  found" warning when transcluding `CTDirect.Collocation`. Each now states what the
  transcription is, when to prefer it over the other, its supported modeler backends, and
  how to select it from the explicit-mode API.
- **The remaining 24 undocumented `src/` symbols now carry docstrings**
  ([#628](https://github.com/control-toolbox/CTDirect.jl/issues/628)): the `CTDirect`
  module, `Scheme` subtypes `Euler` / `Midpoint` / `Trapeze` and the `GenericIRK` /
  `GenericIRKStagewise` abstract types, the `Strategies.id` / `parameter` / `options` /
  `metadata` methods and kwarg constructors of both discretizers, the `getter` /
  `add_nonzero_block!` helpers and a few internal defaults. `src/ode/variable.jl` is left
  as-is (WIP, not compiled).
- **`docs/api_reference.jl` file lists resynced with the current `src/` layout.** They
  named files that no longer exist (`collocation_core.jl`, `disc/*.jl`) and omitted
  `direct_shooting.jl`, `DOCP_cache/data/functions/variables.jl` and
  `ode/irk_stagewise.jl`; since the generator silently ignores missing paths, those
  symbols were absent from the generated API reference.

### ✅ Compatibility

- **No breaking changes.** The error *types* change from `ArgumentError` / `ErrorException`
  to `CTException` subtypes, but the throws fire only on invalid input, so no working code
  can depend on them. See the non-breaking note in [BREAKING.md](BREAKING.md).

## [1.1.2-beta] - 2026-08-27

Drops a discretization scheme that was advertised but never functional, and adds the
`CHANGELOG.md` / `BREAKING.md` pair the Handbook requires. Dependency-wise it is
identical to 1.1.1-beta.

### 🐛 Bug Fixes

- **The `:variable` discretization scheme is removed** ([#624](https://github.com/control-toolbox/CTDirect.jl/issues/624)).
  It was listed in the `:scheme` option description (so `describe(:collocation)` offered
  it) and had a live dispatch branch, but its implementation `src/ode/variable.jl` is not
  compiled — `#include("ode/variable.jl")` in `src/CTDirect.jl` is commented out — so
  `solve(...; scheme=:variable)` failed with a raw
  `UndefVarError(:VariableStepODE, …, CTDirect)` from CTDirect's internals. The
  advertisement and the dead branch are gone; `scheme=:variable` now raises the normal
  `"Unknown discretization method"` error like any other unknown symbol. The WIP file and
  its commented `include` stay in place. See the non-breaking note in
  [BREAKING.md](BREAKING.md).
- **The unknown-scheme error message matches the real dispatch** (`src/DOCP_data.jl`). It
  listed `:gauss_legendre_2_stagewise` / `:gauss_legendre_3_stagewise`, which no branch
  accepts, and omitted `:gauss_legendre_2_constant_control` /
  `:gauss_legendre_3_constant_control`, which are accepted.

### 🧪 Testing

- Regression test for the removed `:variable` scheme (`test/ci/test_discretization.jl`).
- The `:moonlander` and `:quadrotor` `:manual`-backend ADNLP tests are disabled pending
  [JuliaSmoothOptimizers/ADNLPModels.jl#383](https://github.com/JuliaSmoothOptimizers/ADNLPModels.jl/issues/383)
  — `SparseReverseADHessian` records its tape on uninitialised memory, and moonlander's
  unbounded `theta` inside `cos`/`sin` turns a garbage `-Inf` seed into a `DomainError`
  at model-build time. Deterministic on the Julia 1.12 runners, flaky on 1.10. Re-enable
  tracked by [#626](https://github.com/control-toolbox/CTDirect.jl/issues/626).

### 📚 Documentation

- Added `CHANGELOG.md` and `BREAKING.md` (Handbook two-file convention), with a baseline
  entry at 1.0.12.
- `docs/src/index.md`: the default collocation scheme is `:midpoint`, not `:trapeze`.

### ✅ Compatibility

- **No breaking changes.** The `:variable` scheme was never functional, so its removal
  affects no working code. See the non-breaking note in [BREAKING.md](BREAKING.md).

## [1.1.1-beta] - 2026-08-26

Adds the "1-D is a scalar" call-boundary contract and realigns every compat bound with
the stable ecosystem (CTBase 0.29, CTModels 0.18, CTSolvers 0.5) and CTParser 0.9.0-beta.

### 💥 Breaking Changes

#### 1-D state / control / variable reach user functions as scalars

A per-DOCP `DOCPshape` is precomputed and applied immediately before every call into a
user OCP function (dynamics, Lagrange cost, Mayer cost, path and boundary constraints),
across all seven schemes. A state, control or optimisation variable declared with
dimension 1 is now passed as a `Number`, driven by the declared dimension rather than the
runtime type — matching the convention already used by CTModels and CTFlows. The in-place
derivative buffer handed to the dynamics stays a length-1 vector.

**Migration**: problems that index 1-D quantities with `[1]` or call `only(...)` are
unaffected (`x[1] == x` and `length(x) == 1` for a scalar). Code that branches on
`x isa AbstractVector`, or that calls vector-only methods on a 1-D quantity, must accept a
`Number` too — `x isa Union{Number,AbstractVector}`, or normalise with `only(x)`.

```julia
# Before — 1-D state always a length-1 vector
function dynamics!(dx, t, x, u, v)
    dx[1] = x[1] * u[1]
end

# After — 1-D state is a scalar; the derivative buffer is still a vector
function dynamics!(dx, t, x, u, v)
    dx[1] = x * u
end
```

See [BREAKING.md](BREAKING.md).

### 🔧 CI

- The `CI`, `Documentation` and `Breakage` workflows are gated behind PR labels.
- `GPU.yml` (with its weekly cron) is folded into `CI.yml` as a GPU job running the
  dedicated `test/test_gpu.jl` suite; that job then moves off the retired `kkt` runner
  onto `occidata`.
- `test/test_gpu.jl` loads `CUDSS` explicitly — MadNLPGPU 0.10 no longer pulls it in
  transitively, and it is needed for MadNLPGPU's CUDA sparse-KKT extension to arm.

### 📚 Documentation

- `CLAUDE.md` / `AGENTS.md` repository navigation guide.

### 📦 Dependencies

| | from | to |
| --- | --- | --- |
| `CTBase` | `0.28` | `0.29` |
| `CTModels` | `0.15` | `0.18` |
| `CTParser` | `0.8` | `0.9` (0.9.0-beta) |
| `CTSolvers` | `0.4` | `0.5` |
| `ExaModels` | `0.11` | `0.12` |

CTParser 0.9's own breaking changes (the `:exa` emission now requires ExaModels ≥ 0.12;
its `String` errors become `CTException` subtypes) do not reach CTDirect: the ExaModels
builder is a closure from `CTModels.get_build_examodel`, never called directly, and no
test catches a string error from CTParser.

### ✅ Compatibility

- **Breaking**: the 1-D scalar call-boundary contract — see the entry above and
  [BREAKING.md](BREAKING.md). Problems that only index with `[1]` are unaffected. The
  dependency floors are raised; see the non-breaking note in [BREAKING.md](BREAKING.md).

## [1.1.0-beta] - 2026-07-28

Moves the discretization architecture onto the shared CTSolvers / CTBase machinery. This
is the entry point of the 1.1 line and its largest set of breaking changes.

### 💥 Breaking Changes

#### The discretization API follows the CTSolvers dispatch contract

`AbstractDiscretizer` is now owned by CTSolvers; CTDirect's local abstract type and its
`discretize` wrappers are removed, and `Strategies` / `Options` / `Core` / `Exceptions`
are imported from CTBase. The `(discretizer)(ocp)` closure factory is replaced by named
`CTSolvers.discretize` / `CTSolvers.build_model` / `CTSolvers.build_solution` methods
that dispatch on `(DiscretizedModel{<:Discretizer}, modeler)`.

**Migration**:

```julia
# Before
discretizer = CTDirect.Collocation()
docp = CTDirect.discretize(ocp, discretizer)
nlp  = docp.adnlp_model_builder(init; backend=:manual)

# After
discretizer = CTDirect.Collocation()
docp = CTSolvers.discretize(ocp, discretizer)
nlp  = CTSolvers.nlp_model(docp, init, CTSolvers.ADNLP(; backend=:manual))
```

See [BREAKING.md](BREAKING.md).

#### `DOCPCache` is immutable; `build_solution` consumes a `BuiltModel`

`DOCPCache` holds only the DOCP. The ExaModels getter, produced with the ExaModels
object, now rides an `ExaBuildCache` carried by the `CTSolvers.BuiltModel` that
`build_model` returns (`NoCache` for the ADNLP and direct-shooting paths). Nothing
mutates the shared `DiscretizedModel` cache any more, and `build_solution` dispatches on
the `BuiltModel`.

See [BREAKING.md](BREAKING.md).

#### Concrete discretizers must define `Strategies.parameter`

The CTBase 0.28 parameter contract requires
`Strategies.parameter(::Type{<:Collocation}) = nothing` and the same for
`DirectShooting`. Downstream discretizer types must add the method.

See [BREAKING.md](BREAKING.md).

### 📦 Dependencies

| | from | to |
| --- | --- | --- |
| `CTBase` | `0.18` | `0.28` (promoted to `[deps]`) |
| `CTModels` | `0.10` | `0.15` |
| `CTParser` | `[extras]` | `[deps]` |
| `ExaModels` | `0.9` | `0.11` |
| `CUDA` (test) | `5` | `5, 6` |
| `MadNLP` (test) | `0.9` | `0.9, 0.10` |
| `MadNLPGPU` (test) | `0.8` | `0.8, 0.10` |

### ✅ Compatibility

- **Breaking**: see the three entries above and [BREAKING.md](BREAKING.md). CTDirect is a
  low-level package; the affected surface is CTSolvers, OptimalControl.jl and any custom
  discretizer, not `@def` problem definitions.

## [1.0.12] - 2026-05-08 — baseline

This is the reference version. No changelog was maintained before this point; use
`git log` for earlier history. Breaking changes from this version onward are tracked in
[BREAKING.md](BREAKING.md).
