# Breaking Changes

Breaking changes in CTDirect releases, and how to migrate. Tracked from the 1.0.12
baseline onward; see [CHANGELOG.md](CHANGELOG.md) for the full record.

## Non-breaking note (Unreleased)

- ExaModels 0.15 is allowed alongside 0.12, and DocStringExtensions 0.10 alongside 0.9. **No breaking change**; no migration required.

## Non-breaking note (2.1.0)

- **Display of `DOCP`, `DOCPCache` and `ExaBuildCache`**: they now print a short tree
  (`text/plain`) or one line instead of Julia's default display of every field. Code that
  parsed the old output is affected; the types and their fields are unchanged. **No breaking
  change**; no migration required.

## Non-breaking note (2.0.0)

- **From `1.0.12`**: this version carries the breaking changes of `1.1.0-beta` (the
  discretization API follows the CTSolvers dispatch contract) and `1.1.1-beta` (1-D state,
  control and variable reach user functions as scalars). Their migration blocks are the entries
  below; nothing else in this release is breaking.

- **Documentation and CI only**: the `Release` caller and the pins of ct-conventions and ct-agents. **No breaking change**; no migration required.
- **Near-breaking, maximisation problems**: with CTSolvers `0.7` (the new compat bound), the
  multipliers follow the convention of the equivalent minimisation: `min f` and `max -f` give
  the same costate and duals. For a `max` problem, the costate and the duals of the path and
  boundary constraints are the **opposite** of what the previous releases returned; a `min`
  problem is unchanged. Measured on one problem, written as `min ∫u²` and as `max -∫u²`, with
  `:adnlp` and Ipopt, CTSolvers 0.5.8 against 0.7.0:

  ```julia
  # Before (CTSolvers 0.5): the max problem gave the opposite of the min problem
  costate(sol_max)(t) == -costate(sol_min)(t)
  CTModels.path_constraints_dual(sol_max)(t) == -CTModels.path_constraints_dual(sol_min)(t)

  # After (CTSolvers 0.7): the same
  costate(sol_max)(t) == costate(sol_min)(t)
  CTModels.path_constraints_dual(sol_max)(t) == CTModels.path_constraints_dual(sol_min)(t)
  ```

  Code that reads these values for a `max` problem, and compensated for the old sign, drops
  the compensation. The change comes from CTSolvers, where it is documented; CTDirect passes
  the multipliers on unchanged. The duals of the boxes were not measured (the box was not
  active in the problem).
- **Near-breaking, `:exa` only**: `dual(sol, ocp, :label)` for a path or boundary constraint
  throws a `PreconditionError` instead of returning `0`. The `:exa` modeler does not return
  these multipliers yet ([CTParser.jl#414](https://github.com/control-toolbox/CTParser.jl/issues/414)),
  and the `0` was never computed. Code that needs them solves with the `:adnlp` modeler, or
  tests first:

  ```julia
  # Before: a 0 with :exa
  d = dual(sol, ocp, :c)

  # After
  CTModels.Solutions.has_dual(sol, ocp, :c) && (d = dual(sol, ocp, :c))
  ```

  With `:adnlp`, nothing changes ([#672](https://github.com/control-toolbox/CTDirect.jl/issues/672)).

## [1.1.6-beta] - 2026-08-30

No breaking changes in this release. Docstring-only fix — see
[#631](https://github.com/control-toolbox/CTDirect.jl/issues/631) and
[CHANGELOG.md](CHANGELOG.md).

## [1.1.5-beta] - 2026-08-30

No breaking changes in this release.

## Non-breaking note (1.1.5-beta)

- **Dependency compatibility widened**: CTBase `0.29` / `0.30` and CTModels `0.18` / `0.19` are
  now accepted ([#629](https://github.com/control-toolbox/CTDirect.jl/issues/629)). CTParser remains
  in the `0.9` compatibility range and was verified with `0.9.4-beta`.
- No CTDirect source or public API changes are included in this release.

## [1.1.3-beta] - 2026-08-28

No breaking changes in this release.

## Non-breaking note (1.1.3-beta)

- **Error types in `src/` changed to `CTBase.Exceptions` subtypes**
  ([#627](https://github.com/control-toolbox/CTDirect.jl/issues/627)). Six error sites
  that threw `Base.ArgumentError` or a bare `error(...)` (`ErrorException`) now throw
  `CTBase.Exceptions.IncorrectArgument` (bad `time_grid`, unknown scheme, unknown getter
  value) or `CTBase.Exceptions.NotImplemented` (the `DOCP_*_pattern` stubs). **No
  breaking change**: these throws fire only on invalid input, so no working code can
  depend on them, and the messages are unchanged in intent. Code that catches
  `ArgumentError` / `ErrorException` on these paths should catch
  `CTBase.Exceptions.CTException` (or the specific subtype) instead.

## [1.1.2-beta] - 2026-08-27

No breaking changes in this release.

## Non-breaking note (1.1.2-beta)

- **The `:variable` discretization scheme is removed.** It was advertised in the
  `:scheme` option description (and therefore in `describe(:collocation)`) and had a live
  dispatch branch, but its implementation was never compiled — every
  `solve(...; scheme=:variable)` raised `UndefVarError(:VariableStepODE, …, CTDirect)`.
  **No breaking change**: no working code can have depended on it. `scheme=:variable` now
  raises the standard `"Unknown discretization method"` error. The `src/ode/variable.jl`
  WIP file and its commented `#include` are kept for a future variable-step
  implementation.

## [1.1.1-beta] - 2026-08-26

### 1-D state / control / variable are scalars at the user-function boundary

CTDirect coerces every quantity crossing into a user OCP function (dynamics, Lagrange
cost, Mayer cost, path and boundary constraints) to its declared shape, for all seven
discretization schemes. A state, control or optimisation variable of dimension 1 is now
passed as a `Number` rather than a length-1 `Vector`, driven by the declared dimension
and not the runtime type. This matches the "1-D is a scalar" convention already used by
CTModels and CTFlows. The in-place derivative buffer given to the dynamics stays a
length-1 vector.

**Who is affected**: OCP function definitions that branch on `x isa AbstractVector` for a
1-D quantity, call vector-only methods on it, or otherwise assume it is always a
container. Definitions that only index with `[1]`, iterate, or take `length` are
unaffected — `x[1] == x`, `length(x) == 1` and `only(x) == x` all hold for a scalar.

**Migration**:

```julia
# Before — 1-D state is a length-1 vector
function dynamics!(dx, t, x, u, v)
    dx[1] = x[1] * u[1]
end

# After — 1-D state and control are scalars; dx stays a vector
function dynamics!(dx, t, x, u, v)
    dx[1] = x * u
end
```

```julia
# Before
val = x isa AbstractVector ? x[1] : x

# After
val = only(x)                       # normalises scalar and length-1 vector alike
```

## Non-breaking note (1.1.1-beta)

- **Dependency floors raised**: `CTBase 0.29`, `CTModels 0.18`, `CTSolvers 0.5`,
  `CTParser 0.9` (resolves `0.9.0-beta` from the ct-registry), `ExaModels 0.12`. **No
  breaking change**: no CTDirect source change was required, and CTParser 0.9's own
  breaking changes do not reach CTDirect — it never calls the ExaModels builder API
  directly (the closure comes from `CTModels.get_build_examodel`) and no test catches a
  string error from CTParser. Callers pinning older bounds must move them up.

## [1.1.0-beta] - 2026-07-28

### The discretization API follows the CTSolvers dispatch contract

`AbstractDiscretizer` moved to CTSolvers. CTDirect's local abstract type and its
`discretize` wrappers were removed, and the `(discretizer)(ocp)` closure-factory pattern
was replaced by named methods — `CTSolvers.discretize`, `CTSolvers.build_model`,
`CTSolvers.build_solution` — dispatching on `(DiscretizedModel{<:Discretizer}, modeler)`.
`Strategies`, `Options`, `Core` and `Exceptions` are imported from CTBase.

**Who is affected**: code that calls `CTDirect.discretize` or builds an NLP through the
`docp.*_model_builder` fields — i.e. CTSolvers, OptimalControl.jl and any custom
discretizer. `@def` problem definitions are unaffected.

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

### `DOCPCache` is immutable; `build_solution` consumes a `BuiltModel`

`DOCPCache` now holds only the DOCP. The ExaModels getter rides an `ExaBuildCache`
carried by the `CTSolvers.BuiltModel` returned by `build_model` (`NoCache` for the ADNLP
and direct-shooting paths); the shared `DiscretizedModel` cache is no longer mutated
between `build_model` and `build_solution`.

**Who is affected**: code constructing `DOCPCache` directly or reading the getter off the
discretized-model cache.

**Migration**:

```julia
# Before — getter mutated into the shared cache
built = build_model(dm, modeler)
getter = dm.cache.exa_getter

# After — getter travels with the BuiltModel
built  = CTSolvers.build_model(dm, modeler)
getter = built.cache.exa_getter        # ExaBuildCache; NoCache for ADNLP
```

### Concrete discretizers must define `Strategies.parameter`

The CTBase 0.28 parameter contract requires every discretizer type to answer
`Strategies.parameter`. CTDirect adds it for `Collocation` and `DirectShooting`.

**Who is affected**: packages defining their own `<: CTSolvers.AbstractDiscretizer`.

**Migration**:

```julia
# Add for each custom discretizer type
CTBase.Strategies.parameter(::Type{<:MyDiscretizer}) = nothing
```

## [1.0.12] - 2026-05-08 — baseline

Reference version. Breaking changes are tracked from here onward; use `git log` for
earlier history.
