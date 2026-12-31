# Project Context & Guidelines (Julia)

## Environment & Execution
- This package targets **Julia 1.12** and later and uses a Pkg workspace (`[workspace] projects = ["test"]` in `Project.toml`).
- Activate `--project=.` when running package code from the shell, and **`--project=test`** when running tests or benchmarks (`Test`, `Aqua`, and `BenchmarkTools` live in `test/Project.toml`, not the root `Project.toml`).
- **Never run `Pkg.test()`** for iterative development—it spawns a fresh process and pays full precompilation overhead. Instead, run the full suite with `julia --project=test test/runtests.jl`, or run individual test files in a persistent/Revise-enabled `--project=test` session. 
- **Do not add or modify dependencies** in `Project.toml` or `test/Project.toml`, and **do not modify `Manifest.toml` directly**, without explicit approval. Prefer existing dependencies and `Base` / `LinearAlgebra` stdlibs.

## Codebase Overview

## Code Style & Architecture
- Follow the [BlueStyle](https://github.com/JuliaDiff/BlueStyle) convention (4-space indentation, `snake_case` functions/variables, `CamelCase` types/modules, `SCREAMING_SNAKE_CASE` constants) for new code, but **preserve existing exported names and signatures** unless explicitly asked to change the API.
- Keep functions small, pure, and composable; prefer multiple dispatch over large `if/else` chains or type-checking branches.
- Add concise docstrings (using `"""`) for all exported functions and public structs, including units, coordinate frames, and input/output types where applicable.
- Keep experimental scripts out of `src/`.

## Performance & Numerical Discipline
- **Type stability:** Write functions that are type-stable (avoid abstractly typed struct fields, untyped globals, or containers like `Vector{Any}`). Verify hot paths with `@code_warntype` when relevant.
- **Allocations:** Avoid unnecessary allocations inside tight loops or ODE right-hand sides. Use in-place mutating variants (`f!`) for large arrays, and prefer `StaticArrays` (`SVector`/`SMatrix`) or tuples for small fixed-size state vectors (e.g., 3D position/velocity). 
- **Automatic Differentiation (`ForwardDiff.jl`):** Desired for new feature development—do not overly constrain new function signatures to `Float64` (e.g., use `Real` or leave numeric types parameterized) so `Dual` numbers propagate cleanly. Avoid allocating `zeros(Float64, ...)` when you mean `zeros(T, ...)` or `similar(...)`.
- **Angles & Numerics:** Use `rem2pi` / `mod2pi` for angle wrapping and standard library routines (`sincos`, `muladd`, `hypot`) rather than manual equivalents where precision matters.

## Verification & Testing
- Every bug fix or new feature must include corresponding unit tests under `test/` using `Test`.
- When modifying numerical algorithms or legacy translations, include regression tests comparing against known analytical solutions or reference outputs with explicit tolerances (`isapprox` / `≈` with justified `atol`/`rtol`).
- Before finishing, report which test files were actually run and whether any checks were skipped.

## Agent Behavior
- Ask before staging, committing, or pushing git changes.
- Keep edits minimal and scoped to the request—do not opportunistically refactor unrelated modules.
- If a test or precompilation fails 3 times consecutively on the same root cause, stop, summarize the error, and ask for direction rather than guessing.

## Conventions
- Absolute time variables should include the time scale (`TT`, `UTC`, `TDB`, etc.) in the variable name for converted or scalar JD values in functions where ambiguity exists (for example, when multiple JD values in different time scales are present). Simple duration variables do not need a time scale.
- The SOFA JulianDate convention holds the JD value in two parts to preserve time resolution. In most cases, before modifications, the first value `epoch[1]` is the whole day part and `epoch[2]` is the fractional day part. Where possible, preserve the two-part SOFA JulianDate arithmetic rather than collapsing `epoch[1] + epoch[2]` into a single value before differencing/offsetting.
- Unless explicitly stated otherwise, coordinate frame rotations are passive.
- Propagation using this package will be done in the J2000 frame, with propagators rotating initial states into J2000 for propagation then rotating the output into the desired output frame.
  - The SOFA IAU-76/FK-5 rotation chain `P * N * R * W` maps ITRF to J2000 (and `W' * R' * N' * P'` maps J2000 to ITRF).

## Safety
- Never modify `src/` when prompted to analyze or plan.
