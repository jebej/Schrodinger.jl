# Repository Guidelines

## Project Structure & Module Organization

`src/` contains the Julia package, organized by feature: quantum objects (`quobj/`), standard states/operators/gates/drives (`library/`), dynamics, math, control, tomography, Julia version shims (`basepatch/`), and supporting utilities (`misc/`). The entry point is `src/Schrodinger.jl`. Add regression tests in `test/` and include them from `test/runtests.jl`; follow the existing feature-based test files. `docs/src/` contains Documenter pages and `docs/make.jl` builds the documentation. `examples/` and `benchmark/` are local-only (gitignored) directories for runnable scripts, notebooks, and benchmarks.

## Build, Test, and Development Commands

- `julia --project -e "using Pkg; Pkg.instantiate()"` installs the package dependencies.
- `julia --project -e "using Schrodinger"` checks that the package loads in the active project.
- `julia --project -e "using Pkg; Pkg.test()"` runs the package test suite, matching CI's build-and-test workflow.
- `julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'` sets up the docs environment (required from a fresh checkout; `docs/make.jl` also imports `PyPlot`, which requires Python/`matplotlib`).
- `julia --project=docs docs/make.jl` builds the documentation using the docs environment.

## Coding Style & Naming Conventions

Follow the surrounding Julia code and standard Julia conventions: use four spaces for indentation, `CamelCase` for types, lowercase names (with underscores only when readability suffers) for functions and files (for example, `src/tomography/statetomo.jl`), and a `!` suffix for mutating functions (for example, `normalize!`, `scale!`, `expim!`). Keep related functionality in its existing feature directory, keep struct fields concretely typed and avoid unnecessary allocations in hot paths, and make imports explicit. No formatter or linter is configured; keep changes consistent with adjacent code.

## Testing Guidelines

Tests use Julia's standard `Test` library and are grouped with `@testset`. Name test files after the feature they cover (for example, `test/dynamics.jl`), and add new files to `test/runtests.jl`. Add test-only dependencies to `[extras]` and `[targets].test` in `Project.toml`, not `[deps]`. Cover both expected results and relevant edge cases. Run `Pkg.test()` before submitting. Target Julia 1.10 (current LTS) compatibility; note that CI currently tests `1.6`, the current stable release, and `nightly`.

## Commit & Pull Request Guidelines

Use short, imperative, lowercase subjects with optional conventional prefixes (for example, `feat:`, `fix:`, `perf:`, `docs:`) and keep each commit focused. A pull request should explain the behavior change and its motivation, link a related issue when available, and note the tests and documentation updates performed. Include screenshots only when a change affects rendered documentation or other visuals.

## Documentation and Configuration

Write docstrings for public APIs and update `docs/src/` when changing public APIs or user-facing behavior (`docs/make.jl` also configures doctests). Keep dependency changes and `[compat]` bounds updated in `Project.toml`. Do not manually edit `Manifest.toml`, and do not commit it (it is gitignored). Do not commit generated documentation build output.
