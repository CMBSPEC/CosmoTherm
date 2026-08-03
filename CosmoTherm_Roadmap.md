# CosmoTherm Project Roadmap

Prepared by Sara Evangelista, University of Manchester — July 2026

## Where things stand

CosmoTherm is a C++ code for cosmological thermalization / CMB spectral distortion calculations, originated by Jens Chluba (CITA, 2011; developed further during his PhD at MPA) and extended significantly during 2017–2023 by the ERC CMBSPEC team (Boris Bolliet, Jiten Dhandha, Bryce Cyr, Thomas Kite, Andrea Ravenni, Abir Sarkar). It's organised into physics modules — `Thermalization_Module`, `Anisotropy_Module`, `Atomic_Source_Module`, `frequency_hierarchy_module`, `CosmoTherm_Plugins`, and a shared `Tools/` library (GSL-based integration, ODE/PDE solvers, hydrogenic atom physics, Recfast++, CSpack Compton kernels, line profiles, etc.). The build is Makefile-based (`Makefile` → `Makefile.in`), with GSL, Boost, OpenMP, and optionally Grace (xmgrace) as dependencies.

Three things relevant to this project already exist in the repo and should be built on rather than redone:

1. **A Doxygen setup** (`Documentation/`, with a `Doxyfile`) — generated but sparse; only a handful of classes/structs (e.g. `Cosmos::parameters`) have real docstrings, most of the codebase has none. Its stale `Documentation/html` and `Documentation/latex` output will be retired once the new docs site (below) replaces it.
2. **A Python interface** (`python/CT_python_bindings*.cpp/h`) — pybind11 bindings written by Jiten Dhandha (2022) exposing parameter reading, `solve_thermalization_problem`, and solution saving. It's a real starting point, not a blank slate.
3. **A CMake/scikit-build-core packaging layer** (`pyproject.toml`, `CMakeLists.txt`) — started by you in February 2026. It builds `_core` via pybind11 and links against pre-built `libCosmoTherm.a` / `libCSpack.a`. It currently hard-codes `/opt/homebrew/bin/g++-15` and Homebrew library paths, so it works on your Mac but not elsewhere yet — this is the main blocker for "easy install on any architecture."

Given all four goals, and your call to sequence documentation first, the plan below treats architecture understanding as the shared foundation everything else depends on, then layers developer docs, user docs, packaging, and optimization on top.

## Phase 0 — Architecture audit (shared foundation, ~2–3 weeks)

Before writing developer docs or touching the build system, produce one artifact: a module dependency map. For each of the ~10 top-level modules, capture what it owns (state/classes), what it computes, what it depends on, and who last worked on it (git blame / commit history is your best source given the thin comments). This map is the direct input to Phase 1's architecture docs and tells you which modules are safe to touch first for Phases 3–4.

Practical approach: go module by module (start with `Tools/` since everything depends on it, then `Thermalization_Module` as the physics core, then the plugin-style directories). The *existing* Doxygen setup's call/caller graphs (if `HAVE_DOT` is enabled) can bootstrap this rather than tracing includes by hand — a one-off use of the current output before it's retired, not a reason to keep it running long-term.

Deliverable: `Documentation/ARCHITECTURE.md` (or similar) — one diagram plus one paragraph per module. Keep it short; this is a map, not a manual.

## Phase 1 — Developer documentation (~4–6 weeks, overlaps Phase 0's tail)

- Write real in-source comments (Doxygen comment syntax, `/** ... */`) for the classes/functions identified as load-bearing in the Phase 0 map — prioritise by what a new contributor would touch first (PDE solver setup, `Cosmos` parameters, the plugin registration pattern in `CosmoTherm_Plugins`) rather than trying to comment all ~155 headers uniformly. Note this is just comment *syntax* in the C++ source, not a separate Doxygen site — see below.
- Write a short "contributor's guide": how the plugin/module pattern works, coding conventions actually in use (there don't appear to be documented ones), how to add a new heating/source term, how to add a new `Solve_PDE_Plugins` or `define_PDE_Plugins` file, and how the build wires new `.cpp` files in.
- Document the numerical methods where they aren't obvious from code alone (PDE stepping scheme, Compton kernel treatment in CSpack) — this is likely to need direct input from Jens/CMBSPEC alumni rather than being derivable from the code.
- Set up the documentation site (see **Documentation tooling** below) and wire the C++ reference generation into it.

## Phase 2 — User documentation (~3–4 weeks, can start once Phase 0 map exists)

- Getting-started guide: install → compile → run `parameters.ini` → interpret output (currently only the README's brief run instructions exist).
- Full parameter file reference: `runfiles/*.ini` shows several worked configurations (Greens function, FH, dark-matter injection scenarios) but no systematic reference of what every key does.
- 3–5 worked tutorials tied to physics use cases (standard μ/y distortion run, dark matter decay heating, cosmic strings, PCA-based recombination) using the existing runfiles as starting points.
- Once the Python interface (Phase 4) is usable, a parallel Python quickstart — the existing `python/cosmotherm - documentation.ipynb` notebook looks like a useful seed for this.

### Documentation tooling (decided)

**Sphinx** is the one and only user-facing documentation system — narrative pages (getting started, tutorials, architecture) written in MyST Markdown, plus Python API reference auto-generated via `autodoc`/`napoleon` from docstrings. There is no separate Doxygen site: C++ reference pages are auto-generated via `breathe`, which reads Doxygen's XML output behind the scenes and renders it as ordinary pages inside the same Sphinx site. Doxygen survives only as an invisible build step (source comments in → XML → breathe → Sphinx page out); nobody browses a Doxygen HTML tree directly, and the current `Documentation/html`/`Documentation/latex` output is retired. One theme (`furo` or `pydata-sphinx-theme`), one site, one build command, one URL to send people to.

We considered Mintlify (polished out of the box, MDX-based, built-in AI search) and a plain "Doxygen + Sphinx, linked but separate" split (i.e. two sites people bounce between). Both were rejected for the same reason: neither ends up as a single auto-generated site covering both C++ and Python, which reintroduces the doc-rot problem this project exists to fix — reference pages would need hand-updating every time a signature changes, out of sync with the code within a semester.

### Skills to help the team write documentation (build early, once a skeleton exists)

The goal here is different from "skills that use CosmoTherm" — these are skills that make it easy for collaborators, most of whom aren't technical writers, to contribute documentation pages themselves, in a consistent format, without learning Sphinx/MyST/docstring conventions from scratch. Build these as soon as a minimal skeleton exists — a style guide plus one or two example pages establishing house conventions, right at the start of Phase 1 — not after the docs are finished. The point is to let the wider CMBSPEC/CosmoTherm group write alongside you rather than this being a one-person job.

- **Doc-drafting skill**: takes a contributor's rough notes, a module they know well, or a plain explanation of what a function/class does, and turns it into a properly structured Sphinx page or docstring — correct MyST formatting, correct docstring syntax so `autodoc`/`breathe` pick it up automatically, terminology and notation consistent with the rest of the site, cross-links to related pages. This is the main lever for getting non-writers to contribute usable docs.
- **Coverage-gap skill**: scans the docs source and code and reports which modules/classes/functions still have no page or docstring, so someone dropping in for an afternoon knows exactly what's missing without you assigning it by hand.
- **Style-consistency skill**: reviews a drafted page against the house style (notation, terminology, tone) before it's merged, so quality doesn't drift as more people contribute pages independently.

All three only need the style guide and a couple of example pages to work from — worth having those in place before inviting the wider team to start writing.

## Phase 3 — Cross-platform build & easy install, Linux + macOS (~4–6 weeks)

This is the most concrete, scoped piece of work, since your CMake/scikit-build-core layer already does the hard design work — it needs generalising, not rebuilding. Scope is Linux + macOS for now; native Windows support is deferred to a later decision (see open questions).

- Remove the hard-coded compiler path and Homebrew hints in `CMakeLists.txt`; let CMake discover the compiler and use `find_package`/`pkg-config` for GSL, OpenMP, and Boost so it resolves correctly across Linux distros too, not just your Mac.
- Decide whether the C++ static libs (`libCosmoTherm.a`, `libCSpack.a`) get built by CMake directly (recommended long-term — one build system instead of two) or the Makefile keeps building them as a pre-step CMake shells out to. Right now scikit-build-core assumes they're already built, which breaks a clean `pip install`.
- Make Grace/xmgrace genuinely optional (README already lists it as optional, but `CMakeLists.txt` currently `FATAL_ERROR`s if it's missing).
- Test and fix builds across Linux distros in addition to macOS; wire up CI (GitHub/Bitbucket Actions) building a matrix of OS × Python version, using `cibuildwheel` (already referenced, commented-out, in `pyproject.toml`) to produce wheels.
- End state: `pip install cosmotherm` works from a clean checkout with `git clone --recurse-submodules` on Linux or macOS, no manual Makefile step, no hard-coded paths.

## Phase 4 — Python interface, completed (~4–6 weeks, depends on Phase 3's build fixes landing)

- Audit what the existing bindings expose vs. what the C++ code can do; the current surface (`read_parameter_file`, `solve_thermalization_problem`, `save_solution`) covers a solve-and-save workflow but likely doesn't touch anisotropy/frequency-hierarchy runmodes or intermediate access to solver state.
- Fill binding gaps for the workflows identified as important in Phase 0/2.
- Add a thin, pythonic layer on top of the raw pybind11 module (sensible defaults, numpy-friendly output, matplotlib helpers — `python/plotting_functions.py` already exists and can move into the package).
- Write tests (there's no `tests/` yet despite pytest scaffolding being commented out in `pyproject.toml`) covering at least the example runfiles' outputs against known-good results, so future optimization work (Phase 5) has a regression harness.
- Publish the Python API reference via Sphinx `autodoc`/`napoleon`, in the same site as the Phase 2 user docs.

## Phase 5 — Optimization (ongoing, start after Phase 4's test harness exists)

Don't optimize before there's a test/regression suite (Phase 4) to confirm behaviour is unchanged — this is the standard reason to sequence it last.

- Profile a representative run (e.g. the default `parameters.ini`, ~30s) to find real hotspots rather than guessing; `gprof`/`perf`/`valgrind --tool=callgrind` are reasonable first passes on a Makefile build.
- Likely candidates given the module map: PDE/ODE solver stepping (`Tools/ODE_PDE_Solver/`), Compton kernel evaluation (`Tools/CSpack/`), and anything in tight loops inside `Thermalization_Module`.
- OpenMP is already a dependency — check whether it's actually parallelizing the hot loops or was added for one specific piece.
- Track before/after timings per change against the Phase 4 regression suite, and log optimizations in the developer docs (Phase 1) so future contributors understand why code looks the way it does.

## Suggested order and rough timeline

Architecture audit (Phase 0) first since everything else reads from it. Developer docs (Phase 1) and user docs (Phase 2) can run in parallel once the map exists. Cross-platform build (Phase 3) can start in parallel with the docs work — it doesn't depend on documentation, only on the map to know what's safe to restructure. Python interface completion (Phase 4) should follow Phase 3 so it inherits a working cross-platform build. Optimization (Phase 5) comes last, gated on Phase 4's tests. All told, roughly 5–6 months for a first complete pass if this is a small team working part-time alongside other commitments; less if you can dedicate more people to running phases in parallel.

## Open questions for you / Jens / the wider group

- Who else is actively available to work on this, and on which pieces — this affects how much can run in parallel.
- Whether/when native Windows support is actually required, versus WSL being good enough — deferred for now, revisit after Phase 3.
- Whether the long-term plan is to keep the Makefile as the C++-only build path (for existing users who don't want Python) alongside CMake, or to retire it in favour of CMake everywhere.
- Whether collaborators are likely to actually use Claude Code/Cowork day-to-day — the planned Skills only help the ones who do, so it's worth a quick check before investing time building them.
