# ECH2O-SPAC in Docker — Intel oneAPI build

This is the **Intel oneAPI** variant of the ECH2O-SPAC container. It compiles
the model with the Intel oneAPI C++ compiler (`icpx`) and Intel's OpenMP
runtime instead of g++/libgomp, which can improve performance on Intel CPUs
through Intel's optimizer and vectorizer. Everything else — how you run it,
persistence, and the assignable data directory — is identical to the standard
build.

> The g++ version lives in a separate repository (`ech2o-spac-docker`). Use this
> one when you want the Intel toolchain; the two are otherwise interchangeable
> and read the same data/config layout.

```
.
├── Dockerfile            # single-stage build on the Intel oneAPI base image
├── docker-compose.yml    # build + run, with the data dir bind-mounted
├── entrypoint.sh         # runs ech2o against your config
├── .dockerignore
├── data/                 # persistent, assignable data directory
│   ├── config.ini        #   folders point at /data/...
│   ├── Spatial/          #   input maps
│   ├── Climate/          #   climate forcing
│   └── Results/          #   output lands here
└── ech2o_spac_code/      # C++ source (compiled with icpx during the build)
```

## Prerequisites

Docker with Compose v2. The build pulls the Intel oneAPI Base Toolkit image,
so the first `docker compose build` downloads several GB and takes longer than
the g++ build. No Intel software needs to be installed on the host — it all
lives inside the image.

## Quick start

```bash
docker compose build      # compiles ech2o with icpx
docker compose up         # runs the CaseStudy simulation
```

Output appears in `data/Results/` on the host and persists there.

The shipped `config.ini` runs a 30-day demo (`Simul_end = 2592000`); set it to
`31536000` for a full year.

## Persistence & assigning the data directory

Identical to the standard build: the host folder is bind-mounted at `/data`.
Point it anywhere by editing `./data` in `docker-compose.yml` or by setting
`ECH2O_DATA` in a `.env` file (e.g. `ECH2O_DATA=/srv/ech2o/basin_run_1`, or a
Windows path like `D:\ech2o\run1`). The mounted folder must contain a
`config.ini` whose `Maps_Folder` / `Clim_Maps_Folder` / `Output_Folder` point at
`/data/...`, plus the `Spatial/` and `Climate/` inputs.

## How the Intel build works

The Eclipse-generated makefiles in `ech2o_spac_code/Release/` are retargeted at
build time (inside the Dockerfile) from `g++`/`-fopenmp` to `icpx`/`-qopenmp`.
The Intel runtime libraries and the Intel OpenMP runtime are linked
**statically** (`-static-intel -qopenmp-link=static`), so the compiled binary is
self-contained and does not need the oneAPI environment at run time. The
PCRaster CSF library is linked statically from
`ech2o_spac_code/lib/libcsf64.a`, and Armadillo/Boost.serialization come from
the image's apt packages.

Tuning is portable `-O3` — the binary runs on any x86-64 CPU. If you build and
run on the *same* machine and want the compiler to vectorize for that exact CPU,
add `-xHost` to the link/compile flags (edit the `sed` line in the `Dockerfile`);
note a `-xHost` binary may fault with "illegal instruction" on a different or
older CPU.

Threads: Intel OpenMP honors `OMP_NUM_THREADS` (set in `docker-compose.yml`). On
a dedicated server you can also pin threads with `KMP_AFFINITY`.

## Using your own data / generating a config

Same as the standard build:

```bash
docker compose run --rm ech2o -g /data/template.ini      # fresh config template
docker compose run --rm ech2o /data/my_other_config.ini  # run a specific config
```

## Verification status

The build recipe (the makefile retargeting to `icpx` and the static-link flags)
was verified by dry-running the transformed makefiles — the generated compile
and link commands are correct `icpx` invocations. A live Intel compile was not
run in the authoring sandbox because Intel's package repository was not reachable
there; the first `docker compose build` on a machine with normal internet access
performs the actual `icpx` compile. The underlying model, data wiring, and run
behavior are identical to the g++ build, which was verified end-to-end on the
CaseStudy (mass-balance error ~1e-13 %).
