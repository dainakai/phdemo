# ParticleHolography.jl real-data tutorial

[![Tutorial smoke test](https://github.com/dainakai/phdemo/actions/workflows/CI.yml/badge.svg)](https://github.com/dainakai/phdemo/actions/workflows/CI.yml)
[![ParticleHolography docs](https://img.shields.io/badge/ParticleHolography-v1_docs-blue)](https://dainakai.github.io/ParticleHolography.jl/stable/)
[![DOI](https://img.shields.io/badge/DOI-10.1016/j.softx.2025.102056-blue)](https://dx.doi.org/10.1016/j.softx.2025.102056)

phdemo is the companion real-data workflow for ParticleHolography.jl v1. The
repository contains paired droplet holograms from two cameras. One YAML file
controls paths, optical geometry, reconstruction, detection, calibration, and
tracking; one CLI selects CPU, Apple Metal, or NVIDIA CUDA.

The old order-dependent commands such as `include("src/proc.jl")` were removed.
They hard-coded the date/scene, rebuilt FFT plans per frame, duplicated CUDA
kernels already owned by ParticleHolography.jl, and could not run on CPU/Metal.

## 1. Install and configure

After ParticleHolography.jl v1 is registered, clone only this tutorial and let
its `Project.toml` resolve a compatible v1 release:

```bash
git clone https://github.com/dainakai/phdemo.git
cd phdemo
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Cloning ParticleHolography.jl is not part of normal installation.

To test both repositories before release or develop them together, clone them
as siblings and override the registered dependency locally:

```bash
git clone https://github.com/dainakai/ParticleHolography.jl.git
git clone https://github.com/dainakai/phdemo.git
cd phdemo
julia --project=. -e 'using Pkg; Pkg.develop(path="../ParticleHolography.jl"); Pkg.instantiate()'
```

Copy `configs/sample.yaml` for a new experiment. Every optical length in the
sample is in micrometres. `front_distance` is the camera-to-near-plane distance,
not the centre of the volume. Camera arrays use `(row, column) = (y, x)`;
particle coordinates use `[x, y, z]`.

## 2. Validate before processing

```bash
julia --project=. bin/phdemo.jl doctor --config configs/sample.yaml --backend cpu
julia --project=. bin/phdemo.jl smoke  --config configs/sample.yaml --backend cpu
```

`doctor` checks configuration, camera directories, paired counts, image shape,
calibration availability, backend loading, and the estimated memory required by
the configured volume and MinIP.
`smoke` crops one pair to 64×64, runs one phase-retrieval iteration and four
reconstruction slices, thresholds, and dilates.
It is a pipeline check, not a scientific result.

The supplied repository should report 100 paired 1024×1024 frames for scene 10.

## 3. Select a backend

CPU requires no extra package:

```bash
julia --project=. bin/phdemo.jl smoke --backend cpu
```

Install the optional package in this application environment before selecting a
GPU:

```bash
julia --project=. -e 'using Pkg; Pkg.add("CUDA")'
julia --project=. bin/phdemo.jl smoke --backend cuda

# Apple-silicon Mac, macOS 14+
julia --project=. -e 'using Pkg; Pkg.add("Metal")'
julia --project=. bin/phdemo.jl smoke --backend metal
```

`select_backend` sets ParticleHolography's process-wide default.
The processing implementation is identical after that one selection; only the
backend flag changes.

## 4. Pipeline stages

### Background removal

```bash
julia --project=. bin/phdemo.jl background --config configs/sample.yaml
```

This estimates an 8-bit per-pixel mode using bounded host memory, subtracts it
while preserving mean brightness, and writes `01_bkgrem`. Set
`use_background_removed: true` afterward. `--limit N` changes the number of
frames used to estimate the background, not the scientific processing method.

### Camera calibration

```bash
julia --project=. bin/phdemo.jl calibrate --config configs/sample.yaml --backend cuda
```

This reconstructs the calibration pair, calculates the existing brute-force PIV
map, and saves 12 quadratic coefficients under `02_calibration`. CUDA accelerates
PIV; CPU and Metal use the CPU reference and can take a long time. Add
`--verbose` after installing Plots.jl to save vector-field diagnostics; the CLI
loads it automatically.

### Phase retrieval, volume reconstruction, and detection

```bash
julia --project=. bin/phdemo.jl process --config configs/sample.yaml --backend cuda
```

`PhaseRetrievalPlan` and `ReconstructionPlan` are built once and reused for all
frames.
The `Float32` reconstruction volume and `N0f8` MinIP are produced together in
one depth scan.
Outputs are:

- `03_particles/<scene>/*.json`: `[x, y, z, diameter]` dictionaries;
- `04_bin/<scene>/*.png`: thresholded minimum-intensity projections;
- `05_xyproj/<scene>/*.png`: minimum-intensity projections.

A 1024×1024×1024 `Float32` volume is about 4 GiB before FFT work buffers.
The plan performs a conservative host, CUDA VRAM, or Metal unified-memory
preflight and stops before allocation when the estimate is unsafe.
Run `doctor` and `smoke` first, then see the package's performance/memory guide.

### Tracking

```bash
julia --project=. bin/phdemo.jl track --config configs/sample.yaml
```

This applies ParticleHolography.jl's Labonté correspondence stage and writes
`trajectory_paths.json` plus `all_particles.json` under `07_trajectories`.
Scene-specific smoothing or velocity analysis can consume these explicit files
without being entangled with reconstruction.

## 5. Where to learn the science

- [10-minute CPU quickstart](https://dainakai.github.io/ParticleHolography.jl/stable/getting-started/quickstart/)
- [Parameters and units](https://dainakai.github.io/ParticleHolography.jl/stable/getting-started/parameters/)
- [Inline holography theory](https://dainakai.github.io/ParticleHolography.jl/stable/whats_inline_holography/)
- [Detection and tracking](https://dainakai.github.io/ParticleHolography.jl/stable/guides/detection-tracking/)
- [Troubleshooting](https://dainakai.github.io/ParticleHolography.jl/stable/troubleshooting/)
