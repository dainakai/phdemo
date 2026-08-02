# ParticleHolography.jl real-data tutorial

[日本語版](README.ja.md)

[![Tutorial smoke test](https://github.com/dainakai/phdemo/actions/workflows/CI.yml/badge.svg)](https://github.com/dainakai/phdemo/actions/workflows/CI.yml)
[![ParticleHolography docs](https://img.shields.io/badge/ParticleHolography-v1_docs-blue)](https://dainakai.github.io/ParticleHolography.jl/stable/)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.softx.2025.102056-blue)](https://doi.org/10.1016/j.softx.2025.102056)

`phdemo` is the official real-data tutorial for [ParticleHolography.jl v1](https://github.com/dainakai/ParticleHolography.jl).
It contains everything needed to validate the supplied data, preprocess the holograms, calibrate the cameras, retrieve phase, reconstruct a volume, detect particles, and link them into trajectories.

The [ParticleHolography.jl documentation](https://dainakai.github.io/ParticleHolography.jl/stable/) explains the underlying holography and package APIs.
This repository provides the reproducible experiment-specific workflow and data.

## What this tutorial covers

- Process 100 pairs of 1024×1024 holograms on a CPU, Apple Metal GPU, or NVIDIA CUDA GPU.
- Retrieve phase from two holograms and produce a `Float32` three-dimensional intensity volume together with an `N0f8` minimum-intensity projection in one depth scan.
- Estimate stereo distortion coefficients from calibration images and save detected particle positions and diameters as JSON.
- Link particles between consecutive frames with the Labonté method and save the resulting trajectories.
- Run the same YAML-driven CLI workflow after changing only the selected execution backend.

```mermaid
flowchart LR
    A[00_img<br>paired holograms] --> B[doctor / smoke<br>validate input and environment]
    A --> C[background<br>optional background removal]
    A --> D[calibrate<br>camera calibration]
    A --> E[process<br>phase retrieval, reconstruction, detection]
    C --> E
    D --> E
    E --> F[03_particles<br>04_bin / 05_xyproj]
    F --> G[track<br>07_trajectories]
```

## Included data

`20250121/00_img` contains about 203 MiB of input data.
Each scene has C001 and C002 images.
`configs/sample.yaml` maps C002 to camera 1 and C001 to camera 2.

| Scene directories | Content | Paired frames | Used for |
|---|---|---:|---|
| `C001H001S0010` and `C002H001S0010` | Water-droplet time-series holograms | 100 | Reconstruction, detection, tracking |
| `C001H001S0008` and `C002H001S0008` | Calibration holograms | 1 | Stereo distortion correction |

The time series records water droplets settling in an acrylic chamber, captured simultaneously by two cameras in the laboratory.
The calibration scene records a 70 µm random-dot calibration plate placed at the center of the measurement volume.

The workflow never modifies `00_img`.
It writes derived data to `20250121/01_bkgrem` and the later stage directories, all of which are excluded from Git.

## Requirements

- Julia 1.10 or later
- No additional GPU package for CPU execution
- Apple silicon, macOS 14 or later, and [Metal.jl 1.10 or later](https://metal.juliagpu.org/stable/) for Metal execution
- A functional NVIDIA GPU and [CUDA.jl 6](https://cuda.juliagpu.org/stable/) for CUDA execution

Every stage has a CPU implementation, but a full 1024×1024×1024 reconstruction can take a long time on a CPU.
Run the small `smoke` workflow first, then start full-resolution processing with `process --limit 1`.

## Installation

After ParticleHolography.jl v1 is registered, clone only this tutorial and let its `Project.toml` resolve a compatible v1 release.
Normal installation does not require a ParticleHolography.jl source checkout.

```bash
git clone https://github.com/dainakai/phdemo.git
cd phdemo
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

### Testing the unreleased v1 pull request

Only use the following temporary revision override when testing this repository with [ParticleHolography.jl PR #90](https://github.com/dainakai/ParticleHolography.jl/pull/90) before v1 is registered.

```bash
julia --project=. -e 'using Pkg; Pkg.add(Pkg.PackageSpec(url="https://github.com/dainakai/ParticleHolography.jl", rev="codex/v1.0.0")); Pkg.instantiate()'
```

The local `Manifest.toml` created by this command is excluded from Git.
Do not use the override for a normal installation after v1 is released.

## First validation

Start with the CLI help, an input and memory diagnosis, and a small end-to-end run.

```bash
julia --project=. bin/phdemo.jl --help
julia --project=. bin/phdemo.jl doctor --config configs/sample.yaml --backend cpu
julia --project=. bin/phdemo.jl smoke  --config configs/sample.yaml --backend cpu
```

`doctor` checks:

- the YAML configuration and resolved dataset path;
- the selected input stage and paired frame count;
- whether the two images have the same square shape;
- whether the requested backend is available;
- whether calibration coefficients already exist; and
- the estimated main-memory or VRAM requirement for the configured volume and MinIP.

The supplied configuration reports `paired frames: 100` and `image shape: (1024, 1024)`.
If the memory check is unsafe, full-resolution plan construction stops before the large allocations are made.

`smoke` takes a centered 64×64 crop from the first pair and runs one phase-retrieval iteration, four reconstruction slices, thresholding, and dilation.
It validates the environment and processing path; it is not a scientific result.

## Recommended run order

The supplied configuration does not use background-removed inputs, so the shortest complete workflow is:

```bash
# 1. Validate the input, backend, and memory estimate
julia --project=. bin/phdemo.jl doctor --config configs/sample.yaml --backend cpu

# 2. Run the small end-to-end check
julia --project=. bin/phdemo.jl smoke --config configs/sample.yaml --backend cpu

# 3. Generate calibration coefficients
julia --project=. bin/phdemo.jl calibrate --config configs/sample.yaml --backend cpu

# 4. Process one frame first
julia --project=. bin/phdemo.jl process --config configs/sample.yaml --backend cpu --limit 1

# 5. Process all 100 frames after checking the first result
julia --project=. bin/phdemo.jl process --config configs/sample.yaml --backend cpu

# 6. Link detected particles into trajectories
julia --project=. bin/phdemo.jl track --config configs/sample.yaml
```

`calibrate` and the full-resolution `process` stage also run on CPU, although they may take a long time.
To use Metal or CUDA, change only the `--backend cpu` option in the commands above.

| Command | Main input | Main output | Backend |
|---|---|---|---|
| `doctor` | Configuration and selected input images | Terminal diagnosis | CPU / Metal / CUDA |
| `smoke` | First paired hologram | Terminal summary | CPU / Metal / CUDA |
| `background` | Every pair in `00_img` | `01_bkgrem` | CPU |
| `calibrate` | First pair in the calibration scene | `02_calibration` | CPU / Metal / CUDA |
| `process` | Selected input and calibration coefficients | `03_particles`, `04_bin`, `05_xyproj` | CPU / Metal / CUDA |
| `track` | Particle JSON files in `03_particles` | `07_trajectories` | CPU |

### Optional background removal

Background removal is optional.
The following command uses the first 20 pairs to estimate each camera background, then writes background-removed versions of all 100 pairs.

```bash
julia --project=. bin/phdemo.jl background --config configs/sample.yaml --limit 20
```

After it finishes, set `use_background_removed: true` in `configs/sample.yaml`, then run `doctor` and `smoke` again.
`calibrate` always uses its calibration pair from `00_img`; only `process` switches input according to `use_background_removed`.

### Camera calibration

`calibrate` reconstructs the calibration scene at the two camera positions and estimates 12 quadratic distortion coefficients from the PIV displacement map.

```bash
julia --project=. bin/phdemo.jl calibrate --config configs/sample.yaml --backend cpu
```

It saves `camera1_projection.png`, `camera2_projection.png`, and `coeffs.txt` under `02_calibration`.
CUDA runs the PIV calculation on the GPU, while CPU and Metal use the same CPU reference implementation.

Install Plots.jl and add `--verbose` to inspect displacement maps before and after correction.

```bash
julia --project=. -e 'using Pkg; Pkg.add("Plots")'
julia --project=. bin/phdemo.jl calibrate --config configs/sample.yaml --backend cpu --verbose
```

Verbose calibration also saves `before_BA.png`, `after_BA.png`, and `adjusted_image.png` in the calibration directory and prints the mean absolute residual.

### Phase retrieval, reconstruction, and particle detection

`process` corrects camera 2 with the saved coefficients, then performs two-plane phase retrieval, three-dimensional reconstruction, dark-particle thresholding, dilation, connected-component detection, and diameter estimation.

```bash
julia --project=. bin/phdemo.jl process --config configs/sample.yaml --backend cpu --limit 1
```

The command builds its phase-retrieval and reconstruction plans once and reuses them for every frame.
It also produces the `Float32` volume and `N0f8` MinIP together rather than scanning the reconstruction depth twice.
The full volume is about 4 GiB with the supplied configuration, so `process` uses it for particle detection without saving one volume file per frame.
It saves the MinIP and detected-particle results instead.
Use the [reconstruction API](https://dainakai.github.io/ParticleHolography.jl/stable/guides/reconstruction/) directly when the complete volume must be retained.

### Particle tracking

`track` uses the Labonté method to join particle UUIDs and coordinates between frames, then saves paths that meet the configured minimum length.

```bash
julia --project=. bin/phdemo.jl track --config configs/sample.yaml
```

When only the tracking parameters change, rerun `track` without repeating reconstruction.

## Backend selection

CPU requires no extra package.

```bash
julia --project=. bin/phdemo.jl smoke --backend cpu
```

Add the corresponding package to the phdemo environment before selecting a GPU backend.

```bash
# NVIDIA GPU
julia --project=. -e 'using Pkg; Pkg.add("CUDA")'
julia --project=. -e 'using CUDA; CUDA.functional() || error("CUDA is not functional")'
julia --project=. bin/phdemo.jl smoke --backend cuda

# Apple-silicon Mac
julia --project=. -e 'using Pkg; Pkg.add("Metal")'
julia --project=. -e 'using Metal; Metal.functional() || error("Metal is not functional")'
julia --project=. bin/phdemo.jl smoke --backend metal
```

| Backend | Arrays and FFT | Calibration PIV |
|---|---|---|
| CPU | Standard Julia arrays and [FFTW.jl](https://github.com/JuliaMath/FFTW.jl) | CPU |
| Metal | [Metal.jl](https://metal.juliagpu.org/stable/) `MtlArray` and its AbstractFFTs implementation | CPU fallback |
| CUDA | [CUDA.jl](https://cuda.juliagpu.org/stable/) `CuArray` and cuFFT | CUDA kernel |

The CLI sets ParticleHolography.jl's process-wide default backend once during startup.
Phase retrieval, reconstruction, and thresholding then use the same backend-neutral code.
Arrays and FFTs remain on the selected backend, while file I/O, Metal calibration PIV, and parts of connected-component analysis explicitly run on the CPU.

See [Choose CPU, Metal, or CUDA](https://dainakai.github.io/ParticleHolography.jl/stable/getting-started/backends/) and the [performance and memory guide](https://dainakai.github.io/ParticleHolography.jl/stable/guides/performance/) for details.

## Configuration

Copy `configs/sample.yaml` for a new experiment and pass the copy to `--config`.
A relative `dataset_root` is resolved from the YAML file's directory, not from the shell's current working directory.

All optical lengths are in µm.
Image arrays use `(row, column) = (y, x)`, while saved particle records use `[x, y, z, diameter]`.

| Key | Meaning |
|---|---|
| `dataset_root` | Dataset root containing `00_img` and generated stages |
| `scene` | Time-series scene used for reconstruction and tracking |
| `calibration_scene` | Scene used for stereo distortion correction |
| `camera1_prefix`, `camera2_prefix` | Directory prefix for each camera |
| `use_background_removed` | Feed `00_img` to `process` when `false`, or `01_bkgrem` when `true` |
| `optical.wavelength` | Illumination wavelength |
| `optical.pixel_pitch` | Physical size of one image-plane pixel |
| `optical.front_distance` | Distance from camera 1 to the near face of the reconstruction volume |
| `optical.calibration_distance` | Distance from camera 1 to the near face of the calibration volume |
| `optical.slice_spacing` | Distance between reconstruction slices |
| `optical.slices` | Number of reconstruction slices |
| `optical.phase_distance` | Propagation-distance difference between the two hologram planes |
| `processing.phase_iterations` | Number of two-plane phase-retrieval iterations |
| `processing.threshold_8bit` | Dark-particle threshold specified from 0 to 255 |
| `processing.dilations` | Number of dilations applied to the three-dimensional binary volume |
| `processing.background_frames` | Pairs used for background estimation when `--limit` is omitted |
| `calibration.*` | Calibration volume and PIV search-window settings |
| `smoke.*` | Crop width and slice count for the small validation run |
| `tracking.max_distance` | Maximum matching distance between adjacent frames |
| `tracking.dim3weight` | Distance weight for the third coordinate in Labonté matching |
| `tracking.minimum_length` | Minimum trajectory length written to the result |

The reconstruction volume begins at `front_distance` and extends another `slice_spacing × (slices - 1)` into the scene.
The loader converts `threshold_8bit` from the 0–255 scale to the 0–1 scale used by image arrays.

### Where to restart after a configuration change

| Changed setting | First stage to rerun |
|---|---|
| `background_frames` or whether background-removed images are used | `background` when needed, then `doctor` and `smoke` |
| Calibration distance, calibration slices, or PIV windows | `calibrate` |
| Wavelength, pixel pitch, reconstruction distance, slices, or phase retrieval | `doctor`, then `smoke` and `process` |
| Detection threshold or dilation count | `process` |
| Tracking distance, coordinate weight, or minimum path length | `track` |

When rerunning from `calibrate` or `process`, also rerun every downstream stage that consumes the changed results.

## Output files

```text
20250121/
├── 00_img/                         # Supplied input images
├── 01_bkgrem/                      # Optional background-removed images
├── 02_calibration/C000H001S0008/
│   ├── coeffs.txt                  # 12 quadratic distortion coefficients
│   ├── camera1_projection.png
│   └── camera2_projection.png
├── 03_particles/C000H001S0010/    # Per-frame particle JSON
├── 04_bin/C000H001S0010/          # Thresholded MinIP
├── 05_xyproj/C000H001S0010/       # N0f8 MinIP
└── 07_trajectories/C000H001S0010/
    ├── trajectory_paths.json       # Particle UUID sequence for each path
    └── all_particles.json          # Particle dictionaries from all frames
```

`process --limit N` processes only the first N pairs.
It overwrites files with the same names but does not remove extra frames left by an earlier, longer run.
Move or remove the affected generated stages before repeating a final analysis with changed conditions.

## Calling the workflow from Julia

The CLI operations are also available as Julia functions.

```julia
using PhDemo

config = load_config("configs/sample.yaml")
doctor(config; backend_name=:cpu)
smoke(config; backend_name=:cpu)

# calibrate(config; backend_name=:cpu)
# process_frames(config; backend_name=:cpu, limit=1)
# track(config)
```

Use the [ParticleHolography.jl workflow guide](https://dainakai.github.io/ParticleHolography.jl/stable/concepts/workflow/) and [API reference](https://dainakai.github.io/ParticleHolography.jl/stable/reference/) when changing the reconstruction workflow itself.

## Troubleshooting

### ParticleHolography v1 cannot be resolved

If v1 is not yet registered in General, use the temporary revision command in [Testing the unreleased v1 pull request](#testing-the-unreleased-v1-pull-request).
After release, install with `Pkg.instantiate()` without adding a development revision.

### No input images are found

`dataset_root` is relative to the YAML file.
If `use_background_removed: true`, run `background` first so that `01_bkgrem` exists.

### `process` reports missing calibration coefficients

Run `calibrate` before `process`.
The coefficients are saved to `02_calibration/<scene>/coeffs.txt`.

### Metal or CUDA cannot be selected

Add the corresponding package to the phdemo environment and check `Metal.functional()` or `CUDA.functional()`.
The [ParticleHolography.jl troubleshooting guide](https://dainakai.github.io/ParticleHolography.jl/stable/troubleshooting/) lists the complete checks.

### Reconstruction stops at the memory check

A 1024×1024×1024 `Float32` volume alone is about 4 GiB, before FFT workspaces, wavefronts, and the MinIP are included.
Reduce `optical.slices` or select a backend with more free memory.
Read the [memory-estimation guide](https://dainakai.github.io/ParticleHolography.jl/stable/guides/performance/) before disabling the diagnostic.

### `track` requires at least two frames

Tracking needs at least two particle JSON files.
Run `process --limit 2` or process more frames.

## Migration from the old scripts

The old `include("src/proc.jl")` workflow depended on execution order and CUDA-specific code, so v1 replaces it with a YAML configuration and CLI commands.

| Old operation | v1 tutorial command |
|---|---|
| Background-removal script | `phdemo.jl background` |
| Bundle adjustment | `phdemo.jl calibrate` |
| Phase retrieval, reconstruction, detection | `phdemo.jl process` |
| Particle correspondence | `phdemo.jl track` |

## Testing and development

Run the CPU input diagnosis and small end-to-end reconstruction with:

```bash
julia --project=. --startup-file=no test/runtests.jl
```

The `Tutorial smoke test` GitHub Actions workflow runs the same test.
Its `workflow_dispatch` input `particle_holography_rev` can select a ParticleHolography.jl branch, tag, or commit SHA for compatibility testing.

## Further reading

- [10-minute CPU quickstart](https://dainakai.github.io/ParticleHolography.jl/stable/getting-started/quickstart/)
- [Parameters and units](https://dainakai.github.io/ParticleHolography.jl/stable/getting-started/parameters/)
- [Inline holography theory](https://dainakai.github.io/ParticleHolography.jl/stable/whats_inline_holography/)
- [Reconstruction](https://dainakai.github.io/ParticleHolography.jl/stable/guides/reconstruction/)
- [Detection and tracking](https://dainakai.github.io/ParticleHolography.jl/stable/guides/detection-tracking/)
- [SoftX paper](https://doi.org/10.1016/j.softx.2025.102056)

## License

This repository is available under the [MIT License](LICENSE).
Please cite the SoftX paper above when using the supplied data or results in research.
