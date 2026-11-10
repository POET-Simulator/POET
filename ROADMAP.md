# POET Data & I/O Architecture Roadmap

This document outlines the strategic roadmap for simulation data storage, I/O performance, chunking, compression, and high-performance visualization in the POET reactive transport simulator.

---

## Overview & Architecture Goals

As geochemical simulations scale to 3D spatial domains, hundreds of chemical species, and fine temporal resolutions, simulation outputs transition from moderate megabyte files to hundreds of gigabytes or terabytes. The I/O subsystem must ensure:
1. **Constant metadata complexity** regardless of the number of simulated iterations.
2. **High-throughput I/O & compact footprint** using modern bit-shuffle and stream compression algorithms.
3. **Seamless visualization** with standard tools (ParaView / VisIt) via XDMF 3.0.
4. **Crash resilience & cluster scaling** through multi-file time bucketing and Virtual Datasets (VDS).

---

## Milestones

### Milestone 1: Inverted Hierarchy & XDMF HyperSlab (Current)
- **Extensible Species Datasets**: Restructure `<output>.h5` from per-iteration groups (`/iteration_<k>/<species>`) to top-level datasets under `/Species/<species_name>`.
- **Temporal Leading Dimension**:
  - 1D Grid: `[Time, cells]`
  - 2D Grid: `[Time, rows, cols]`
  - 3D Grid: `[Time, depth, rows, cols]`
  - Initial dimensions: `{0, ...spatial_dims}`, max dimensions: `{UNLIMITED, ...spatial_dims}`.
  - Chunking along the time axis: `{1, ...spatial_dims}`.
- **Decoupled Metadata**:
  - `/Meta/Iterations`: 1D extensible tracking of iteration numbers.
  - `/Meta/Timesteps`: 1D extensible tracking of cumulative simulation times.
  - `/Timings/`: Dedicated group for wall-clock profiling metrics and performance monitoring.
- **XDMF 3.0 HyperSlabs**: Direct slice selection in `<output>.xdmf` without intermediate data extraction.
- **Verification Tooling**: Updated `util/compare_h5_r.jl` for bit-exact verification against analytical and R-based baselines.

---

### Milestone 2: Modern High-Throughput Compression (Zstandard & Blosc)
- **High-Speed Filters**:
  - Integrate `Zstandard` (Zstd, levels 1–3) and `Blosc` (Blosc-Zstd / Blosc-LZ4) via HDF5 dynamic filter plugins (`HDF5_PLUGIN_PATH`).
  - Achieve 5–10× faster compression/decompression throughput compared to traditional Deflate (Gzip) with equivalent or superior compression ratios.
- **Scientific Floating-Point Compression (Optional)**:
  - Add support for lossy floating-point compression algorithms (ZFP / SZ3) with user-configurable error bounds (e.g. relative error $\le 10^{-6}$).
  - Enable 10–20× reduction in disk footprint for massive 3D production runs where machine-precision noise is negligible.

---

### Milestone 3: 3D Spatial Tiling & Dynamic Cache Tuning
- **Spatial Sub-Volume Tiling**:
  - For large 3D domains ($N_z \times N_y \times N_x$), full-slice chunks exceed the optimal 1–10 MB HDF5 chunk sweet spot.
  - Implement spatial chunk tiling `{1, chunk_z, chunk_y, chunk_x}` (e.g., $32 \times 64 \times 64$ sub-blocks).
  - Accelerates ParaView slice extraction and arbitrary spatial clipping by only loading intersecting chunks from disk.
- **Dynamic Chunk Cache Sizing**:
  - Automatically configure the HDF5 chunk cache (`H5Pset_cache`) based on active species count and spatial dimensions to prevent cache thrashing during simulation writes.

---

### Milestone 4: Multi-File Partitioning & Virtual Datasets (VDS)
- **Time-Bucketed Output Files**:
  - Split long simulation runs into discrete time-bucket files (e.g., `output_part000.h5`, `output_part001.h5` every $N$ snapshots).
  - Eliminates single-point-of-failure risks (job walltime kill, node failure) and minimizes file locking on distributed filesystems (Lustre / GPFS).
- **HDF5 Virtual Datasets (VDS)**:
  - Generate a lightweight master file (`output.h5`) mapping the virtual dataset `/Species/<spec>` directly to underlying chunk slices across parts.
  - Tools and scripts see a single unified 4D dataset without data duplication.
- **Parallel MPI-IO Output**:
  - Direct independent/collective MPI-IO writes for domain-decomposed simulations.

---

### Milestone 5: Multi-Rate Reactive Transport Output
- **Differentiated Temporal Frequencies**:
  - Allow user configuration of species-specific output intervals:
    - *High-frequency*: Fast aqueous solutes, mobile tracers, pH, redox potential.
    - *Low-frequency*: Slowly precipitating minerals (e.g. Calcite, Barite, Quartz) and static porosity fields.
  - Reduces total I/O volume and disk usage by 60–80% for complex geochemical networks.

