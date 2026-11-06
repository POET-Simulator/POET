# POET Data & I/O Architecture Roadmap

## Milestones & Checkpoints

- [x] **Milestone 1: Inverted Hierarchy & XDMF HyperSlab**
  - Restructure `<output>.h5` to `/Species/<Name>[Time, ...]` (1D, 2D, 3D grids).
  - Decouple time tracking into `/Meta` (Iterations, Timesteps) and profiling into `/Timings`.
  - Use XDMF 3.0 HyperSlabs for direct, zero-copy ParaView slice visualization.

- [x] **Milestone 2: High-Throughput Compression (Zstandard & Blosc)**
  - Integrate `Deflate` (universal default), `Zstandard` (Zstd), and `Blosc` filters.
  - Compile-time dependency detection (`POET_HAVE_ZSTD`, `POET_HAVE_BLOSC`).
  - Dynamic CLI selection via `--compression` and `--compression-level`.

- [ ] **Milestone 3: 3D Spatial Tiling & Dynamic Cache Tuning**
  - Implement sub-volume chunking `{1, chunk_z, chunk_y, chunk_x}` (1–5 MB sweet spot).
  - Dynamically tune HDF5 chunk cache (`H5Pset_cache`) based on active species and grid dimensions.

- [ ] **Milestone 4: Multi-File Partitioning & Virtual Datasets (VDS)**
  - Split long simulation runs into time-bucketed HDF5 files for cluster and node resilience.
  - Bind chunked files together via HDF5 Virtual Datasets (VDS) into a seamless master view.

- [ ] **Milestone 5: Multi-Rate Reactive Transport Output**
  - Allow distinct output frequencies for fast mobile solutes vs. slow-reacting mineral phases.
  - Reduce total disk footprint by 60–80% for large geochemical reaction networks.
