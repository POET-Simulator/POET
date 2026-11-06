# POET HDF5 & XDMF Specification

This document defines the formal data structures for HDF5-based input, output, checkpointing, and ParaView visualization (XDMF) in POET, replacing legacy `.rds` and `.qs2` formats.

---

## 1. Simulation Input File (`<init>.h5`)

The input file conforms to the structure defined in `struct_init.org`, extended by `/Simulation` runtime parameters.

### 1.1 `/Grid`
* `/Grid/MemoryOrder` (`uint8_t` or `int`): Grid memory order (`0` = column-major / ZYX, `1` = row-major / XYZ).
* `/Grid/Dimensionality` (`uint8_t`): Dimensionality of the simulation grid (`1`, `2`, or `3`).
* `/Grid/Cells` (`uint32_t[Dimensionality]`): Number of cells per axis (e.g., `[rows, cols]`).
* `/Grid/Size` (`double[Dimensionality]`): Physical size of grid cells in meters (e.g., `[dy, dx]`).
* `/Grid/ConstantCells` (`uint32_t[]`): Indices of grid cells with constant concentration.
* `/Grid/Porosity/Length` (`uint32_t`): `1` for homogeneous porosity, or `prod(Grid/Cells)` for heterogeneous porosity.
* `/Grid/Porosity/Data` (`double[Porosity/Length]`): Porosity values per cell or scalar.

### 1.2 `/PhreeqcMatrix`
* `/PhreeqcMatrix/Names` (`string[]`): Vector of solute and mineral component names.
* `/PhreeqcMatrix/Data` (`double[num_species, num_pqc_ids]`): Matrix of geochemical states.

### 1.3 `/InitialConditions`
* `/InitialConditions/Names` (`string[]`): Column names matching species in PhreeqcMatrix.
* `/InitialConditions/Data` (`double[num_species, num_cells]` or 2D dataset): Initial concentration fields for each cell.

### 1.4 `/Diffusion`
* `/Diffusion/Names` (`string[]`): Transported solute names.
* `/Diffusion/Boundaries/{N,W,S,E,T,B}` (`int[N, 3]`): Boundary condition matrices:
  - Column 0: Boundary cell index
  - Column 1: Boundary condition type (`0` = constant / Dirichlet, etc.)
  - Column 2: Associated Phreeqc ID
* `/Diffusion/InnerBoundaries`: Placeholder / dataset for inner boundaries.
* `/Diffusion/Alpha/x` (`double[1]` or `double[num_cells]`): Diffusion coefficient in X direction.
* `/Diffusion/Alpha/y` (`double[1]` or `double[num_cells]`): Diffusion coefficient in Y direction.
* `/Diffusion/Alpha/z` (`double[1]` or `double[num_cells]`): Diffusion coefficient in Z direction (for 3D).

### 1.5 `/Chemistry`
* `/Chemistry/Database` (`string`): PHREEQC database content or file path.
* `/Chemistry/Input` (`string`): PHREEQC script definitions.
* `/Chemistry/PhreeqcIDs` (`int[]`): List of unique Phreeqc solution IDs present in grid.
* `/Chemistry/Options/H0O0` (`bool`): Output H(0) and O(0).
* `/Chemistry/Options/WithRedox` (`bool`): Enable redox calculations.

### 1.6 `/Simulation` (Runtime Parameters)
* `/Simulation/Timesteps` (`double[]`): Array of time step sizes $\Delta t$ in seconds.
* `/Simulation/WorkPackageSize` (`uint32_t`, optional): Chemical work package size for MPI workers.
* `/Simulation/OutputInterval` (`uint32_t`, optional): Iteration frequency for saving snapshots (default: end of simulation).

---

## 2. Simulation Output File (`<output>.h5` & `<output>.xdmf`)

POET outputs compressed, chunked datasets organized by chemical species with an extensible temporal dimension, referenced by ParaView-compatible XDMF 3.0 metadata using HyperSlabs.

### 2.1 HDF5 Structure (`<output>.h5`)
Iterations written are controlled by `store_result` in the runtime script (or `--snapshot-interval`):
- `store_result = TRUE`: initial state and all iterations ($1 \dots N$).
- `store_result = c(...)`: selected iterations (including `0` if present).
- `store_result = FALSE` (default): final iteration ($N$) only.

The HDF5 file uses an inverted hierarchy where species are top-level datasets and time is the leading extensible dimension:

* Group: `/Species`
  - Dataset: `/<species_name>`:
    - **1D Grid**: `double[Time, cells]` (Chunking: `{1, cells}`)
    - **2D Grid**: `double[Time, rows, cols]` (Chunking: `{1, rows, cols}`)
    - **3D Grid**: `double[Time, depth, rows, cols]` (Chunking: `{1, depth, rows, cols}`)
    - Dimension sizes: initial `{0, ...}`, max `{UNLIMITED, ...}`
    - Chunked and compressed according to `--compression` and `--compression-level` (default: `Deflate`, level 3, `Shuffle`).
    - Contains concentrations for transport and chemical species.

* Group: `/Meta`
  - Dataset: `/Meta/Iterations` (`uint32_t[Time]`): List of exported iteration numbers ($0 \dots N$).
  - Dataset: `/Meta/Timesteps` (`double[Time]`): Cumulative simulation times corresponding to exported iterations.

* Group: `/Timings` (Profiling & Metadata)
  - Dataset: `/Timings/TotalSimTime` (`double`)
  - Dataset: `/Timings/ChemistryTime` (`double`)
  - Dataset: `/Timings/DiffusionTime` (`double`)
  - Dataset: `/Timings/Iterations` (`uint32_t[]`): List of all exported iteration numbers.
  - Dataset: `/Timings/SimTimes` (`double[]`): Cumulative simulation times corresponding to `/Timings/Iterations`.

### 2.2 Compression Algorithms & Filter IDs
POET supports several compression pipelines configured via CLI (`--compression` and `--compression-level`):

| Algorithm | Filter ID | Byte-Shuffle | Description & Availability |
|---|---|---|---|
| **`deflate`** (Default) | `H5Z_FILTER_DEFLATE` (1) | Yes (`H5Z_FILTER_SHUFFLE`) | Standard gzip-compatible compression. Maximum interoperability with standard tools (ParaView, VisIt, HDFView, h5py, rhdf5) without custom filter plugins. Levels 1–9 (default 3). |
| **`none`** | None | No | Uncompressed chunked storage for maximum I/O throughput when storage space is unconstrained. |
| **`zstd`** | `32015` | Yes (`H5Z_FILTER_SHUFFLE`) | Modern high-throughput Zstandard compression with excellent compression ratios and fast decompression. Conditionally compiled if `libzstd` is detected. Levels 1–19 (default 3). |
| **`blosc`** | `32001` | Internal Blosc shuffle | Blosc high-performance multi-threaded meta-compressor. Conditionally compiled if `libblosc` is detected. Levels 1–9 (default 3). |

In-process registration (`H5Zregister`) is executed automatically inside POET on startup, allowing direct read/write of datasets without requiring an external `HDF5_PLUGIN_PATH`.

### 2.3 XDMF Metadata (`<output>.xdmf`)
XML file adhering to XDMF 3.0 specification using HyperSlabs:
```xml
<?xml version="1.0" ?>
<Xdmf Version="3.0">
  <Domain>
    <Grid Name="Chemical_Evolution" GridType="Collection" CollectionType="Temporal">
      <Grid Name="iteration_k" GridType="Uniform">
        <Time Value="100.0" />
        <Topology TopologyType="2DCoRectMesh" Dimensions="200 200" />
        <Geometry GeometryType="ORIGIN_DXDY">
          <DataItem Dimensions="2" NumberType="Float" Format="XML">0.0 0.0</DataItem>
          <DataItem Dimensions="2" NumberType="Float" Format="XML">1.0 1.0</DataItem>
        </Geometry>
        <Attribute Name="Ba" AttributeType="Scalar" Center="Node">
          <DataItem ItemType="HyperSlab" Dimensions="200 200" Type="HyperSlab">
            <DataItem Dimensions="3 3" Format="XML">
              k 0 0
              1 1 1
              1 200 200
            </DataItem>
            <DataItem Format="HDF" DataType="Float" Precision="8" Dimensions="N 200 200">
              output.h5:/Species/Ba
            </DataItem>
          </DataItem>
        </Attribute>
        <!-- Additional species attributes -->
      </Grid>
    </Grid>
  </Domain>
</Xdmf>
```
ParaView can directly open `<output>.xdmf` to explore species over time without duplicating data.

> [!IMPORTANT]
> **ParaView Reader Selection:**
> When opening `<output>.xdmf` in ParaView, a prompt ("Open Data With...") asks to choose the reader. Always select **`XDMF Reader`** (the default/legacy reader). Do **not** select `Xdmf3 Reader S` or `Xdmf3 Reader T`, as ParaView's upstream Xdmf3 parser has a known defect with temporal HyperSlab arrays (`Skipping unrecognized array type [None]`), which prevents scalar arrays from being loaded.

---

## 3. Checkpoint File (`checkpoint_<iter>.h5`)

Checkpoints enable resumption of simulations from any step.
* `/Meta/Iteration` (`uint32_t`): Current coupling iteration.
* `/Meta/SimTime` (`double`): Accumulated simulation time.
* `/Meta/TimestepIndex` (`uint32_t`): Current index in timestep vector.
* `/Transport/Names` (`string[]`): Transport species column names.
* `/Transport/Field` (`double[rows, cols, num_props]` or 2D array).
* `/Chemistry/Names` (`string[]`): Chemistry species column names.
* `/Chemistry/Field` (`double[rows, cols, num_props]` or 2D array).

---

## 4. Profiling Timings File (`timings.h5`)

* `/SimTime` (`double`): Total simulation wallclock time.
* `/Chemistry/Total` (`double`)
* `/Chemistry/Loop` (`double`)
* `/Chemistry/Sequential` (`double`)
* `/Chemistry/IdleMaster` (`double`)
* `/Chemistry/IdleWorkers` (`double[]`)
* `/Chemistry/PhreeqcTime` (`double[]`)
* `/Diffusion/Total` (`double`)
* `/DHT/...` (optional metrics if DHT enabled)
* `/Interpolation/...` (optional metrics if PHT enabled)
