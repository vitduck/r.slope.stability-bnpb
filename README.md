# r.slope.stability-bnpb

An unofficial, performance-optimized version of **r.slope.stability**, the GRASS GIS add-on for 3D slope stability by Martin Mergili and co-authors, prepared in a collaboration between KISTI (Korea Institute of Science and Technology Information) and BNPB (Badan Nasional Penanggulangan Bencana, Indonesia).

This is not the official release and is not maintained by the original authors. The model, its equations and the code it is built on are theirs:

- Mergili, M., Marchesini, I., Alvioli, M., Metz, M., Schneider-Muntau, B., Rossi, M., Guzzetti, F. (2014): A strategy for GIS-based 3-D slope stability modelling over large areas. *Geoscientific Model Development*, 7, 2969–2982.
- Original software and manual: https://www.landslidemodels.org/r.slope.stability/

## Container

The model runs in a Singularity image built in two stages: one base image, then one image per CPU vendor on top of it.

| File | Description |
|---|---|
| [`container/slope_base.def`](container/slope_base.def) | tool chain: Rocky Linux 8.10, Intel oneAPI 2026.2 (icx, VTune), gcc 14 (`gcc-toolset-14`), GRASS GIS 7.8, R 4.2.2 with its packages |
| [`container/slope_opt_intel.def`](container/slope_opt_intel.def) | on top of the base: clones this repository and builds `orig` and `c4` for Intel CPUs with icx and gcc |
| [`container/slope_opt_amd.def`](container/slope_opt_amd.def) | on top of the base: installs AMD AOCC 6.0, clones this repository and builds `orig` and `c4` for AMD EPYC with AOCC, icx and gcc |

Each image holds one tree per version and variant, `/opt/grass7/addon/<version>/<compiler>/<target>`. All trees use `-O2 -fPIC`; the first variant listed is the default.

Intel image:

| Variant | Compiler flags |
|---|---|
| `icx/avx`, `gcc/avx` | `-xAVX`, `-march=ivybridge` |
| `icx/avx2`, `gcc/avx2` | `-xCORE-AVX2`, `-march=haswell` |
| `icx/avx512`, `gcc/avx512` | `-xCORE-AVX512 -qopt-zmm-usage=high`, `-march=skylake-avx512 -mprefer-vector-width=512` |

AMD image (AOCC `clang`, icx and gcc take the same `-march`):

| Variant | Compiler flags |
|---|---|
| `aocc/zen3`, `icx/zen3`, `gcc/zen3` | `-march=znver3` |
| `aocc/zen4`, `icx/zen4`, `gcc/zen4` | `-march=znver4`, plus `-mprefer-vector-width=512` (AOCC, gcc) or `-qopt-zmm-usage=high` (icx) |
| `aocc/zen5`, `icx/zen5`, `gcc/zen5` | `-march=znver5`, plus the same 512-bit flags |

A build runs only on CPUs with the instructions of its target. An icx build with `-x` checks the CPU at start-up and stops with a message on an older one; the other builds give no warning and fail on the first unsupported instruction.

### Requirements

- SingularityCE 3.7 or later (tested with 4.3.3), with root or `--fakeroot`
- for the AMD image: the AOCC 6.0 rpm, `aocc-compiler-6.0.0-1.x86_64.rpm`, downloaded from AMD's AOCC page (https://www.amd.com/en/developer/aocc.html) after accepting its licence
- free space for the build: each image is about 3 GB, and the build unpacks it under `SINGULARITY_TMPDIR` (default `/tmp`)

### Base image

oneAPI and gcc 14 are installed from the Intel and Rocky Linux repositories; no files are needed:

```
singularity build --fakeroot slope_base.sif container/slope_base.def
```

### Intel and AMD images

Run from the directory that holds `slope_base.sif`. For the AMD image, bind the directory with the AOCC rpm to `/src`:

```
singularity build --force --fakeroot slope_opt_intel.sif container/slope_opt_intel.def
```

```
singularity build --force --fakeroot --bind /path/to/aocc:/src slope_opt_amd.sif container/slope_opt_amd.def
```

`--force` lets the labels of the image replace those inherited from the base image.

The recipes clone `https://github.com/vitduck/r.slope.stability-bnpb.git`. To build from a local clone instead, bind it to `/mnt` and pass its path:

```
singularity build --force --fakeroot --bind /path/to/r.slope.stability-bnpb:/mnt --build-arg REPO=/mnt slope_opt_intel.sif container/slope_opt_intel.def
```

### Select the version at run time

`GRASS_ADDON_BASE` selects the tree. Example: the reference version built with gcc on an AVX2 machine:

```
singularity exec --env GRASS_ADDON_BASE=/opt/grass7/addon/orig/gcc/avx2 slope_opt_intel.sif grass --tmp-location EPSG:4326 --exec r.slope.stability --help
```

## Licence

GNU General Public License, version 2 or later, as in the original source (see `LICENSE` and the headers of each file). The copyright of the original code stays with its authors and institutions as stated in those headers. The changes in this repository are released under the same licence and are marked by the commit history: each commit names what it changes and when.
