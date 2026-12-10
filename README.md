# r.slope.stability-bnpb

An unofficial, performance-optimized version of **r.slope.stability**, the GRASS GIS add-on for 3D slope stability by Martin Mergili and co-authors, prepared in a collaboration between KISTI (Korea Institute of Science and Technology Information) and BNPB (Badan Nasional Penanggulangan Bencana, Indonesia).

This is not the official release and is not maintained by the original authors. The model, its equations and the code it is built on are theirs:

- Mergili, M., Marchesini, I., Alvioli, M., Metz, M., Schneider-Muntau, B., Rossi, M., Guzzetti, F. (2014): A strategy for GIS-based 3-D slope stability modelling over large areas. *Geoscientific Model Development*, 7, 2969–2982.
- Original software and manual: https://www.landslidemodels.org/r.slope.stability/

## Container

| File | Description |
|---|---|
| [`container/slope_base.def`](container/slope_base.def) | base image: Rocky Linux 8.10, Intel oneAPI 2026.2, gcc 14, GRASS GIS 7.8, R 4.2.2 |
| [`container/slope_opt_intel.def`](container/slope_opt_intel.def) | Intel image, on top of the base |
| [`container/slope_opt_amd.def`](container/slope_opt_amd.def) | AMD image, on top of the base |

Each image is built for one CPU target, `TARGET`:

| Image | `TARGET` |
|---|---|
| Intel | `icx/avx`, `icx/avx2`, `icx/avx512`, `gcc/avx`, `gcc/avx2`, `gcc/avx512` |
| AMD | `aocc/zen3`, `aocc/zen4`, `aocc/zen5`, `icx/zen3`, `icx/zen4`, `icx/zen5`, `gcc/zen3`, `gcc/zen4`, `gcc/zen5` |

### Requirements

- SingularityCE 4.0 or later (tested with 4.3.3), with root or `--fakeroot`
- for the AMD image: `aocc-compiler-6.0.0-1.x86_64.rpm`, from the AOCC page https://www.amd.com/en/developer/aocc.html: Download, accept the licence agreement, choose the RPM package of AOCC 6.0

### Build

Run all builds in one directory: the Intel and AMD images start from `slope_base.sif`.

Base image:

```
singularity build --fakeroot slope_base.sif container/slope_base.def
```

Intel image:

```
singularity build --force --fakeroot --build-arg TARGET=icx/avx2 slope_opt_intel.sif container/slope_opt_intel.def
```

AMD image, `/path/to/aocc` holds the AOCC rpm:

```
singularity build --force --fakeroot --bind /path/to/aocc:/src --build-arg TARGET=aocc/zen3 slope_opt_amd.sif container/slope_opt_amd.def
```

## Run

Input, run command, settings, output and a test case: [docs/RUN.md](docs/RUN.md).

## Licence

GNU General Public License, version 2 or later, as in the original source (see `LICENSE` and the headers of each file). The copyright of the original code stays with its authors and institutions as stated in those headers. The changes in this repository are released under the same licence and are marked by the commit history: each commit names what it changes and when.
