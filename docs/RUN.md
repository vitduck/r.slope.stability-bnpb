# Running the benchmark bundle in the container

## Bundle

```
benchmark_bundle_20260728/
├── README_benchmark.html
├── INPUT_DATA_README.txt
├── docs/
│   └── README_benchmark.html
├── grassdb/
│   └── slideland/
│       ├── PERMANENT/
│       └── BENCHMARK/
│           └── cell/
│               ├── dem
│               ├── lithology_simple
│               ├── depth1
│               ├── depth2
│               └── landslides
├── scripts/
│   ├── run_benchmark.sh
│   ├── benchmark_case_full_dem_probabilistic.sh
│   ├── install_ubuntu22_dependencies.sh
│   └── verify_bundle.sh
└── runs/
```

## Input

| Raster | Use | Extent |
|---|---|---|
| `dem` | terrain elevation | 5 m, 2130 × 4346 = 9,256,980 cells |
| `lithology_simple` | soil class | whole area, a single class with value 1 |
| `depth1`, `depth2` | bottom depth of the layers | 2 layers, whole area |
| `landslides` | observed landslides, for the empirical check (`-v`) | whole area |

The model runs at `cellsize=10`: the output region is 10 m, 1065 × 2173 = 2,314,245 cells.

## Run

From the unpacked bundle:

```bash
cd /data/benchmark_bundle_20260728
```

Verify the bundle:

```bash
singularity exec /data/slope_opt_intel.sif ./scripts/verify_bundle.sh
```

```
=== versions ===
GRASS GIS 7.8.8
...
Python 3.6.8
R version 4.2.2 (2022-10-31) -- "Innocent and Trusting"
gcc (GCC) 8.5.0 20210514 (Red Hat 8.5.0-31)
=== R packages ===
...
sp 1.6.1
rgdal 1.6.7
raster 3.6.31
fmsb 0.7.8
ROCR 1.0.12
=== required rasters ===
north=4815790
south=4805140
east=777290
west=755560
nsres=5
ewres=5
rows=2130
cols=4346
cells=9256980
...
=== addon ===
...
Bundle verification passed.
```

Run the benchmark:

```bash
singularity exec --env TILESX=5,TILESY=5,NCORES=25,ELLDENS=100 /data/slope_opt_intel.sif ./scripts/run_benchmark.sh
```

## Settings

| Variable | Value | Can change | Condition |
|---|---|---|---|
| `NCORES` | `25` | yes | at most the cores of the node |
| `TILESX`, `TILESY` | `5`, `5` | yes | tiles must be well larger than the largest ellipsoid |
| `ELLDENS` | `100` | yes | 100, 500, 1000, ...; larger is slower |
| `C_SEED` | unset | yes | fixed random seed; unset, every run differs |
| `OVERLAP` | `100` | with care | must cover the largest ellipsoid of `ellips`; do not reduce without reason |
| `SAMPLING` | `2,3,3,0,1,1,1` | with care | `geotech` must hold mean, standard deviation, minimum and maximum |
| `GEOTECH` | 1 class, 2 layers | with care | keep the record structure; change values only with a physical reason |
| `RUN_ID_OVERRIDE`, `OUTPUT_PREFIX_OVERRIDE` | generated | yes | unique per run |

Fixed for this dataset:

```
model=c
soilclass=lithology_simple
numlayers=2
depthmaps=depth1,depth2
cellsize=10
seepage=1
ellips=100,20,50,15,4,2,0.5,0.0,3,1,-9999,-9999,-9999,-9999
```

## Output

`runs/<RUN_ID>/`, `<RUN_ID>` = UTC time of the start, `<prefix>` = `sl_ell_pf_benchmark_<RUN_ID>`:

| File | Content |
|---|---|
| `run.log` | full GRASS log and `/usr/bin/time -v` output |
| `exit_code.txt` | exit code of the GRASS run |
| `time_summary.txt` | wall time, CPU time, maximum resident memory |
| `new_rasters.txt` | rasters made with the current prefix |
| `output_statistics.txt` | range, cell count and statistics of the output rasters |
| `process_after.txt` | processes left after the run |
| `<prefix>_results/<prefix>_tiffs/` | `pfail`, `fos`, `fos_stdev`, `depth` (GeoTIFF) |
| `<prefix>_results/<prefix>_maps/`, `_hmaps/`, `_plots/` | maps and plots (PNG) |

`<prefix>_maps/<prefix>_map_pfail.png` from `runs/sample_t5x5/`:

<img src="sample_t5x5_map_pfail.png" alt="pfail map of runs/sample_t5x5" width="100%">

## Run record

Example, filled from `runs/sample_t5x5/`:

```
host_id:                               ivybridge
hostname:                              bnpb01
OS:                                    Rocky Linux 8.10 (host and image)
kernel:                                4.18.0-553.69.1.el8_10.x86_64
CPU model:                             Intel Xeon E7-8890 v2 @ 2.80GHz, 4 sockets
logical CPUs:                          60
memory:                                93 GiB
GRASS version:                         7.8.8
Python version:                        3.6.8
R version:                             4.2.2
r.slope.stability version/source hash: c4 (f6e9b12), TARGET=icx/avx
NCORES:                                25
TILESX:                                5
TILESY:                                5
OVERLAP:                               100
CELL_SIZE:                             10
ELLDENS:                               100
SAMPLING:                              2,3,3,0,1,1,1
start_utc:                             2026-12-10 04:23:51
end_utc:                               2026-12-10 04:25:12
elapsed_wall:                          1:20.59
user_seconds:                          668.64
system_seconds:                        52.07
max_rss_kb:                            594340
exit_code:                             0
result_validation:                     validation_failed 0; pfail n=2314245, null 0, min 0, max 1
notes:                                 C_SEED=1, RUN_ID_OVERRIDE=sample_t5x5
```
