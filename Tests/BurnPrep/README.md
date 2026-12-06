# A burn severity grid written by prepare_burn.py

## Purpose

Check `tools/prepare_burn.py` through to a FLUME run. The tool writes the
grid of `flume.burn.severity_file` (classes 0 unburned to 3 high) from an
observed severity map. Here it reads two synthetic rasters whose class at
every cell of the run's grid is known by construction: MTBS thematic codes
on raster cells coarser than the grid (each grid cell takes the raster
cell that holds its centre), and a continuous dNBR on raster cells finer
than the grid (each grid cell takes the class of the largest area). The grid it
writes is compared with the classes written by hand, and FLUME then runs
the canopy deck of `Tests/Burn` on it, so the store of each cell shows the
class FLUME read. The tool is described in `tools/README.md` (Burn
severity from an observed map) and `Docs/sphinx_doc/Preprocessing.rst`.

## Files

| File | What it is |
| --- | --- |
| `run_burn_prep.py` | Writes the raster of a mode (`mtbs` or `dnbr`) as `source.tif`, runs `prepare_burn.py` on it into `out/`, and checks `out/burn_severity.asc` and the class counts of `out/burn.txt` against the classes written in the script, without `tools/flume_prep`. |
| `BurnPrepTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt`. |

The grid: 8 x 8 cells of 10 m from (384000, 3780000) in EPSG:26911 (UTM
zone 11N).

- **mtbs:** a 6 x 6 raster of 20 m cells (uint8) from (383980, 3779980):
  over the grid the codes, north row first, 1 2 3 4 / 5 0 2 3 / 4 3 2 1 /
  2 4 5 0; around it a ring of code 0 with two cells of code 6 at opposite
  corners, outside the grid. By the MTBS FAQ codes 0, 1 and 5 are class 0,
  2 class 1, 3 class 2, 4 class 3, so 24, 16, 12 and 12 cells. Code 6 is
  not under any grid cell and does not stop the tool.
- **dnbr:** a 16 x 16 raster of 5 m cells (float64) over the grid,
  thresholds 100, 270 and 660. Grid cell (i from the west, j from the
  south) is of class (i + 2 j) mod 4, 16 cells of each class. Three of its
  four raster cells hold the value of its class and one that of the next
  class; the values are the thresholds themselves and the next float below
  100, so each class is reached on its edge.

The canopy deck (`Tests/Burn/inputs_canopy`, 36 mm/h on a canopy of 2 mm)
is moved to the grid's place with `flume.prob_lo` and `flume.prob_hi` and
takes the factors of `Tests/Burn/table`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. Both rasters are
synthetic, written by `run_burn_prep.py`. The MTBS codes are those of the
Monitoring Trends in Burn Severity FAQ (<https://www.mtbs.gov/faqs>, read
on 5 December 2026); thanks to the MTBS program of the U.S. Geological
Survey and the USDA Forest Service. No MTBS file is used or redistributed.
The thresholds are chosen for the test and are not values for use.

## How to run

From the build directory:

```bash
ctest -R burn_prep --output-on-failure
```

By hand:

```bash
python3 <repo>/Tests/BurnPrep/run_burn_prep.py <repo>/tools prep mtbs
mpiexec -n 4 <build>/flume <repo>/Tests/Burn/inputs_canopy \
    "flume.prob_lo=384000 3780000" "flume.prob_hi=384080 3780080" \
    flume.burn.severity_file=prep/out/burn_severity.asc \
    flume.burn.table=<repo>/Tests/Burn/table
python3 <repo>/Tests/Burn/check_burn.py bcn --map prep/out/burn_severity.asc \
    --table <repo>/Tests/Burn/table --classes --canopy 2 --rain 36 \
    --expect-counts 24 16 12 12
```

## Expected Results

| Test | Result |
| --- | --- |
| `burn_prep_mtbs_prep` | 0 cells differ from the classes written by hand; 24, 16, 12, 12 cells of classes 0 to 3 |
| `burn_prep_mtbs` | FLUME reads 24 unburned, 16 low, 12 moderate, 12 high cells; `burn_severity` equal to the class of every cell; stores within 0 m of min(R t, 2 mm times the canopy factor) |
| `burn_prep_dnbr_prep` | 0 cells differ; 16 cells of each class |
| `burn_prep_dnbr` | as `burn_prep_mtbs`, 16 cells of each class, on 3 ranks |

## CTest

`burn_prep_mtbs_prep`, `burn_prep_mtbs` (4 ranks), `burn_prep_dnbr_prep`,
`burn_prep_dnbr` (3 ranks). Labels `tools` (and `regression` for the
FLUME runs); registered when the packages of `tools/` import. Without MPI
only the two `_prep` tests run.
