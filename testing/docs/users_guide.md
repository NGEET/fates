# FATES Testing Framework: User's Guide

## Overview

The `testing/` directory provides two complementary kinds of tests for FATES:

| Type | Purpose | Pass/Fail? | Output |
|---|---|---|---|
| **Functional tests** | Exercise a module end-to-end, generate output for visual inspection | No | NetCDF + matplotlib figures |
| **Unit tests** | Test narrow, well-defined behavior with clear assertions | Yes (pfUnit) | Console pass/fail summary |

Both share the same build system (CMake via CIME) and are driven by Python scripts.

---

## Directory Structure

```
testing/
├── run_functional_tests.py   # run this script to execute functional tests
├── run_unit_tests.py         # run this script to execute unit tests
├── generate_empty_test.py    # creates template-based starter files for a new test
├── environment.yml           # conda environment spec
├── config/
│   ├── functional.cfg        # registry of functional tests and their arguments
│   └── unit.cfg              # registry of unit tests
├── docs/
│   ├── cime_setup.md         # environment setup (compiler, pFUnit, CIME machine tags)
│   └── users_guide.md        # this file
├── framework/                # core Python framework (build, load, run, plot)
│   ├── builder.py            # CMake/make orchestration using CIME
│   ├── loader.py             # auto-discovers and instantiates test classes
│   ├── functional_test.py    # base class for functional tests
│   ├── unit_test.py          # class for running pfUnit tests
│   └── utils/                # plotting helpers, path utilities, env checks
├── templates/                # boilerplate files used by generate_empty_test.py
└── tests/
    ├── data/                 # shared input data files (e.g., DATM forcing)
    ├── fortran_shr/          # shared Fortran utilities (I/O, parameter reading)
    ├── functional/           # one subdirectory per functional test
    │   ├── allometry/
    │   ├── fire/
    │   │   ├── fuel/
    │   │   ├── ros/
    │   │   ├── mortality/
    │   │   └── shr/          # shared fire test utilities
    │   └── patch/
    └── unit/                 # one subdirectory per unit test
        ├── fire_weather_test/
        ├── fire_fuel_test/
        ├── sort_cohorts_test/
        └── ...
```

---

## Prerequisites

### Python Environment

```bash
conda env create --file=testing/environment.yml
conda activate fates_testing
```

### Fortran/System Environment

**On a supported HPC machine (e.g., NCAR Derecho, Izumi):** The required compilers and libraries are already available as environment modules. Skip ahead to [Running Tests](#running-tests).

**On a local Mac or Linux machine:** You will need to install and configure the Fortran compiler, NetCDF, ESMF, pFUnit, and CIME machine tags yourself before anything will build. Work through `docs/cime_setup.md` completely and return here when done.

---

## Running Tests

Both run scripts must be called from within the `testing/` directory, with the `fates_testing` conda environment active.

### Functional Tests

```bash
cd testing/
./run_functional_tests.py                          # run all tests
./run_functional_tests.py -t allometry             # run a single test
./run_functional_tests.py -t allometry,fuel        # run multiple tests
./run_functional_tests.py --save-figs              # save figures to _run/plots/
./run_functional_tests.py -f /path/to/params.json  # use a custom parameter file
./run_functional_tests.py --skip-run               # re-plot without re-running Fortran
./run_functional_tests.py -c                       # clean build directory first
./run_functional_tests.py --verbose                # verbose make output
```

By default the script uses `parameter_files/fates_params_default.json` for the FATES parameter file. Build artifacts go to `../_build/` and run output to `../_run/`.

**What happens when you run:**
1. The Python framework reads `config/functional.cfg` to find the requested tests.
2. It instantiates the Python test class for each test (auto-discovered from `tests/functional/`).
3. It calls `builder.py`, which uses CIME to query your machine's library paths, runs `cmake`, and runs `make`.
4. Each Fortran executable is copied to the run directory and executed. It writes a NetCDF output file.
5. The Python test class reads that NetCDF file and calls `plot_output()` to produce figures.

### Unit Tests

```bash
cd testing/
./run_unit_tests.py                     # run all unit tests
./run_unit_tests.py -t fire_weather     # run a single test suite
./run_unit_tests.py -c                  # clean build first
```

Unit tests are compiled into pfUnit executables and run via CTest. Pass/fail results are printed to the console.

Use the `--help` flag on either run script to see the full list of available options:

```bash
./run_functional_tests.py --help
./run_unit_tests.py --help
```

---

## How the Build System Works

The build system uses CIME to abstract away compiler and library configuration:

1. **CIME machine tags** (`~/.cime/config_machines.xml`) define your compiler, library paths, and environment modules.
2. `builder.py` calls CIME's Python API to generate a `Macros.cmake` file, then invokes `cmake` and `make`.
3. All build artifacts land in `../_build/testing/`.

The root `CMakeLists.txt` (at `fates/CMakeLists.txt`) is the top-level build file. Each test subdirectory has its own `CMakeLists.txt` that lists its Fortran sources and links against the shared FATES libraries.

---

## How Functional Tests Work

Each functional test consists of three parts that must stay in sync:

### 1. Fortran Program (`FatesTest*.F90`)

A standalone Fortran `program` (not a module) that:
- Reads the parameter file and optional DATM forcing from the command line
- Calls FATES production subroutines
- Writes results to a NetCDF output file using `FatesUnitTestIOMod`

The Fortran executable receives its inputs as command-line arguments in a fixed order: `[param_file] [datm_file] [other_args...]`. This order is set by `FunctionalTest.run_command()` in `framework/functional_test.py`.

### 2. Python Test Class (`*_test.py`)

A Python class that subclasses `FunctionalTest` and implements `plot_output()`. The class is auto-discovered by `loader.py` via Python's `pkgutil.walk_packages`. To be found, the class must:

- Live anywhere under `tests/functional/`
- Subclass `FunctionalTest`
- Define a `name` class attribute that matches the section name in `config/functional.cfg`

```python
class AllometryTest(FunctionalTest):
    name = "allometry"   # must match [allometry] in functional.cfg

    def plot_output(self, run_dir, save_figs, plot_dir):
        ds = xr.open_dataset(run_dir / self.out_file)
        # ... plotting code
```

### 3. Config Entry (`config/functional.cfg`)

```ini
[allometry]
test_dir = fates_allom_ftest      # subdirectory of _build/testing/ where exe lives
test_exe = FATES_allom_exe        # name of the compiled executable
out_file = allometry_out.nc       # NetCDF file the Fortran code writes
use_param_file = True             # if True, passes the FATES JSON parameter file as the first argument to the executable
datm_file =                       # optional: name of a file in tests/data/
other_args = []                   # optional: additional command-line args
```

---

## How Unit Tests Work

Unit tests use **pfUnit**, a Fortran unit testing framework with a preprocessor syntax similar to JUnit.

### Test File (`.pf`)

A `.pf` file is a Fortran module annotated with pfUnit decorators:

```fortran
module test_MyModule
  use FatesConstantsMod, only : r8 => fates_r8
  use MyFatesModule,     only : my_subroutine
  use funit
  implicit none

  @TestCase
  type, extends(TestCase) :: TestMyModule
    contains
      procedure :: setUp
      procedure :: tearDown
  end type TestMyModule

  contains

    subroutine setUp(this)
      class(TestMyModule), intent(inout) :: this
      ! initialize any shared state here
    end subroutine setUp

    subroutine tearDown(this)
      class(TestMyModule), intent(inout) :: this
      ! clean up here
    end subroutine tearDown

    @Test
    subroutine MyTest_Description_ExpectedResult(this)
      class(TestMyModule), intent(inout) :: this
      real(r8) :: result
      call my_subroutine(5.0_r8, result)
      @assertEqual(result, 10.0_r8, tolerance=1.e-13_r8)
    end subroutine MyTest_Description_ExpectedResult

end module test_MyModule
```

**Available pfUnit assertions:** `@assertEqual`, `@assertGreaterThan`, `@assertLessThan`, `@assertTrue`, `@assertFalse`.

**Test naming convention:** `SubroutineName_Scenario_ExpectedBehavior` (e.g., `UpdateIndex_OverPrecipThreshold_ZerosNI`).

### Config Entry (`config/unit.cfg`)

```ini
[fire_weather]
test_dir = fates_fire_weather_utest   # subdirectory of _build/testing/ for CTest
```

---

## Shared Fortran Utilities (`tests/fortran_shr/`)

These modules are available to all tests and handle common tasks:

| Module | Purpose |
|---|---|
| `FatesUnitTestIOMod` | NetCDF read/write wrappers (`OpenNCFile`, `GetVar`, `WriteVar`, etc.) |
| `FatesUnitTestParamReaderMod` | Reads FATES JSON parameter files into Fortran |
| `FatesUnitTestUtils` | Misc utilities |
| `FatesArgumentUtils` | Parses command-line arguments passed to functional test executables |
| `FatesFactoryMod` | Factory patterns for constructing FATES objects in test context |
| `SyntheticPatchTypes` | Synthetic patch/cohort data structures for tests that need them |

---

## Creating a New Test

Always use the generator to create scaffolding rather than copying files manually.

### Step 1: Generate Starter Files

Run the generator script. It creates the test directory, Fortran file, CMakeLists.txt,
config entry, and (for functional tests) the Python class file:

```bash
cd testing/

# Functional test example:
./generate_empty_test.py functional --test-name my_new_process

# Unit test example:
./generate_empty_test.py unit --test-name my_new_unit

# Unit test in an existing subdirectory (e.g., another fire test):
./generate_empty_test.py unit --test-name my_fire_test --test-sub-dir fire
```

The generated `CMakeLists.txt` will link against `fates` and `csm_share`. You do not
need to add LAPACK or BLAS — `testing/CMakeLists.txt` applies them globally to all
test targets, since `libfates.a` depends on them internally for plant hydraulics and
radiation.

### Step 2: Implement the Fortran Logic

Navigate to `tests/functional/` or `tests/unit/` and edit the generated `.F90` or `.pf` file:

- **Functional**: Write a standard Fortran `program` that calls your module and writes NetCDF output.
- **Unit**: Write pfUnit-compatible `@Test` subroutines in the `.pf` file.

If your test uses a FATES source file not yet in the CMake build graph, add it to the
`fates_sources` list in the appropriate `CMakeLists.txt` in the FATES source tree.

### Step 3: Configure Metadata

Check `config/functional.cfg` or `config/unit.cfg`. The generator provides defaults but
you may need to update:

- `out_file`: The name of the NetCDF file your Fortran program writes.
- `use_param_file`: Set to `True` to pass the FATES JSON parameter file to your executable.
- `datm_file`: Optional driver data filename. Place the file in `tests/data/`.

### Step 4: Implement Python Analysis (Functional Tests Only)

Edit the generated `my_new_process_test.py` and implement the `plot_output()` method
to read your NetCDF output and produce figures or run validation checks.

---

## Troubleshooting

**Build fails with "module not found":**  
The Fortran module you're using is not in the CMake build graph. Add the `.F90` file to the `fates_sources` list in the `CMakeLists.txt` for the directory it lives in (within the FATES source tree, not the test directory).

**"Executable not found" at runtime:**  
The `test_exe` name in `functional.cfg` does not match what CMake built. Check the `CMakeLists.txt` in your test directory for the target name.

**"Driver missing" preflight error:**  
A `datm_file` is configured in `functional.cfg` but the file is not in `tests/data/`. Either add the file or clear the `datm_file` entry.

**Plots don't appear / figures are blank:**  
On headless servers (no display), use `--save-figs` and view the saved PNGs instead. The script calls `plt.show()` at the end, which is a no-op without a display.

**CIME can't find your machine:**  
Make sure `CIME_MACHINE` and `CIME_MODEL` environment variables are set in your shell profile and that the machine name matches an entry in `~/.cime/config_machines.xml`. See `docs/cime_setup.md`.
