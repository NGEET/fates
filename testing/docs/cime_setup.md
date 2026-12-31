# CIME and Environment Setup Guide

This guide is for users on **personal Linux or Mac machines**. It covers installing
the compiled libraries and CIME configuration needed to build and run FATES standalone
tests locally.

**HPC users (Derecho, Izumi, etc.):** Do not follow this guide. The required libraries
(NetCDF, ESMF, pFUnit) are available via your system's module system. Load the
appropriate modules for your compiler and return to the users guide.

## System Dependencies

FATES requires a specific stack of scientific libraries. Install them using the
appropriate method for your operating system. These are installed system-wide and
are not specific to any conda environment.

### Linux (Ubuntu/Debian-based, e.g., Pop\_OS)

```bash
sudo apt update

# Core Build Tools
sudo apt install cmake gfortran mpich subversion

# NetCDF Stack (Critical for FATES)
sudo apt install libnetcdf-dev libnetcdff-dev nco ncview

# Scientific Libraries — required by FATES plant hydraulics and radiation modules
sudo apt install liblapack-dev
```

### Mac

Use [Homebrew](https://brew.sh/) to install these core dependencies:

```bash
# Core Build Tools
brew install cmake gcc mpich git subversion

# NetCDF Stack (Critical for FATES)
brew install netcdf nco ncview

# Scientific Libraries — required by FATES plant hydraulics and radiation modules
brew install lapack
```

## ESMF Build

ESMF must be built before configuring CIME, as the CIME machine configuration
requires a path to the ESMF install.

**1. Clone:**

Clone ESMF at a specific release tag into your software directory:

```bash
cd $HOME/software
git clone --branch v9.0.0 --depth 1 https://github.com/esmf-org/esmf.git
cd esmf
```

**2. Set Environment Variables:**

```bash
export ESMF_DIR=$(pwd)
export ESMF_INSTALL_PREFIX=$ESMF_DIR/install_dir
export ESMF_COMM=mpich
export ESMF_COMPILER=gfortran        # Linux
# export ESMF_COMPILER=gfortranclang # Mac (use this instead)
```

**3. Build:**

Note: The gmake check step could take a while, consider it optional
```bash
gmake -j4 lib
gmake check
gmake install
```

**4. Set ESMF_MKFILE:**

The `esmf.mk` file is located somewhere under `$ESMF_INSTALL_PREFIX/lib/` in a
subdirectory named after your OS, compiler, and MPI configuration. Find it with:

```bash
find $ESMF_INSTALL_PREFIX/lib -name "esmf.mk"
```

Then add it to your shell profile so it is set automatically in every session:

```bash
# Linux (~/.bashrc) — replace with the actual path found above
echo "export ESMF_MKFILE=/path/to/esmf.mk" >> ~/.bashrc
source ~/.bashrc

# Mac (~/.zshrc)
# echo "export ESMF_MKFILE=/path/to/esmf.mk" >> ~/.zshrc
# source ~/.zshrc
```

The `config_machines.xml` templates provided in `testing/cime_config/` read this
variable automatically via `$ENV{ESMF_MKFILE}`, so no further edits to that file
are needed for the ESMF path.

## Setting up pFUnit

Standalone Unit Tests require pFUnit. It must be built with the same
compiler you intend to use for FATES.

**1. Clone and Build:**

Clone the pFUnit source into the directory where you keep your personal software builds
(e.g., `$HOME/software`). Capture that location first, then clone:

```bash
cd $HOME/software

git clone https://github.com/Goddard-Fortran-Ecosystem/pFUnit.git
cd pFUnit
export PFUNIT_DIR=$(pwd)
mkdir build && cd build

cmake -DSKIP_OPENMP=YES -DCMAKE_INSTALL_PREFIX=$PFUNIT_DIR/install ..
make -j 8
make tests
make install
```

**2. Set PFUNIT_PATH:**

pFUnit installs into a versioned subdirectory (e.g., `PFUNIT-4.24`). Set `PFUNIT_PATH`
to point to it dynamically so the path remains correct across future versions:

```bash
export PFUNIT_PATH=$(ls -d $PFUNIT_DIR/install/PFUNIT-*)
```

**3. Verify:** Ensure `funitproc` exists in the install:

```bash
ls $PFUNIT_PATH/bin/funitproc
```

## CIME Configuration

CIME acts as the "manager" that tells the FATES build system where your libraries are.
It reads machine configuration from a `~/.cime/` directory in your home folder.
Template configuration files are provided in `testing/cime_config/`.

### Initialize the .cime directory

**Mac:**

Bill Sacks maintains a Mac-specific CIME configuration that is kept up to date with
CIME changes. Clone it directly into your home directory:

```bash
cd ~
git clone https://github.com/billsacks/mac_cime_configuration.git .cime
```

Then follow the instructions in his `README.rst` to rename and edit the cmake macros
file for your machine. Return here when done.

**Linux (Pop\_OS / Ubuntu / Debian):**

Create a `.cime` directory in your home folder:

```bash
mkdir -p ~/.cime
```

Copy the Pop\_OS `config_machines` template and cmake template to `~/.cime/`:

```bash
cp testing/cime_config/config_machines_popos.xml ~/.cime/config_machines.xml
cp testing/cime_config/gnu_HOSTNAME_popos.cmake ~/.cime/gnu_$(hostname -s).cmake
```

Then edit `~/.cime/config_machines.xml` and replace the following placeholders:

| Placeholder | Value |
|---|---|
| `PLACEHOLDER_HOSTNAME` | Your hostname: `hostname -s` |
| `PLACEHOLDER_NAME` | Your name |

No edits are needed to the cmake file — all paths are already filled in for Pop\_OS.

**Other Linux distributions:** use `config_machines_template.xml` and
`gnu_HOSTNAME_template.cmake` instead, and replace all `PLACEHOLDER_*` values.
Comments in the template files explain how to find each value.

### Environment Variables

To ensure the FATES building scripts can communicate with CIME, you must define your
machine name and model type in your shell profile (e.g., `~/.zshrc` or `~/.bashrc`).

Add the following lines to the bottom of your profile:

```bash
# Tells CIME which machine entry to use from config_machines.xml
export CIME_MACHINE='hostname'

# Tells CIME to use the CESM build structure logic
export CIME_MODEL='cesm'
```

*Note: Replace `hostname` with the hostname you defined in `config_machines.xml`.*

After saving, reload your profile:

```bash
source ~/.bashrc   # Linux
# source ~/.zshrc  # Mac (use this instead)
```
