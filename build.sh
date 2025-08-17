#!/bin/bash
#
# Build script for Somaliland Drought Analysis
# Production-ready version with validated precipitation data processing
#
# Usage: ./build.sh
#

set -e  # Exit on any error

echo "=============================================================="
echo "BUILDING SOMALILAND DROUGHT ANALYSIS - PRODUCTION VERSION"
echo "=============================================================="
echo ""

# Check conda environment
if [[ "$CONDA_DEFAULT_ENV" != "drought" ]]; then
    echo "Activating conda environment 'drought'..."
    conda activate drought
fi

# Build directories
echo "Setting up build environment..."
mkdir -p build/production
mkdir -p outputs

# Compiler settings
GFORTRAN="gfortran"
FFLAGS="-O2 -Wall -Wextra -fall-intrinsics"
NETCDF_INC="/Users/kdc/miniconda3/envs/drought/include"
NETCDF_LIB="/Users/kdc/miniconda3/envs/drought/lib"
LIBS="-lnetcdff -lnetcdf"

echo "Compiler: $GFORTRAN"
echo "Flags: $FFLAGS"
echo "NetCDF include: $NETCDF_INC"
echo "NetCDF library: $NETCDF_LIB"
echo ""

# Compile production version
echo "Compiling production version..."
$GFORTRAN $FFLAGS \
    -I$NETCDF_INC \
    -L$NETCDF_LIB \
    src/io_module.f90 \
    app/main.f90 \
    -o build/production/drought_analysis \
    $LIBS

echo ""
echo "✅ Build successful!"
echo ""
echo "Executable created: build/production/drought_analysis"
echo ""
echo "To run the program:"
echo "  conda activate drought"
echo "  ./build/production/drought_analysis"
echo ""
echo "=============================================================="
