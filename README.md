# Somaliland Drought Analysis Pipeline

Comprehensive drought analysis system for Somaliland using ERA5-Land historical data (1981-2024) and CMIP6 future projections.

## Project Structure

```
├── app/
│   └── main.f90              # Main application workflow
├── src/
│   ├── io_module.f90         # Data input/output operations
│   ├── drought_indices.f90   # SPI/SPEI calculation framework
│   ├── validation_module.f90 # CDI validation and metrics
│   └── future_projections.f90# CMIP6 projections analysis
├── fpm.toml                  # FPM package configuration
└── build.sh                  # Production build script
```

## Build System

### Using FPM (Recommended)
```bash
fpm build
fpm run
```

### Using Production Build Script
```bash
./build.sh
```

## Research Pipeline

### Phase 1: Baseline Drought Indices (ERA5-Land 1981-2024)
- SPI/SPEI calculation with multiple timescales (1, 3, 6, 12 months)
- Validation with observed drought events and CDI data

### Phase 2: Validation and Historical Analysis
- Comparison with CDI drought observations
- Detection statistics (hits, misses, false alarms)
- Temporal correlation analysis

### Phase 3: Future Projections (CMIP6 2015-2100)
- Multi-model ensemble under SSP scenarios (126, 245, 585)
- Drought characteristic analysis (frequency, duration, intensity)
- Bias correction and uncertainty quantification

### Phase 4: Impact Assessment and Policy
- Threshold analysis and early warning systems
- Regional vulnerability mapping
- Adaptation strategy recommendations

## Dependencies

- **NetCDF-Fortran**: For climate data I/O
- **FSML**: Statistical distribution fitting (planned)
- **gfortran**: Fortran compiler

## Notes

- NetCDF is configured as external dependency in FPM due to conda environment limitations
- Production build script provides full NetCDF library linking
- Comprehensive documentation and validation framework included
