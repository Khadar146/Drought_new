module drought_indices
  !> Drought Indices Construction Module
  !> 
  !> This module implements:
  !> 1. SPI (Standardized Precipitation Index) calculation
  !> 2. SPEI (Standardized Precipitation Evapotranspiration Index) calculation
  !> 3. Statistical distribution fitting (Gamma, Log-Normal, Pearson III)
  !> 4. Index validation and quality control
  !> 5. Temporal aggregation (1, 3, 6, 12, 24 month scales)
  !> 
  !> References:
  !> - McKee et al. (1993) - SPI methodology
  !> - Vicente-Serrano et al. (2010) - SPEI methodology
  !> - WMO (2012) - Standardized drought indices guidelines
  
  ! use netcdf  ! Uncomment when implementing
  implicit none
  
  private
  public :: calculate_spi, calculate_spei, drought_index_stats
  public :: fit_gamma_distribution, fit_lognormal_distribution
  public :: aggregate_timeseries, validate_drought_indices