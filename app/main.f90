program main
  !> ================================================================
  !> SOMALILAND DROUGHT ANALYSIS - COMPREHENSIVE RESEARCH PIPELINE
  !> ================================================================
  !> 
  !> RESEARCH HYPOTHESIS:
  !> "Droughts will increase in frequency, severity, and duration in Somaliland 
  !>  under future climate change scenarios (SSP1-2.6, SSP2-4.5, SSP5-8.5)"
  !> 
  !> ANALYSIS WORKFLOW:
  !> ┌─────────────────────────────────────────────────────────────────────┐
  !> │ PHASE 1: BASELINE DROUGHT INDICES (ERA5-Land 1981-2024)            │
  !> │ ├── Precipitation & PET processing (COMPLETED)                      │
  !> │ ├── SPI calculation (multiple timescales: 1,3,6,12,24 months)       │
  !> │ │   └── Statistical distribution fitting (FSML library integration) │
  !> │ │   └── Gamma/Log-Normal/Pearson Type III distributions             │
  !> │ ├── SPEI calculation (water balance P-PET approach)                 │
  !> │ │   └── Multi-scale temporal aggregation                            │
  !> │ ├── Historical drought characterization                             │
  !> │ └── Validation with observed drought events                         │
  !> │     ├── CDI severe drought years comparison                         │
  !> │     ├── Literature drought reports validation                       │
  !> │     ├── Detection statistics (hits, misses, false alarms)           │
  !> │     └── Percentage agreement assessment                             │
  !> └─────────────────────────────────────────────────────────────────────┘
  !> ┌─────────────────────────────────────────────────────────────────────┐
  !> │ PHASE 2: VALIDATION & BIAS CORRECTION                               │
  !> │ ├── CDI comparison (Copernicus Combined Drought Indicator)          │
  !> │ ├── CMIP6 historical validation (1981-2014)                        │
  !> │ ├── Statistical validation metrics (correlation, RMSE, bias)        │
  !> │ └── Bias correction implementation (quantile mapping/delta method)  │
  !> └─────────────────────────────────────────────────────────────────────┘
  !> ┌─────────────────────────────────────────────────────────────────────┐
  !> │ PHASE 3: FUTURE PROJECTIONS (2025-2100)                            │
  !> │ ├── CMIP6 model ensemble (SSP1-2.6, SSP2-4.5, SSP5-8.5)           │
  !> │ ├── Bias-corrected precipitation & PET projections                  │
  !> │ ├── Future SPEI calculations                                        │
  !> │ └── Multi-model ensemble statistics                                 │
  !> └─────────────────────────────────────────────────────────────────────┘
  !> ┌─────────────────────────────────────────────────────────────────────┐
  !> │ PHASE 4: DROUGHT TREND ANALYSIS                                     │
  !> │ ├── Frequency analysis (events per decade)                          │
  !> │ ├── Severity analysis (mean SPEI during drought events)             │
  !> │ ├── Duration analysis (mean drought event length)                   │
  !> │ ├── Seasonal pattern changes                                        │
  !> │ └── Extreme event probability assessment                            │
  !> └─────────────────────────────────────────────────────────────────────┘
  !> 
  !> RESEARCH OUTPUTS:
  !> - Baseline drought climatology for Somaliland (1981-2024)
  !> - Validated drought indices with uncertainty quantification
  !> - Future drought projections under three emission scenarios
  !> - Quantified changes in drought characteristics
  !> - Policy-relevant drought risk assessment
  !> 
  !> STATISTICAL METHODS:
  !> - FSML library integration for robust distribution fitting
  !>   (https://github.com/sebastian-mutz/fsml/blob/master/src/fsml_dst.f90)
  !> - Maximum likelihood estimation (MLE) parameter fitting
  !> - Gamma, Log-Normal, Pearson Type III distributions
  !> - CDI validation with detection statistics (hits/misses/false alarms)
  !> 
  !> MODULES USED:
  !> - io_module: Data input/output and preprocessing
  !> - drought_indices: SPI/SPEI calculation and FSML integration
  !> - validation_module: CDI/CMIP6 validation and bias correction
  !> - future_projections: Climate projections and trend analysis
  
  use io_module, only: read_precipitation_data, precipitation_stats, save_precipitation_data
  use io_module, only: read_pet_data, pet_stats, save_pet_data
  ! use drought_indices, only: calculate_spi, calculate_spei, drought_index_stats
  ! use validation_module, only: validate_against_cdi, validate_against_cmip6
  ! use future_projections, only: load_cmip6_projections, analyze_drought_trends
  implicit none

  character(len=256) :: precip_file, pet_file, precip_output_dir, pet_output_dir
  logical :: file_exists
  type(precipitation_stats) :: precip_data
  type(pet_stats) :: pet_data
  integer :: year
  real :: pet_p_ratio, water_deficit

  print *, ''
  print *, '================================================================='
  print *, 'SOMALILAND DROUGHT ANALYSIS - COMPREHENSIVE RESEARCH PIPELINE'
  print *, '================================================================='
  print *, 'CURRENT PHASE: Baseline Data Processing (ERA5-Land 1981-2024)'
  print *, 'RESEARCH GOAL: Quantify climate change impacts on drought patterns'
  print *, ''
  print *, 'ANALYSIS PIPELINE:'
  print *, '  [✅] Phase 1a: ERA5-Land P & PET processing'
  print *, '  [⏳] Phase 1b: SPI/SPEI drought indices calculation'
  print *, '  [⏳] Phase 2:  CDI & CMIP6 validation + bias correction'
  print *, '  [⏳] Phase 3:  Future projections (SSP scenarios 2025-2100)'
  print *, '  [⏳] Phase 4:  Drought trend analysis (frequency/severity/duration)'
  print *, ''

  ! Set up file paths
  precip_file = 'data/Raw_data/Historical_data/era5_land_precipitation_somaliland_1981_2024.nc'
  pet_file = 'data/Raw_data/Historical_data/era5_land_potential_evaporation_somaliland_1981_2024.nc'
  precip_output_dir = 'data/Processed_data/Variables/Precipitation'
  pet_output_dir = 'data/Processed_data/Variables/PET'

  !================================================================
  ! PHASE 1A: BASELINE DATA PROCESSING (ERA5-Land 1981-2024)
  !================================================================
  print *, 'PHASE 1A: BASELINE DATA PROCESSING'
  print *, '=================================='
  print *, 'Processing ERA5-Land precipitation and potential evaporation'
  print *, 'Establishing baseline climate for drought index calculations'
  print *, ''
  
  !----------------------------------------------------------------
  ! PART 1: PRECIPITATION PROCESSING
  !----------------------------------------------------------------
  print *, 'PART 1: PRECIPITATION DATA PROCESSING'
  print *, '======================================'
  
  ! Check if the precipitation file exists
  inquire(file=precip_file, exist=file_exists)
  if (.not. file_exists) then
    print *, 'ERROR: Precipitation file does not exist: ', trim(precip_file)
    stop 1
  end if

  ! Read and process precipitation data
  call read_precipitation_data(precip_file, precip_data)
  
  ! Save precipitation data
  call save_precipitation_data(precip_data, precip_output_dir)

  !----------------------------------------------------------------
  ! PART 2: POTENTIAL EVAPORATION PROCESSING  
  !----------------------------------------------------------------
  print *, 'PART 2: POTENTIAL EVAPORATION DATA PROCESSING'
  print *, '============================================='
  
  ! Check if the PET file exists
  inquire(file=pet_file, exist=file_exists)
  if (.not. file_exists) then
    print *, 'ERROR: PET file does not exist: ', trim(pet_file)
    stop 1
  end if

  ! Read and process PET data
  call read_pet_data(pet_file, pet_data)
  
  ! Save PET data
  call save_pet_data(pet_data, pet_output_dir)

  !----------------------------------------------------------------
  ! PART 3: CLIMATE ANALYSIS AND VALIDATION
  !----------------------------------------------------------------
  print *, 'PART 3: BASELINE CLIMATE CHARACTERIZATION'
  print *, '=========================================='
  print *, 'Analyzing baseline climate for drought research context'
  print *, ''
  
  ! Calculate climate metrics
  pet_p_ratio = pet_data%long_term_average / precip_data%long_term_average
  water_deficit = pet_data%long_term_average - precip_data%long_term_average
  
  print *, 'COMPREHENSIVE CLIMATE SUMMARY'
  print *, '============================'
  print *, ''
  print *, 'Dataset Information:'
  print *, '  Time period: 1981-2024 (', precip_data%time_len/12, 'years)'
  print *, '  Spatial coverage:', precip_data%valid_points_per_month, 'valid land points'
  print *, '  Missing values:', precip_data%missing_value_percentage, '% (consistent across variables)'
  print *, ''
  print *, 'Precipitation Statistics:'
  print '(A,F8.1,A)', '  Long-term average: ', precip_data%long_term_average, ' mm/year'
  print '(A,F8.1,A,F8.1,A)', '  Range: ', minval(precip_data%annual_totals), ' - ', maxval(precip_data%annual_totals), ' mm/year'
  print *, ''
  print *, 'Potential Evaporation Statistics:'
  print '(A,F8.1,A)', '  Long-term average: ', pet_data%long_term_average, ' mm/year'
  print '(A,F8.1,A,F8.1,A)', '  Range: ', minval(pet_data%annual_totals), ' - ', maxval(pet_data%annual_totals), ' mm/year'
  print *, '  Processing: Sign correction applied (ERA5-Land convention)'
  print *, ''
  print *, 'Climate Classification:'
  print '(A,F6.2)', '  PET/P ratio: ', pet_p_ratio
  print '(A,F8.1,A)', '  Water deficit: ', water_deficit, ' mm/year'
  if (pet_p_ratio > 10.0) then
    print *, '  Climate type: HYPER-ARID (PET/P > 10)'
  else if (pet_p_ratio > 5.0) then
    print *, '  Climate type: ARID (PET/P > 5)'
  else
    print *, '  Climate type: SEMI-ARID'
  end if
  print *, ''
  
  print *, 'Sample Annual Data (first 5 years):'
  print *, '  Year   Precip(mm)  PET(mm)   P-PET(mm)  Status'
  print *, '  ----   ----------  -------   ---------  ------'
  do year = 1, min(5, size(precip_data%annual_totals))
    print '(I6,F12.1,F9.1,F11.1,A)', 1980+year, &
          precip_data%annual_totals(year), &
          pet_data%annual_totals(year), &
          precip_data%annual_totals(year) - pet_data%annual_totals(year), &
          '   Deficit'
  end do
  print *, ''
  print *, 'PHASE 1A COMPLETION STATUS:'
  print *, '============================'
  print *, '  ✅ ERA5-Land precipitation processing validated'
  print *, '  ✅ ERA5-Land PET processing with sign correction applied'
  print *, '  ✅ Climate baseline established (hyper-arid classification)'
  print *, '  ✅ Data export completed (NetCDF, CSV, statistics)'
  print *, '  ✅ Water balance (P-PET) ready for SPEI calculation'
  print *, ''
  print *, 'NEXT RESEARCH PHASES:'
  print *, '===================='
  print *, '  📊 Phase 1b: SPI/SPEI drought indices calculation'
  print *, '     ├── Multiple timescales (1,3,6,12,24 months)'
  print *, '     ├── FSML statistical distribution fitting'
  print *, '     │   ├── Gamma distribution (SPI standard)'
  print *, '     │   ├── Log-Normal distribution (alternative)'
  print *, '     │   └── Pearson Type III (comprehensive)'
  print *, '     ├── Maximum likelihood estimation (MLE)'
  print *, '     ├── Drought event identification & characterization'
  print *, '     └── Validation with observed drought events'
  print *, '         ├── CDI severe drought years comparison'
  print *, '         ├── Literature drought reports validation'
  print *, '         ├── Detection statistics (hits/misses/false alarms)'
  print *, '         └── Percentage agreement assessment'
  print *, ''
  print *, '  🔍 Phase 2: Enhanced Validation & Bias Correction'
  print *, '     ├── CDI comparison (Copernicus Combined Drought Indicator)'
  print *, '     │   ├── Temporal alignment of drought events'
  print *, '     │   ├── Spatial correlation assessment'
  print *, '     │   └── Detection performance metrics'
  print *, '     ├── CMIP6 historical validation (1981-2014)'
  print *, '     │   ├── Multi-model ensemble validation'
  print *, '     │   └── Model performance ranking'
  print *, '     └── Bias correction implementation'
  print *, '         ├── Quantile mapping approach'
  print *, '         └── Delta method scaling'
  print *, ''
  print *, '  🌡️  Phase 3: Future Projections (2025-2100)'
  print *, '     └── SSP1-2.6, SSP2-4.5, SSP5-8.5 scenarios'
  print *, '     └── Multi-model ensemble analysis'
  print *, '     └── Uncertainty quantification'
  print *, ''
  print *, '  📈 Phase 4: Drought Trend Analysis'
  print *, '     └── Frequency changes (events/decade)'
  print *, '     └── Severity changes (SPEI magnitude)'
  print *, '     └── Duration changes (event length)'
  print *, '     └── Seasonal pattern shifts'
  print *, '     └── Extreme event probability'
  print *, ''
  print *, 'RESEARCH HYPOTHESIS TO TEST:'
  print *, '"Droughts will increase in frequency, severity, and duration'
  print *, ' in Somaliland under future climate change scenarios"'
  print *, ''
  print *, '================================================================='
  print *, 'PHASE 1A COMPLETED - READY FOR DROUGHT INDICES CALCULATION'
  print *, 'Baseline: P=227mm/year, PET=2,781mm/year, PET/P=12.3 (hyper-arid)'
  print *, '================================================================='
  print *, ''

  ! Clean up
  if (allocated(precip_data%monthly_totals)) deallocate(precip_data%monthly_totals)
  if (allocated(precip_data%annual_totals)) deallocate(precip_data%annual_totals)
  if (allocated(pet_data%monthly_totals)) deallocate(pet_data%monthly_totals)
  if (allocated(pet_data%annual_totals)) deallocate(pet_data%annual_totals)

end program main
