module NetCDFAggregatedOutputModule
    use PFASConstantsModule, only: PFAS_AQ, PFAS_SOL, PFAS_SPM, PFAS_AWI, PFAS_FOAM, PFAS_AIR, PFAS_NPHASES
    use GlobalsModule, only: C, dp
    use UtilModule
    use mo_netcdf, only: NcDataset, NcVariable, NcDimension, nf90_fill_int, nf90_fill_double
    use DataInputModule, only: DATASET
    use EnvironmentModule
    use AbstractEnvironmentModule, only: EnvironmentPointer
    use datetime_module
    use NetCDFOutputModule
    use ContaminantModule
    use ResultModule
    use ErrorInstanceModule
    use LoggerModule, only: LOGR
    implicit none

! -----------------------------------------------------------------------------
! P-FASE UPDATE:
! This module has been converted from nanoparticle free/attached/SPM-size pools
! to PFAS phase pools: AQ, SOL, SPM, AWI, FOAM and AIR. Groundwater is handled
! as an exported boundary flux, not as an internal P-FASE compartment.
!
! File layout: every gridded variable has x and y as its LAST two dimensions in the
! file, e.g. water__m_contaminant(t, pfas_phase, y, x), so GIS tools read it as a
! map; cells outside the catchment hold the _FillValue. Water and sediment values
! are summed over all water bodies of a cell (masses and fluxes in kg [per time
! step]); concentrations are cell totals divided by the cell total volume or bed
! mass. Soil and biota variables are inherited from NetCDFOutput.
! -----------------------------------------------------------------------------

    !> Class for outputting data to a NetCDF file, aggregated at the grid cell level
    type, public, extends(NetCDFOutput) :: NetCDFAggregatedOutput
        ! The NetCDF variables are inherited from NetCDFOutput; we define model output variables
        ! with aggregated dimensions (no waterbody dimension)
        real(dp), allocatable :: output_agg_water__m_contaminant(:,:,:,:)
        real(dp), allocatable :: output_agg_water__C_contaminant(:,:,:,:)
        real(dp), allocatable :: output_agg_water__C_contaminant_free(:,:,:)
        real(dp), allocatable :: output_agg_water__C_contaminant_attached(:,:,:)
        real(dp), allocatable :: output_agg_water__j_contaminant_outflow(:,:,:,:)
        real(dp), allocatable :: output_agg_water__j_contaminant_deposited(:,:,:,:)
        real(dp), allocatable :: output_agg_water__j_contaminant_resuspended(:,:,:,:)
        real(dp), allocatable :: output_agg_water__m_spm(:,:,:)
        real(dp), allocatable :: output_agg_water__C_spm(:,:,:)
        real(dp), allocatable :: output_agg_water__m_spm_erosion(:,:,:)
        real(dp), allocatable :: output_agg_water__m_spm_deposition(:,:,:)
        real(dp), allocatable :: output_agg_water__m_spm_resuspended(:,:,:)
        real(dp), allocatable :: output_agg_water__m_spm_inflow(:,:,:)
        real(dp), allocatable :: output_agg_water__m_spm_outflow(:,:,:)
        real(dp), allocatable :: output_agg_water__m_spm_bank_erosion(:,:,:)
        real(dp), allocatable :: output_agg_water__volume(:,:,:)
        real(dp), allocatable :: output_agg_water__j_contaminant_foam(:,:,:)
        real(dp), allocatable :: output_agg_water__j_contaminant_atmosphere(:,:,:)
        real(dp), allocatable :: output_agg_water__depth(:,:,:)
        real(dp), allocatable :: output_agg_water__flow(:,:,:)
        real(dp), allocatable :: output_agg_sediment__m_contaminant_total(:,:,:,:)
        real(dp), allocatable :: output_agg_sediment__C_contaminant_total(:,:,:,:)
        real(dp), allocatable :: output_agg_sediment__C_contaminant_layers(:,:,:,:)
        real(dp), allocatable :: output_agg_sediment__m_contaminant_buried(:,:,:,:)
        real(dp), allocatable :: output_agg_sediment__bed_area(:,:,:)
        real(dp), allocatable :: output_agg_sediment__mass(:,:,:)
    contains
        procedure, public :: init => initNetCDFAggregatedOutput
        procedure, public :: updateWater => updateWaterNetCDFAggregatedOutput
        procedure, public :: updateSediment => updateSedimentNetCDFAggregatedOutput
        procedure, public :: updateBiota => updateBiotaNetCDFAggregatedOutput
        procedure, private :: initWater => initWaterNetCDFAggregatedOutput
        procedure, private :: initSediment => initSedimentNetCDFAggregatedOutput
        procedure, private :: createDimensions => createDimensionsNetCDFAggregatedOutput
        procedure, private :: allocateVariables => allocateVariablesNetCDFAggregatedOutput
        procedure, public :: newChunk => newChunkNetCDFAggregatedOutput
        procedure, public :: finaliseChunk => finaliseChunkNetCDFAggregatedOutput
    end type

contains

    !> Initialise the NetCDF output class by creating the NetCDF file and allocating space
    !! for the output variables (if we're in write-at-end mode and it's needed)
    subroutine initNetCDFAggregatedOutput(me, env, k)
        class(NetCDFAggregatedOutput):: me
        type(Environment), target :: env
        integer :: k
        
        ! Point the Environment object to that passed in
        me%env%item => env

        ! Create a NetCDF file for this chunk
        call me%initFile()

        ! Only allocate space for output variables if we're writing the NetCDF file at the end of the chunk,
        ! otherwise the output is written directly to the NetCDF file and these variables aren't needed
        if (C%netCDFWriteMode == 'end') then
            call me%allocateVariables(k)
        end if
    end subroutine

    !> Update either the NetCDF file or the in-memory output variables on this time step.
    !! Water values are cell totals over all water bodies; concentrations are the cell's
    !! phase masses divided by its total water volume.
    subroutine updateWaterNetCDFAggregatedOutput(me, t, tInChunk, x, y)
        class(NetCDFAggregatedOutput):: me
        integer :: t, tInChunk, x, y
        type(Contaminant) :: m_contaminant
        type(Contaminant) :: j_contaminant_outflow
        type(Contaminant) :: j_contaminant_deposited
        type(Contaminant) :: j_contaminant_resuspended
        real(dp) :: m_phase(PFAS_NPHASES), C_phase(PFAS_NPHASES)
        real(dp) :: C_free, C_attached
        real(dp) :: volume, j_foam, j_air, m_spm, C_spm, depth, flow
        real(dp) :: spm_fluxes(6)
        integer :: w

        associate (cell => me%env%item%colGridCells(x,y)%item)
            if (cell%nReaches > 0) then
                m_contaminant = cell%get_m_contaminant_water()
                j_contaminant_outflow     = cell%get_j_contaminant_outflow()
                j_contaminant_deposited   = cell%get_j_contaminant_deposition()
                j_contaminant_resuspended = cell%get_j_contaminant_resuspension()
                volume = cell%getWaterVolume()
                m_phase = phase_totals(m_contaminant)
                C_phase = 0.0_dp
                C_free = 0.0_dp
                C_attached = 0.0_dp
                if (volume > C%epsilon) then
                    C_phase = m_phase / volume
                    C_free = m_phase(PFAS_AQ) / volume
                    C_attached = (m_phase(PFAS_SOL) + m_phase(PFAS_SPM)) / volume
                end if
                ! Surface losses (foam, atmosphere) summed over the cell's water bodies
                j_foam = 0.0_dp
                j_air = 0.0_dp
                do w = 1, cell%nReaches
                    if (allocated(cell%colRiverReaches(w)%item%j_contaminant_foam%c)) &
                        j_foam = j_foam + sum(cell%colRiverReaches(w)%item%j_contaminant_foam%c)
                    if (allocated(cell%colRiverReaches(w)%item%j_contaminant_atmosphere%c)) &
                        j_air = j_air + sum(cell%colRiverReaches(w)%item%j_contaminant_atmosphere%c)
                end do
                m_spm = sum(cell%get_m_spm())
                C_spm = sum(cell%get_C_spm())
                depth = cell%getWaterDepth()
                flow = cell%get_Q_outflow() / C%timeStep
                spm_fluxes = 0.0_dp
                if (C%includeSedimentFluxes) spm_fluxes = [sum(cell%get_j_spm_soilErosion()), &
                    sum(cell%get_j_spm_deposition()), sum(cell%get_j_spm_resuspension()), &
                    sum(cell%get_j_spm_inflow()), sum(cell%get_j_spm_outflow()), sum(cell%get_j_spm_bankErosion())]

                if (C%netCDFWriteMode == 'end') then
                    me%output_agg_water__m_contaminant(:, x, y, tInChunk) = m_phase
                    me%output_agg_water__C_contaminant(:, x, y, tInChunk) = C_phase
                    if (C%includeSoilStateBreakdown) then
                        me%output_agg_water__C_contaminant_free(x, y, tInChunk) = C_free
                        me%output_agg_water__C_contaminant_attached(x, y, tInChunk) = C_attached
                    end if
                    me%output_agg_water__j_contaminant_outflow(:, x, y, tInChunk) = phase_totals(j_contaminant_outflow)
                    me%output_agg_water__j_contaminant_deposited(:, x, y, tInChunk) = phase_totals(j_contaminant_deposited)
                    me%output_agg_water__j_contaminant_resuspended(:, x, y, tInChunk) = &
                        phase_totals(j_contaminant_resuspended)
                    me%output_agg_water__m_spm(x, y, tInChunk) = m_spm
                    me%output_agg_water__C_spm(x, y, tInChunk) = C_spm
                    if (C%includeSedimentFluxes) then
                        me%output_agg_water__m_spm_erosion(x, y, tInChunk) = spm_fluxes(1)
                        me%output_agg_water__m_spm_deposition(x, y, tInChunk) = spm_fluxes(2)
                        me%output_agg_water__m_spm_resuspended(x, y, tInChunk) = spm_fluxes(3)
                        me%output_agg_water__m_spm_inflow(x, y, tInChunk) = spm_fluxes(4)
                        me%output_agg_water__m_spm_outflow(x, y, tInChunk) = spm_fluxes(5)
                        me%output_agg_water__m_spm_bank_erosion(x, y, tInChunk) = spm_fluxes(6)
                    end if
                    me%output_agg_water__volume(x, y, tInChunk) = volume
                    me%output_agg_water__j_contaminant_foam(x, y, tInChunk) = j_foam
                    me%output_agg_water__j_contaminant_atmosphere(x, y, tInChunk) = j_air
                    me%output_agg_water__depth(x, y, tInChunk) = depth
                    me%output_agg_water__flow(x, y, tInChunk) = flow

                else if (C%netCDFWriteMode == 'itr') then
                    call put(me%nc__water__m_contaminant, m_phase, [1, x, y, t])
                    call put(me%nc__water__C_contaminant, C_phase, [1, x, y, t])
                    if (C%includeSoilStateBreakdown) then
                        call put(me%nc__water__C_contaminant_free, C_free, [x, y, t])
                        call put(me%nc__water__C_contaminant_attached, C_attached, [x, y, t])
                    end if
                    call put(me%nc__water__j_contaminant_outflow, phase_totals(j_contaminant_outflow), [1, x, y, t])
                    call put(me%nc__water__j_contaminant_deposited, phase_totals(j_contaminant_deposited), [1, x, y, t])
                    call put(me%nc__water__j_contaminant_resuspended, phase_totals(j_contaminant_resuspended), &
                        [1, x, y, t])
                    call put(me%nc__water__m_spm, m_spm, [x, y, t])
                    call put(me%nc__water__C_spm, C_spm, [x, y, t])
                    if (C%includeSedimentFluxes) then
                        call put(me%nc__water__m_spm_erosion, spm_fluxes(1), [x, y, t])
                        call put(me%nc__water__m_spm_deposited, spm_fluxes(2), [x, y, t])
                        call put(me%nc__water__m_spm_resuspended, spm_fluxes(3), [x, y, t])
                        call put(me%nc__water__m_spm_inflow, spm_fluxes(4), [x, y, t])
                        call put(me%nc__water__m_spm_outflow, spm_fluxes(5), [x, y, t])
                        call put(me%nc__water__m_spm_bank_erosion, spm_fluxes(6), [x, y, t])
                    end if
                    call put(me%nc__water__volume, volume, [x, y, t])
                    call put(me%nc__water__j_contaminant_foam, j_foam, [x, y, t])
                    call put(me%nc__water__j_contaminant_atmosphere, j_air, [x, y, t])
                    call put(me%nc__water__depth, depth, [x, y, t])
                    call put(me%nc__water__flow, flow, [x, y, t])
                end if
            end if
        end associate
    end subroutine

    !> Update either the NetCDF file or write to the in-memory variables for this timestep.
    !! The bed pools are per m2 of bed, so each reach's pools are multiplied by its bed
    !! area and summed over the cell; concentrations are the cell's PFAS mass divided by
    !! its dry bed sediment mass ('kg/kg') or bed porewater volume (sediment_pec_units).
    subroutine updateSedimentNetCDFAggregatedOutput(me, t, tInChunk, x, y)
        class(NetCDFAggregatedOutput) :: me
        integer :: t, tInChunk, x, y
        integer :: w, l
        type(Contaminant) :: cont
        type(Result0D) :: r
        real(dp) :: area, bed_area, bed_mass, basis
        real(dp) :: m_total(PFAS_NPHASES), m_buried(PFAS_NPHASES), C_total(PFAS_NPHASES)
        real(dp) :: m_layers_all(PFAS_NPHASES)
        real(dp) :: m_layers(C%nSedimentLayers), basis_layers(C%nSedimentLayers), C_layers(C%nSedimentLayers)
        logical :: byMass

        byMass = trim(C%sedimentPECUnits) == 'kg/kg'
        associate(cell => me%env%item%colGridCells(x,y)%item)
            if (cell%nReaches > 0) then
                m_total = 0.0_dp; m_buried = 0.0_dp; m_layers_all = 0.0_dp
                bed_area = 0.0_dp; bed_mass = 0.0_dp; basis = 0.0_dp
                m_layers = 0.0_dp; basis_layers = 0.0_dp
                do w = 1, cell%nReaches
                    associate (reach => cell%colRiverReaches(w)%item, sediment => cell%colRiverReaches(w)%item%bedSediment)
                        area = reach%bedArea
                        bed_area = bed_area + area
                        bed_mass = bed_mass + sediment%Mf_bed_all() * area
                        if (byMass) then
                            basis = basis + sediment%Mf_bed_all() * area
                        else
                            basis = basis + sum(sediment%V_w_by_layer()) * area
                        end if
                        ! Active bed = every pool except burial (layers, plus the deposit and
                        ! resuspension pools); active + buried = the bed storage of the mass balance
                        r = sediment%get_m_contaminant_total()
                        if (allocated(r%data)) then
                            select type (data => r%data)
                                type is (Contaminant); m_total = m_total + phase_totals(data) * area
                            end select
                        end if
                        r = sediment%get_m_contaminant_buried()
                        if (allocated(r%data)) then
                            select type (data => r%data)
                                type is (Contaminant)
                                    m_buried = m_buried + phase_totals(data) * area
                                    m_total = m_total - phase_totals(data) * area
                            end select
                        end if
                        r = sediment%get_m_contaminant()
                        if (allocated(r%data)) then
                            select type (data => r%data)
                                type is (Contaminant); m_layers_all = m_layers_all + phase_totals(data) * area
                            end select
                        end if
                        do l = 1, C%nSedimentLayers
                            r = sediment%get_m_contaminant_l(l)
                            if (allocated(r%data)) then
                                select type (data => r%data)
                                    type is (Contaminant); m_layers(l) = m_layers(l) + sum(phase_totals(data)) * area
                                end select
                            end if
                            if (byMass) then
                                basis_layers(l) = basis_layers(l) + sediment%colBedSedimentLayers(l)%item%M_f_layer() * area
                            else
                                basis_layers(l) = basis_layers(l) + sediment%colBedSedimentLayers(l)%item%V_w_layer() * area
                            end if
                        end do
                    end associate
                end do
                C_total = 0.0_dp
                if (basis > C%epsilon) C_total = m_layers_all / basis      ! PEC of the sediment layers
                C_layers = 0.0_dp
                where (basis_layers > C%epsilon) C_layers = m_layers / basis_layers

                if (C%netCDFWriteMode == 'end') then
                    me%output_agg_sediment__m_contaminant_total(:, x, y, tInChunk) = m_total
                    me%output_agg_sediment__m_contaminant_buried(:, x, y, tInChunk) = m_buried
                    me%output_agg_sediment__C_contaminant_total(:, x, y, tInChunk) = C_total
                    me%output_agg_sediment__C_contaminant_layers(:, x, y, tInChunk) = C_layers
                    me%output_agg_sediment__bed_area(x, y, tInChunk) = bed_area
                    me%output_agg_sediment__mass(x, y, tInChunk) = bed_mass
                else if (C%netCDFWriteMode == 'itr') then
                    call put(me%nc__sediment__m_contaminant_total, m_total, [1, x, y, t])
                    call put(me%nc__sediment__m_contaminant_buried, m_buried, [1, x, y, t])
                    call put(me%nc__sediment__C_contaminant_total, C_total, [1, x, y, t])
                    call put(me%nc__sediment__C_contaminant_layers, C_layers, [1, x, y, t])
                    call put(me%nc__sediment__bed_area, bed_area, [x, y, t])
                    call put(me%nc__sediment__mass, bed_mass, [x, y, t])
                end if
            end if
        end associate
    end subroutine

    !> Create the variables for water (aggregated: [cont_form, x, y, t])
    subroutine initWaterNetCDFAggregatedOutput(me)
        class(NetCDFAggregatedOutput) :: me

        ! Mass by contaminant form (AQ, SOL, SPM, AWI, FOAM, AIR)
        me%nc__water__m_contaminant = me%nc%setVariable('water__m_contaminant', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__m_contaminant%setAttribute('units', 'kg')
        call me%nc__water__m_contaminant%setAttribute('long_name', &
            'PFAS mass in surface water by phase (AQ,SOL,SPM,AWI,FOAM,AIR)')
        call me%nc__water__m_contaminant%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__m_contaminant%setAttribute('_FillValue', nf90_fill_double)

        ! Concentrations by form (total and – optionally – split)
        me%nc__water__C_contaminant = me%nc%setVariable('water__C_contaminant', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__C_contaminant%setAttribute('units', 'kg/m3')
        call me%nc__water__C_contaminant%setAttribute('long_name', &
            'PFAS concentration in surface water by phase (cell phase mass / cell water volume)')
        call me%nc__water__C_contaminant%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__C_contaminant%setAttribute('_FillValue', nf90_fill_double)

        if (C%includeSoilStateBreakdown) then
            me%nc__water__C_contaminant_free = me%nc%setVariable('water__C_contaminant_free', 'f64', &
                xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__C_contaminant_free%setAttribute('units', 'kg/m3')
            call me%nc__water__C_contaminant_free%setAttribute('long_name', &
                'Concentration of aqueous PFAS in surface water')
            call me%nc__water__C_contaminant_free%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__C_contaminant_free%setAttribute('_FillValue', nf90_fill_double)

            me%nc__water__C_contaminant_attached = me%nc%setVariable('water__C_contaminant_attached', 'f64', &
                xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__C_contaminant_attached%setAttribute('units', 'kg/m3')
            call me%nc__water__C_contaminant_attached%setAttribute('long_name', &
                'Concentration of particle-bound (sorbed + SPM) PFAS in surface water')
            call me%nc__water__C_contaminant_attached%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__C_contaminant_attached%setAttribute('_FillValue', nf90_fill_double)
        end if

        ! Contaminant fluxes by form
        me%nc__water__j_contaminant_outflow = me%nc%setVariable('water__j_contaminant_outflow', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_outflow%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_outflow%setAttribute('long_name', &
            'PFAS leaving the cell downstream by phase (outflow of the cell outflow reaches); positive')
        call me%nc__water__j_contaminant_outflow%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_outflow%setAttribute('_FillValue', nf90_fill_double)

        me%nc__water__j_contaminant_deposited = me%nc%setVariable('water__j_contaminant_deposited', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_deposited%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_deposited%setAttribute('long_name', &
            'PFAS deposited to bed sediment (SPM slot: settling; AQ slot: diffusion into the bed); negative = to bed')
        call me%nc__water__j_contaminant_deposited%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_deposited%setAttribute('_FillValue', nf90_fill_double)

        me%nc__water__j_contaminant_resuspended = me%nc%setVariable('water__j_contaminant_resuspended', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_resuspended%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_resuspended%setAttribute('long_name', &
            'PFAS resuspended from bed sediment (SPM slot) or diffusing out of the bed (AQ slot); positive')
        call me%nc__water__j_contaminant_resuspended%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_resuspended%setAttribute('_FillValue', nf90_fill_double)

        ! SPM state
        me%nc__water__m_spm = me%nc%setVariable('water__m_spm', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__m_spm%setAttribute('units', 'kg')
        call me%nc__water__m_spm%setAttribute('long_name', 'Mass of suspended particulate matter in surface water')
        call me%nc__water__m_spm%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__m_spm%setAttribute('_FillValue', nf90_fill_double)

        me%nc__water__C_spm = me%nc%setVariable('water__C_spm', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__C_spm%setAttribute('units', 'kg/m3')
        call me%nc__water__C_spm%setAttribute('long_name', 'Concentration of suspended particulate matter in surface water')
        call me%nc__water__C_spm%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__C_spm%setAttribute('_FillValue', nf90_fill_double)

        ! Optional SPM fluxes (use names that exist on NetCDFOutput: *_deposited*)
        if (C%includeSedimentFluxes) then
            me%nc__water__m_spm_erosion = me%nc%setVariable('water__m_spm_erosion', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_erosion%setAttribute('units', 'kg')
            call me%nc__water__m_spm_erosion%setAttribute('long_name', 'Mass of SPM eroded from soil')
            call me%nc__water__m_spm_erosion%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_erosion%setAttribute('_FillValue', nf90_fill_double)

            me%nc__water__m_spm_deposited = me%nc%setVariable('water__m_spm_deposited', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_deposited%setAttribute('units', 'kg')
            call me%nc__water__m_spm_deposited%setAttribute('long_name', 'Mass of SPM deposited to bed sediment')
            call me%nc__water__m_spm_deposited%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_deposited%setAttribute('_FillValue', nf90_fill_double)

            me%nc__water__m_spm_resuspended = me%nc%setVariable('water__m_spm_resuspended', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_resuspended%setAttribute('units', 'kg')
            call me%nc__water__m_spm_resuspended%setAttribute('long_name', 'Mass of SPM resuspended from bed sediment')
            call me%nc__water__m_spm_resuspended%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_resuspended%setAttribute('_FillValue', nf90_fill_double)

            me%nc__water__m_spm_inflow = me%nc%setVariable('water__m_spm_inflow', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_inflow%setAttribute('units', 'kg')
            call me%nc__water__m_spm_inflow%setAttribute('long_name', 'Mass of SPM inflowing from upstream')
            call me%nc__water__m_spm_inflow%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_inflow%setAttribute('_FillValue', nf90_fill_double)

            me%nc__water__m_spm_outflow = me%nc%setVariable('water__m_spm_outflow', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_outflow%setAttribute('units', 'kg')
            call me%nc__water__m_spm_outflow%setAttribute('long_name', 'Mass of SPM outflowing downstream')
            call me%nc__water__m_spm_outflow%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_outflow%setAttribute('_FillValue', nf90_fill_double)

            me%nc__water__m_spm_bank_erosion = me%nc%setVariable('water__m_spm_bank_erosion', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_bank_erosion%setAttribute('units', 'kg')
            call me%nc__water__m_spm_bank_erosion%setAttribute('long_name', 'Mass of SPM eroded from river banks')
            call me%nc__water__m_spm_bank_erosion%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_bank_erosion%setAttribute('_FillValue', nf90_fill_double)
        end if

        ! Water volume/depth/flow
        me%nc__water__volume = me%nc%setVariable('water__volume', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__volume%setAttribute('units', 'm3')
        call me%nc__water__volume%setAttribute('long_name', 'Volume of water')
        call me%nc__water__volume%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__volume%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__j_contaminant_foam = me%nc%setVariable('water__j_contaminant_foam', 'f64', &
            xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_foam%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_foam%setAttribute('long_name', &
            'PFAS exported from the water surface (air-water interface) to foam; negative = loss')
        call me%nc__water__j_contaminant_foam%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_foam%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__j_contaminant_atmosphere = me%nc%setVariable('water__j_contaminant_atmosphere', 'f64', &
            xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_atmosphere%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_atmosphere%setAttribute('long_name', &
            'PFAS lost to the atmosphere by volatilisation and sea-spray aerosol; negative = loss')
        call me%nc__water__j_contaminant_atmosphere%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_atmosphere%setAttribute('_FillValue', nf90_fill_double)

        me%nc__water__depth = me%nc%setVariable('water__depth', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__depth%setAttribute('units', 'm')
        call me%nc__water__depth%setAttribute('standard_name', 'depth')
        call me%nc__water__depth%setAttribute('long_name', 'Depth of water')
        call me%nc__water__depth%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__depth%setAttribute('_FillValue', nf90_fill_double)

        me%nc__water__flow = me%nc%setVariable('water__flow', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__flow%setAttribute('units', 'm3/s')
        call me%nc__water__flow%setAttribute('long_name', 'Discharge out of the cell')
        call me%nc__water__flow%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__flow%setAttribute('_FillValue', nf90_fill_double)
    end subroutine

    !> Create the variables for bed sediments
    subroutine initSedimentNetCDFAggregatedOutput(me)
        class(NetCDFAggregatedOutput) :: me
        me%nc__sediment__m_contaminant_total = me%nc%setVariable('sediment__m_contaminant_total', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__m_contaminant_total%setAttribute('units', 'kg')
        call me%nc__sediment__m_contaminant_total%setAttribute('long_name', &
            'PFAS mass in the active bed sediment by phase (AQ = porewater, SOL = sorbed; layers plus deposit and resuspension pools, excluding buried)')
        call me%nc__sediment__m_contaminant_total%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__m_contaminant_total%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__C_contaminant_total = me%nc%setVariable('sediment__C_contaminant_total', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__C_contaminant_total%setAttribute('units', trim(C%sedimentPECUnits))
        call me%nc__sediment__C_contaminant_total%setAttribute('long_name', &
            'PFAS concentration in the bed sediment layers by phase (per kg dry sediment, or per m3 porewater, per sediment_pec_units)')
        call me%nc__sediment__C_contaminant_total%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__C_contaminant_total%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__C_contaminant_layers = me%nc%setVariable('sediment__C_contaminant_layers', 'f64', &
            xy_first([me%sed_l_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__C_contaminant_layers%setAttribute('units', trim(C%sedimentPECUnits))
        call me%nc__sediment__C_contaminant_layers%setAttribute('long_name', &
            'Total PFAS concentration by bed sediment layer (per kg dry sediment, or per m3 porewater, per sediment_pec_units)')
        call me%nc__sediment__C_contaminant_layers%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__C_contaminant_layers%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__m_contaminant_buried = me%nc%setVariable('sediment__m_contaminant_buried', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__m_contaminant_buried%setAttribute('units', 'kg')
        call me%nc__sediment__m_contaminant_buried%setAttribute('long_name', &
            'PFAS buried below the active bed sediment, cumulative since the start of the run')
        call me%nc__sediment__m_contaminant_buried%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__m_contaminant_buried%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__bed_area = me%nc%setVariable('sediment__bed_area', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__bed_area%setAttribute('units', 'm2')
        call me%nc__sediment__bed_area%setAttribute('long_name', 'Surface area of bed sediment')
        call me%nc__sediment__bed_area%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__bed_area%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__mass = me%nc%setVariable('sediment__mass', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__mass%setAttribute('units', 'kg')
        call me%nc__sediment__mass%setAttribute('long_name', 'Mass of fine sediment in bed sediment')
        call me%nc__sediment__mass%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__mass%setAttribute('_FillValue', nf90_fill_double)
    end subroutine

    !> Create the dimensions in the NetCDF file (aggregated: no waterbody dim)
    subroutine createDimensionsNetCDFAggregatedOutput(me)
        class(NetCDFAggregatedOutput) :: me

        me%t_dim                 = me%nc%setDimension('t',          C%nTimestepsInBatch)
        me%x_dim                 = me%nc%setDimension('x',          DATASET%gridShape(1))
        me%y_dim                 = me%nc%setDimension('y',          DATASET%gridShape(2))
        me%sed_l_dim             = me%nc%setDimension('sed_l',      C%nSedimentLayers)
        me%soil_l_dim            = me%nc%setDimension('soil_l',     C%nSoilLayers)
        me%contaminant_form_dim  = me%nc%setDimension('pfas_phase', PFAS_NPHASES)
    end subroutine

    !> Allocate space for the in-memory output variables and fill with NetCDF fill value.
    !! In-memory order is (..., x, y, t); finaliseChunk reorders to the file's (x, y, ..., t).
    subroutine allocateVariablesNetCDFAggregatedOutput(me, k)
        class(NetCDFAggregatedOutput) :: me
        integer :: k
        real(dp), allocatable :: empty3DArray(:,:,:)
        real(dp), allocatable :: empty4DArray(:,:,:,:)
        integer :: nx, ny, nt

        nx  = DATASET%gridShape(1)
        ny  = DATASET%gridShape(2)
        nt  = C%batchNTimesteps(k)

        allocate(empty3DArray(nx, ny, nt))
        allocate(empty4DArray(PFAS_NPHASES, nx, ny, nt))               ! (phase,x,y,t)
        empty3DArray         = nf90_fill_double
        empty4DArray         = nf90_fill_double

        allocate(me%output_agg_water__m_contaminant,           source=empty4DArray)
        allocate(me%output_agg_water__C_contaminant,           source=empty4DArray)
        if (C%includeSoilStateBreakdown) then
            allocate(me%output_agg_water__C_contaminant_free,     source=empty3DArray)
            allocate(me%output_agg_water__C_contaminant_attached, source=empty3DArray)
        end if
        allocate(me%output_agg_water__j_contaminant_outflow,   source=empty4DArray)
        allocate(me%output_agg_water__j_contaminant_deposited, source=empty4DArray)
        allocate(me%output_agg_water__j_contaminant_resuspended, source=empty4DArray)

        allocate(me%output_agg_water__m_spm, source=empty3DArray)
        allocate(me%output_agg_water__C_spm, source=empty3DArray)
        if (C%includeSedimentFluxes) then
            allocate(me%output_agg_water__m_spm_erosion,      source=empty3DArray)
            allocate(me%output_agg_water__m_spm_deposition,   source=empty3DArray)
            allocate(me%output_agg_water__m_spm_resuspended,  source=empty3DArray)
            allocate(me%output_agg_water__m_spm_inflow,       source=empty3DArray)
            allocate(me%output_agg_water__m_spm_outflow,      source=empty3DArray)
            allocate(me%output_agg_water__m_spm_bank_erosion, source=empty3DArray)
        end if
        allocate(me%output_agg_water__volume, source=empty3DArray)
        allocate(me%output_agg_water__j_contaminant_foam, source=empty3DArray)
        allocate(me%output_agg_water__j_contaminant_atmosphere, source=empty3DArray)
        allocate(me%output_agg_water__depth,  source=empty3DArray)
        allocate(me%output_agg_water__flow,   source=empty3DArray)

        allocate(me%output_agg_sediment__m_contaminant_total, source=empty4DArray)
        allocate(me%output_agg_sediment__C_contaminant_total, source=empty4DArray)
        allocate(me%output_agg_sediment__C_contaminant_layers(1:C%nSedimentLayers, 1:nx, 1:ny, 1:nt))
        me%output_agg_sediment__C_contaminant_layers = nf90_fill_double
        allocate(me%output_agg_sediment__m_contaminant_buried, source=empty4DArray)
        allocate(me%output_agg_sediment__bed_area, source=empty3DArray)
        allocate(me%output_agg_sediment__mass,     source=empty3DArray)

        ! Grid-cell soil and biota arrays (shared with NetCDFOutput)
        call me%allocateSoilBiota(k)

        deallocate(empty3DArray, empty4DArray)
    end subroutine

    !> Reallocate output variable memory for a new chunk
    subroutine newChunkNetCDFAggregatedOutput(me, k)
        class(NetCDFAggregatedOutput) :: me
        integer :: k
        call me%allocateVariables(k)
    end subroutine

    !> Write the output variables to the NetCDF file, reordering the in-memory
    !! (..., x, y, t) arrays to the file's (x, y, ..., t) order
    subroutine finaliseChunkNetCDFAggregatedOutput(me, tStart)
        class(NetCDFAggregatedOutput) :: me
        integer :: tStart

        call me%nc__water__m_contaminant%setData(xy_first_data(me%output_agg_water__m_contaminant), start=[1,1,1,tStart])
        call me%nc__water__C_contaminant%setData(xy_first_data(me%output_agg_water__C_contaminant), start=[1,1,1,tStart])
        if (C%includeSoilStateBreakdown) then
            call me%nc__water__C_contaminant_free%setData(me%output_agg_water__C_contaminant_free, start=[1,1,tStart])
            call me%nc__water__C_contaminant_attached%setData(me%output_agg_water__C_contaminant_attached, &
                start=[1,1,tStart])
        end if
        call me%nc__water__j_contaminant_outflow%setData(xy_first_data(me%output_agg_water__j_contaminant_outflow), &
            start=[1,1,1,tStart])
        call me%nc__water__j_contaminant_deposited%setData(xy_first_data(me%output_agg_water__j_contaminant_deposited), &
            start=[1,1,1,tStart])
        call me%nc__water__j_contaminant_resuspended%setData( &
            xy_first_data(me%output_agg_water__j_contaminant_resuspended), start=[1,1,1,tStart])
        call me%nc__water__m_spm%setData(me%output_agg_water__m_spm, start=[1,1,tStart])
        call me%nc__water__C_spm%setData(me%output_agg_water__C_spm, start=[1,1,tStart])
        if (C%includeSedimentFluxes) then
            call me%nc__water__m_spm_erosion%setData(me%output_agg_water__m_spm_erosion, start=[1,1,tStart])
            call me%nc__water__m_spm_deposited%setData(me%output_agg_water__m_spm_deposition, start=[1,1,tStart])
            call me%nc__water__m_spm_resuspended%setData(me%output_agg_water__m_spm_resuspended, start=[1,1,tStart])
            call me%nc__water__m_spm_inflow%setData(me%output_agg_water__m_spm_inflow, start=[1,1,tStart])
            call me%nc__water__m_spm_outflow%setData(me%output_agg_water__m_spm_outflow, start=[1,1,tStart])
            call me%nc__water__m_spm_bank_erosion%setData(me%output_agg_water__m_spm_bank_erosion, start=[1,1,tStart])
        end if
        call me%nc__water__volume%setData(me%output_agg_water__volume, start=[1,1,tStart])
        call me%nc__water__j_contaminant_foam%setData(me%output_agg_water__j_contaminant_foam, start=[1,1,tStart])
        call me%nc__water__j_contaminant_atmosphere%setData(me%output_agg_water__j_contaminant_atmosphere, &
            start=[1,1,tStart])
        call me%nc__water__depth%setData(me%output_agg_water__depth, start=[1,1,tStart])
        call me%nc__water__flow%setData(me%output_agg_water__flow, start=[1,1,tStart])

        call me%nc__sediment__m_contaminant_total%setData(xy_first_data(me%output_agg_sediment__m_contaminant_total), &
            start=[1,1,1,tStart])
        call me%nc__sediment__C_contaminant_total%setData(xy_first_data(me%output_agg_sediment__C_contaminant_total), &
            start=[1,1,1,tStart])
        call me%nc__sediment__C_contaminant_layers%setData(xy_first_data(me%output_agg_sediment__C_contaminant_layers), &
            start=[1,1,1,tStart])
        call me%nc__sediment__m_contaminant_buried%setData(xy_first_data(me%output_agg_sediment__m_contaminant_buried), &
            start=[1,1,1,tStart])
        call me%nc__sediment__bed_area%setData(me%output_agg_sediment__bed_area, start=[1,1,tStart])
        call me%nc__sediment__mass%setData(me%output_agg_sediment__mass, start=[1,1,tStart])

        ! Grid-cell soil and biota (shared with NetCDFOutput)
        call me%writeSoilBiotaChunk(tStart)

        ! Deallocate
        if (allocated(me%output_agg_water__m_contaminant))           deallocate(me%output_agg_water__m_contaminant)
        if (allocated(me%output_agg_water__C_contaminant))           deallocate(me%output_agg_water__C_contaminant)
        if (allocated(me%output_agg_water__C_contaminant_free))      deallocate(me%output_agg_water__C_contaminant_free)
        if (allocated(me%output_agg_water__C_contaminant_attached))  deallocate(me%output_agg_water__C_contaminant_attached)
        if (allocated(me%output_agg_water__j_contaminant_outflow))   deallocate(me%output_agg_water__j_contaminant_outflow)
        if (allocated(me%output_agg_water__j_contaminant_deposited)) deallocate(me%output_agg_water__j_contaminant_deposited)
        if (allocated(me%output_agg_water__j_contaminant_resuspended)) &
            deallocate(me%output_agg_water__j_contaminant_resuspended)
        if (allocated(me%output_agg_water__m_spm))                   deallocate(me%output_agg_water__m_spm)
        if (allocated(me%output_agg_water__C_spm))                   deallocate(me%output_agg_water__C_spm)
        if (allocated(me%output_agg_water__m_spm_erosion))           deallocate(me%output_agg_water__m_spm_erosion)
        if (allocated(me%output_agg_water__m_spm_deposition))        deallocate(me%output_agg_water__m_spm_deposition)
        if (allocated(me%output_agg_water__m_spm_resuspended))       deallocate(me%output_agg_water__m_spm_resuspended)
        if (allocated(me%output_agg_water__m_spm_inflow))            deallocate(me%output_agg_water__m_spm_inflow)
        if (allocated(me%output_agg_water__m_spm_outflow))           deallocate(me%output_agg_water__m_spm_outflow)
        if (allocated(me%output_agg_water__m_spm_bank_erosion))      deallocate(me%output_agg_water__m_spm_bank_erosion)
        if (allocated(me%output_agg_water__volume))                  deallocate(me%output_agg_water__volume)
        if (allocated(me%output_agg_water__j_contaminant_foam))      deallocate(me%output_agg_water__j_contaminant_foam)
        if (allocated(me%output_agg_water__j_contaminant_atmosphere)) deallocate(me%output_agg_water__j_contaminant_atmosphere)
        if (allocated(me%output_agg_water__depth))                   deallocate(me%output_agg_water__depth)
        if (allocated(me%output_agg_water__flow))                    deallocate(me%output_agg_water__flow)
        if (allocated(me%output_agg_sediment__m_contaminant_total))  deallocate(me%output_agg_sediment__m_contaminant_total)
        if (allocated(me%output_agg_sediment__C_contaminant_total))  deallocate(me%output_agg_sediment__C_contaminant_total)
        if (allocated(me%output_agg_sediment__C_contaminant_layers)) deallocate(me%output_agg_sediment__C_contaminant_layers)
        if (allocated(me%output_agg_sediment__m_contaminant_buried)) deallocate(me%output_agg_sediment__m_contaminant_buried)
        if (allocated(me%output_agg_sediment__bed_area))             deallocate(me%output_agg_sediment__bed_area)
        if (allocated(me%output_agg_sediment__mass))                 deallocate(me%output_agg_sediment__mass)
        call me%deallocateSoilBiota()
    end subroutine

    !> Update (or store) biota output variables for this timestep (aggregated/grid-cell level).
    !! Water biota body burdens are reported per biota group and PFAS species as the mean
    !! over the cell's water bodies, weighted by their water volume (as the cell water
    !! concentrations are). Previously the last water body of the cell won, which in cells
    !! with a side channel reported zero although the main channel carried PFAS.
    subroutine updateBiotaNetCDFAggregatedOutput(me, t, tInChunk, x, y)
        class(NetCDFAggregatedOutput) :: me
        integer, intent(in) :: t, tInChunk, x, y
        integer             :: w, b, s, bidx, nSpecies
        real(dp), allocatable :: sum_active(:,:), sum_stored(:,:), sum_vol(:)
        real(dp)            :: vol

        if (.not. DATASET%hasBiota) return
        if (DATASET%nBiota < 1) return
        nSpecies = C%contaminantDim(1)
        allocate(sum_active(nSpecies, DATASET%nBiota), sum_stored(nSpecies, DATASET%nBiota), sum_vol(DATASET%nBiota))
        sum_active = 0.0_dp; sum_stored = 0.0_dp; sum_vol = 0.0_dp

        do w = 1, me%env%item%colGridCells(x,y)%item%nReaches
            associate (reach => me%env%item%colGridCells(x,y)%item%colRiverReaches(w)%item)
                vol = max(0.0_dp, reach%volume)
                do b = 1, reach%nBiota
                    bidx = reach%biotaIndices(b)
                    if (bidx < 1 .or. bidx > DATASET%nBiota) cycle
                    associate (bio => reach%biota(b))
                        if (.not. allocated(bio%C_active) .or. .not. allocated(bio%C_stored)) cycle
                        do s = 1, min(nSpecies, size(bio%C_active), size(bio%C_stored))
                            sum_active(s, bidx) = sum_active(s, bidx) + bio%C_active(s) * vol
                            sum_stored(s, bidx) = sum_stored(s, bidx) + bio%C_stored(s) * vol
                        end do
                        sum_vol(bidx) = sum_vol(bidx) + vol
                    end associate
                end do
            end associate
        end do

        do bidx = 1, DATASET%nBiota
            if (sum_vol(bidx) <= 0.0_dp) cycle
            do s = 1, nSpecies
                if (C%netCDFWriteMode == 'end') then
                    if (.not. allocated(me%output_biota__C_active)) cycle
                    me%output_biota__C_active(s, bidx, x, y, tInChunk) = sum_active(s, bidx) / sum_vol(bidx)
                    me%output_biota__C_stored(s, bidx, x, y, tInChunk) = sum_stored(s, bidx) / sum_vol(bidx)
                else if (C%netCDFWriteMode == 'itr') then
                    call put(me%nc__biota__C_active, sum_active(s, bidx) / sum_vol(bidx), [s, bidx, x, y, t])
                    call put(me%nc__biota__C_stored, sum_stored(s, bidx) / sum_vol(bidx), [s, bidx, x, y, t])
                end if
            end do
        end do
    end subroutine

end module
