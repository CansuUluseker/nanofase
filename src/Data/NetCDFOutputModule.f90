module NetCDFOutputModule
    use PFASConstantsModule, only: PFAS_AQ, PFAS_SOL, PFAS_SPM, PFAS_AWI, PFAS_FOAM, PFAS_AIR, PFAS_NPHASES
    use GlobalsModule, only: C, dp
    use UtilModule
    use mo_netcdf, only: NcDataset, NcVariable, NcDimension, nf90_fill_int, nf90_fill_double, nf90_fill_float
    use DataInputModule, only: DATASET
    use ContaminantModule, only: Contaminant  
    use ResultModule     
    use WaterBodyModule, only: WaterBody
    use EnvironmentModule
    use AbstractGridCellModule, only: AbstractGridCell
    use AbstractEnvironmentModule, only: EnvironmentPointer
    use AbstractBedSedimentModule
    use datetime_module

    implicit none

! -----------------------------------------------------------------------------
! P-FASE UPDATE:
! This module has been converted from nanoparticle free/attached/SPM-size pools
! to PFAS phase pools: AQ, SOL, SPM, AWI, FOAM and AIR. Groundwater is handled
! as an exported boundary flux, not as an internal P-FASE compartment.
!
! File layout: every variable is written with x and y as its LAST dimensions in
! the file, e.g. water__m_contaminant(t, w, pfas_phase, y, x), so that GIS tools
! (GDAL/QGIS), ncview and Panoply read each slice as a georeferenced map. The
! in-memory arrays keep their (..., x, y, t) order; xy_first (dimensions),
! xy_first_data (whole chunks) and put (single values, 'itr' mode) reorder them.
! Cells outside the model domain hold the fill value.
! -----------------------------------------------------------------------------


    !> Reorder an in-memory output chunk (..., x, y, t) to the file's dimension order
    interface xy_first_data
        module procedure xy_first_4, xy_first_5
    end interface

    !> Write one value, or one vector along the first non-spatial dimension, in 'itr' mode
    interface put
        module procedure put_scalar, put_vector
    end interface

    !> Class for outputting data to a NetCDF file
    type, public :: NetCDFOutput
        type(NcDataset)             :: nc                                   !! The NetCDF file to write to
        type(EnvironmentPointer)    :: env                                  !! Pointer to the environment, to retrieve state variables
        type(NcDimension)           :: t_dim, x_dim, y_dim, w_dim, sed_l_dim, soil_l_dim, contaminant_form_dim
        integer                     :: w_count = 1
        ! The NetCDF variables
        type(NcVariable)            :: nc__water__waterbody_type
        type(NcVariable)            :: nc__water__m_contaminant
        type(NcVariable)            :: nc__water__C_contaminant
        type(NcVariable)            :: nc__water__C_contaminant_free
        type(NcVariable)            :: nc__water__C_contaminant_attached
        type(NcVariable)            :: nc__water__j_contaminant_outflow
        type(NcVariable)            :: nc__water__j_contaminant_deposited
        type(NcVariable)            :: nc__water__j_contaminant_resuspended
        type(NcVariable)            :: nc__water__m_spm
        type(NcVariable)            :: nc__water__j_contaminant_foam
        type(NcVariable)            :: nc__water__j_contaminant_atmosphere
        type(NcVariable)            :: nc__water__C_spm
        type(NcVariable)            :: nc__water__m_spm_erosion
        type(NcVariable)            :: nc__water__m_spm_deposited
        type(NcVariable)            :: nc__water__m_spm_resuspended
        type(NcVariable)            :: nc__water__m_spm_inflow
        type(NcVariable)            :: nc__water__m_spm_outflow
        type(NcVariable)            :: nc__water__m_spm_bank_erosion
        type(NcVariable)            :: nc__water__volume
        type(NcVariable)            :: nc__water__depth
        type(NcVariable)            :: nc__water__flow
        type(NcVariable)            :: nc__sediment__m_contaminant_total
        type(NcVariable)            :: nc__sediment__C_contaminant_total
        type(NcVariable)            :: nc__sediment__C_contaminant_free
        type(NcVariable)            :: nc__sediment__C_contaminant_attached
        type(NcVariable)            :: nc__sediment__C_contaminant_layers
        type(NcVariable)            :: nc__sediment__m_contaminant_buried
        type(NcVariable)            :: nc__sediment__bed_area
        type(NcVariable)            :: nc__sediment__mass
        type(NcVariable)            :: nc__soil__land_use
        type(NcVariable)            :: nc__soil__m_contaminant_total
        type(NcVariable)            :: nc__soil__C_contaminant_total
        type(NcVariable)            :: nc__soil__C_contaminant_free
        type(NcVariable)            :: nc__soil__C_contaminant_attached
        type(NcVariable)            :: nc__soil__C_contaminant_layers
        type(NcVariable)            :: nc__soil__C_contaminant_free_layers
        type(NcVariable)            :: nc__soil__C_contaminant_attached_layers
        type(NcVariable)            :: nc__soil__m_soil_eroded
        type(NcVariable)            :: nc__soil__m_contaminant_eroded
        type(NcVariable)            :: nc__soil__m_contaminant_buried
        type(NcVariable)            :: nc__soil__bulk_density
        ! Biota output variables
        type(NcVariable)            :: nc__biota__C_active
        type(NcVariable)            :: nc__biota__C_stored

        ! Model output variables
        real(dp), allocatable       :: output_water__waterbody_type(:,:)
        real(dp), allocatable       :: output_water__m_contaminant(:,:,:,:,:)
        real(dp), allocatable       :: output_water__C_contaminant(:,:,:,:)
        real(dp), allocatable       :: output_water__C_contaminant_free(:,:,:,:)
        real(dp), allocatable       :: output_water__C_contaminant_attached(:,:,:,:)
        real(dp), allocatable       :: output_water__j_contaminant_outflow(:,:,:,:,:)
        real(dp), allocatable       :: output_water__j_contaminant_deposited(:,:,:,:,:)
        real(dp), allocatable       :: output_water__j_contaminant_resuspended(:,:,:,:,:)
        real(dp), allocatable       :: output_water__m_spm(:,:,:,:)
        real(dp), allocatable       :: output_water__j_contaminant_foam(:,:,:,:)
        real(dp), allocatable       :: output_water__j_contaminant_atmosphere(:,:,:,:)
        real(dp), allocatable       :: output_water__C_spm(:,:,:,:)
        real(dp), allocatable       :: output_water__m_spm_erosion(:,:,:,:)
        real(dp), allocatable       :: output_water__m_spm_deposition(:,:,:,:)
        real(dp), allocatable       :: output_water__m_spm_resuspended(:,:,:,:)
        real(dp), allocatable       :: output_water__m_spm_inflow(:,:,:,:)
        real(dp), allocatable       :: output_water__m_spm_outflow(:,:,:,:)
        real(dp), allocatable       :: output_water__m_spm_bank_erosion(:,:,:,:)
        real(dp), allocatable       :: output_water__volume(:,:,:,:)
        real(dp), allocatable       :: output_water__depth(:,:,:,:)
        real(dp), allocatable       :: output_water__flow(:,:,:,:)
        real(dp), allocatable       :: output_sediment__m_contaminant_total(:,:,:,:,:)
        real(dp), allocatable       :: output_sediment__C_contaminant_total(:,:,:,:)
        real(dp), allocatable       :: output_sediment__C_contaminant_free(:,:,:,:)
        real(dp), allocatable       :: output_sediment__C_contaminant_attached(:,:,:,:)
        real(dp), allocatable       :: output_sediment__C_contaminant_layers(:,:,:,:,:)
        real(dp), allocatable       :: output_sediment__m_contaminant_buried(:,:,:,:,:)
        real(dp), allocatable       :: output_sediment__bed_area(:,:,:,:)
        real(dp), allocatable       :: output_sediment__mass(:,:,:,:)
        real(dp), allocatable       :: output_soil__land_use(:,:)
        real(dp), allocatable       :: output_soil__m_contaminant_total(:,:,:,:)
        real(dp), allocatable       :: output_soil__C_contaminant_total(:,:,:)
        real(dp), allocatable       :: output_soil__C_contaminant_free(:,:,:)
        real(dp), allocatable       :: output_soil__C_contaminant_attached(:,:,:)
        real(dp), allocatable       :: output_soil__C_contaminant_layers(:,:,:,:)
        real(dp), allocatable       :: output_soil__C_contaminant_free_layers(:,:,:,:)
        real(dp), allocatable       :: output_soil__C_contaminant_attached_layers(:,:,:,:)
        real(dp), allocatable       :: output_soil__m_soil_eroded(:,:,:)
        real(dp), allocatable       :: output_soil__m_contaminant_eroded(:,:,:,:)
        real(dp), allocatable       :: output_soil__m_contaminant_buried(:,:,:,:)
        real(dp), allocatable       :: output_soil__bulk_density(:,:)
        ! Biota in-memory arrays: dim1=species, dim2=biota_index, dim3=x, dim4=y, dim5=t
        real(dp), allocatable       :: output_biota__C_active(:,:,:,:,:)
        real(dp), allocatable       :: output_biota__C_stored(:,:,:,:,:)
        
    contains
        procedure, public   :: init => initNetCDFOutput
        procedure, public   :: updateWater => updateWaterNetCDFOutput
        procedure, public   :: updateSediment => updateSedimentNetCDFOutput
        procedure, public   :: updateSoil => updateSoilNetCDFOutput
        procedure, public   :: updateBiota => updateBiotaNetCDFOutput
        procedure, public   :: initFile => initFileNetCDFOutput
        procedure, private  :: initWater => initWaterNetCDFOutput
        procedure, private  :: initSediment => initSedimentNetCDFOutput
        procedure, public   :: initSoil => initSoilNetCDFOutput
        procedure, private  :: initBiota => initBiotaNetCDFOutput
        procedure, private  :: createDimensions => createDimensionsNetCDFOutput
        procedure, private  :: allocateVariables => allocateVariablesNetCDFOutput
        procedure, private  :: getMaxReaches
        procedure, public   :: newChunk => newChunkNetCDFOutput
        procedure, public   :: finaliseChunk => finaliseChunkNetCDFOutput
        procedure, public   :: writeSoilBiotaChunk => writeSoilBiotaChunkNetCDFOutput
        procedure, public   :: deallocateSoilBiota => deallocateSoilBiotaNetCDFOutput
        procedure, public   :: allocateSoilBiota => allocateSoilBiotaNetCDFOutput
        procedure, public   :: close => closeNetCDFOutput
    end type

  contains

    ! small helper to compute the maximum number of reaches across the grid
    ! (used to size the 'w' dimension dynamically)
    integer function getMaxReaches(me) result(nw)
        class(NetCDFOutput), intent(in) :: me
        integer :: ix, iy
        nw = 1
        do iy = 1, size(me%env%item%colGridCells, 2)
            do ix = 1, size(me%env%item%colGridCells, 1)
                nw = max(nw, me%env%item%colGridCells(ix,iy)%item%nReaches)
            end do
        end do
    end function getMaxReaches

    !> Initialise the NetCDF output class by creating the NetCDF file and allocating space
    !! for the output variables (if we're in write-at-end mode and it's needed)
    subroutine initNetCDFOutput(me, env, k)
        class(NetCDFOutput)         :: me           !! This NetCDFOutput class
        type(Environment), target   :: env
        integer                     :: k            !! Chunk index
        
        ! Point the Environment object to that passed in
        me%env%item => env

        ! Size the 'w' (waterbody) dimension to the largest number of reaches in any grid cell.
        ! This must happen before initFile/allocateVariables, both of which use w_count.
        me%w_count = me%getMaxReaches()

        ! Create a NetCDF file for this chunk
        call me%initFile()
        ! Only allocate space for output variables if we're writing the NetCDF file at the end of the chunk,
        ! otherwise the output is written directly to the NetCDF file and these variables aren't needed
        if (C%netCDFWriteMode == 'end') then
            call me%allocateVariables(k)
        end if
    end subroutine

    !> Update either the NetCDF file or the in-memory output variables on this time step
    subroutine updateWaterNetCDFOutput(me, t, tInChunk, x, y)
        class(NetCDFOutput) :: me
        integer             :: t, tInChunk, x, y, w
        type(Contaminant)   :: cont, j_cont_outflow, j_cont_deposited, j_cont_resuspended
        real(dp)            :: C_total, C_dissolved, C_attached
        type(Result)        :: r_create
        type(Result0D)      :: r
        character(len=256)  :: tr

        tr = "NetCDFOutputModule%updateWater"

        do w = 1, me%env%item%colGridCells(x,y)%item%nReaches
        
            ! Guard: make sure 'w' fits the allocated 2nd dimension
            if (C%netCDFWriteMode == 'end') then
                if (allocated(me%output_water__m_contaminant)) then
                    if (w > ubound(me%output_water__m_contaminant, 2)) then
                        stop "updateWaterNetCDFOutput: w index exceeds allocated dimension"
                    end if
                end if
            else
                ! Optional: in iterative mode, check against the configured w-count
                if (w > max(1, me%w_count)) then
                    stop "updateWaterNetCDFOutput (itr): w index exceeds w_count"
                end if
            end if   

            associate(reach => me%env%item%colGridCells(x,y)%item%colRiverReaches(w)%item)

                ! temp objects
                r_create = cont%create();           if (r_create%hasCriticalError()) return
                r_create = j_cont_outflow%create(); if (r_create%hasCriticalError()) return
                r_create = j_cont_deposited%create(); if (r_create%hasCriticalError()) return
                r_create = j_cont_resuspended%create(); if (r_create%hasCriticalError()) return

                ! concentrations
                cont = reach%get_m_contaminant()
                r = cont%getConcentration(reach%volume); if (r%hasCriticalError()) then
                    call cont%finalise(); call j_cont_outflow%finalise()
                    call j_cont_deposited%finalise(); call j_cont_resuspended%finalise()
                    return
                end if
                if (.not. allocated(r%data)) then
                    call cont%finalise(); call j_cont_outflow%finalise()
                    call j_cont_deposited%finalise(); call j_cont_resuspended%finalise()
                    return
                end if
                C_total     = r%getDataAsRealDP()
                C_dissolved = merge(sum(cont%c(:,:,PFAS_AQ)) / reach%volume, 0.0_dp, reach%volume > C%epsilon)

                ! fluxes
                j_cont_outflow    = reach%j_contaminant_outflow
                j_cont_deposited  = reach%j_contaminant_deposition
                j_cont_resuspended= reach%j_contaminant_resuspension

                C_attached = merge(sum(cont%get_phase(PFAS_SPM)) / reach%volume, 0.0_dp, reach%volume > C%epsilon)
                if (C%netCDFWriteMode == 'end') then
                    ! Every PFAS phase, in pfas_phase order (AQ, SOL, SPM, AWI, FOAM, AIR)
                    me%output_water__m_contaminant(:,w,x,y,tInChunk) = phase_totals(cont)
                    me%output_water__C_contaminant(w,x,y,tInChunk)        = C_total
                    me%output_water__C_contaminant_free(w,x,y,tInChunk)   = C_dissolved
                    ! Particle-bound PFAS in the water column is the SPM-sorbed slot
                    me%output_water__C_contaminant_attached(w,x,y,tInChunk) = C_attached
                    me%output_water__j_contaminant_outflow(:,w,x,y,tInChunk) = phase_totals(j_cont_outflow)
                    me%output_water__j_contaminant_deposited(:,w,x,y,tInChunk) = phase_totals(j_cont_deposited)
                    me%output_water__j_contaminant_resuspended(:,w,x,y,tInChunk) = phase_totals(j_cont_resuspended)

                    me%output_water__m_spm(w,x,y,tInChunk) = sum(reach%m_spm)
                    me%output_water__j_contaminant_foam(w,x,y,tInChunk) = total_or_zero(reach%j_contaminant_foam)
                    me%output_water__j_contaminant_atmosphere(w,x,y,tInChunk) = &
                        total_or_zero(reach%j_contaminant_atmosphere)
                    me%output_water__C_spm(w,x,y,tInChunk) = sum(reach%C_spm)

                    if (C%includeSedimentFluxes) then
                        me%output_water__m_spm_erosion(w,x,y,tInChunk)    = sum(reach%j_spm%soilErosion)
                        me%output_water__m_spm_deposition(w,x,y,tInChunk) = sum(reach%j_spm%deposition)
                        me%output_water__m_spm_resuspended(w,x,y,tInChunk)= sum(reach%j_spm%resuspension)
                        me%output_water__m_spm_inflow(w,x,y,tInChunk)     = sum(reach%j_spm%inflow)
                        me%output_water__m_spm_outflow(w,x,y,tInChunk)    = sum(reach%j_spm%outflow)
                        me%output_water__m_spm_bank_erosion(w,x,y,tInChunk)= sum(reach%j_spm%bankErosion)
                    end if

                    me%output_water__volume(w,x,y,tInChunk) = reach%volume
                    me%output_water__depth(w,x,y,tInChunk)  = divideCheckZero(reach%volume, reach%bedArea)
                    me%output_water__flow(w,x,y,tInChunk)   = reach%Q%outflow / C%timeStep

                else if (C%netCDFWriteMode == 'itr') then
                    call put(me%nc__water__m_contaminant, phase_totals(cont), [1, w, x, y, t])
                    call put(me%nc__water__C_contaminant, C_total, [w, x, y, t])
                    call put(me%nc__water__C_contaminant_free, C_dissolved, [w, x, y, t])
                    call put(me%nc__water__C_contaminant_attached, C_attached, [w, x, y, t])
                    call put(me%nc__water__j_contaminant_outflow, phase_totals(j_cont_outflow), [1, w, x, y, t])
                    call put(me%nc__water__j_contaminant_deposited, phase_totals(j_cont_deposited), [1, w, x, y, t])
                    call put(me%nc__water__j_contaminant_resuspended, phase_totals(j_cont_resuspended), [1, w, x, y, t])
                    call put(me%nc__water__m_spm, sum(reach%m_spm), [w, x, y, t])
                    call put(me%nc__water__j_contaminant_foam, total_or_zero(reach%j_contaminant_foam), [w, x, y, t])
                    call put(me%nc__water__j_contaminant_atmosphere, total_or_zero(reach%j_contaminant_atmosphere), &
                        [w, x, y, t])
                    call put(me%nc__water__C_spm, sum(reach%C_spm), [w, x, y, t])
                    if (C%includeSedimentFluxes) then
                        call put(me%nc__water__m_spm_erosion,      sum(reach%j_spm%soilErosion),  [w, x, y, t])
                        call put(me%nc__water__m_spm_deposited,    sum(reach%j_spm%deposition),   [w, x, y, t])
                        call put(me%nc__water__m_spm_resuspended,  sum(reach%j_spm%resuspension), [w, x, y, t])
                        call put(me%nc__water__m_spm_inflow,       sum(reach%j_spm%inflow),       [w, x, y, t])
                        call put(me%nc__water__m_spm_outflow,      sum(reach%j_spm%outflow),      [w, x, y, t])
                        call put(me%nc__water__m_spm_bank_erosion, sum(reach%j_spm%bankErosion),  [w, x, y, t])
                    end if
                    call put(me%nc__water__volume, reach%volume, [w, x, y, t])
                    call put(me%nc__water__depth, divideCheckZero(reach%volume, reach%bedArea), [w, x, y, t])
                    call put(me%nc__water__flow, reach%Q%outflow / C%timeStep, [w, x, y, t])
                end if

                call cont%finalise()
                call j_cont_outflow%finalise()
                call j_cont_deposited%finalise()
                call j_cont_resuspended%finalise()
            end associate
        end do
    end subroutine

    !> Update either the NetCDF file or write to the in-memory variables for this timestep.
    !! Bed pools are per unit bed area, so masses are multiplied by the bed area [kg].
    !! Concentrations follow sediment_pec_units: 'kg/kg' = per kg of dry bed sediment
    !! (as in the CSV output), otherwise per m3 of porewater.
    subroutine updateSedimentNetCDFOutput(me, t, tInChunk, x, y)
        class(NetCDFOutput) :: me               !! This NetCDFOutput instance
        integer             :: t                !! Current timestep in batch
        integer             :: tInChunk         !! Current timestep in chunk
        integer             :: x, y             !! Grid cell indices
        integer             :: w                !! Waterbody index
        integer             :: l                !! Sediment layer index
        type(Contaminant)   :: cont, cont_buried, layer_cont
        real(dp)            :: C_total, C_free, C_attached, basis, area
        real(dp)            :: C_contaminant_layers(C%nSedimentLayers)
        real(dp)            :: m_active(PFAS_NPHASES)
        type(Result0D)      :: r
        character(len=256)  :: tr

        tr = "NetCDFOutputModule%updateSediment"

        do w = 1, me%env%item%colGridCells(x,y)%item%nReaches
            if (C%netCDFWriteMode == 'end') then
                if (w > ubound(me%output_sediment__m_contaminant_total, 2)) &
                    stop "updateSedimentNetCDFOutput: w index exceeds allocated dimension"
            else if (w > max(1, me%w_count)) then
                stop "updateSedimentNetCDFOutput (itr): w index exceeds w_count"
            end if

            associate(reach => me%env%item%colGridCells(x,y)%item%colRiverReaches(w)%item, &
                      sediment => me%env%item%colGridCells(x,y)%item%colRiverReaches(w)%item%bedSediment)
                area = reach%bedArea

                ! Total (all layers) and buried PFAS, per unit bed area [kg/m2]
                r = sediment%get_m_contaminant()
                if (r%hasCriticalError() .or. .not. allocated(r%data)) then
                    call r%addToTrace(tr); return
                end if
                select type (data => r%data)
                    type is (Contaminant); cont = data
                    class default; return
                end select
                r = sediment%get_m_contaminant_buried()
                if (r%hasCriticalError() .or. .not. allocated(r%data)) then
                    call r%addToTrace(tr); return
                end if
                select type (data => r%data)
                    type is (Contaminant); cont_buried = data
                    class default; return
                end select
                ! Active bed = every pool except burial; active + buried = the mass-balance bed storage
                r = sediment%get_m_contaminant_total()
                if (r%hasCriticalError() .or. .not. allocated(r%data)) then
                    call r%addToTrace(tr); return
                end if
                select type (data => r%data)
                    type is (Contaminant); m_active = phase_totals(data) - phase_totals(cont_buried)
                    class default; return
                end select

                ! Concentration basis (per unit area, like the pools)
                if (trim(C%sedimentPECUnits) == 'kg/kg') then
                    basis = sediment%Mf_bed_all()
                else
                    basis = sum(sediment%V_w_by_layer())
                end if
                C_total = 0.0_dp; C_free = 0.0_dp; C_attached = 0.0_dp
                if (basis > C%epsilon) then
                    C_total = total_or_zero(cont) / basis
                    C_free = sum(cont%get_phase(PFAS_AQ)) / basis
                    C_attached = sum(cont%get_phase(PFAS_SOL)) / basis
                end if
                do l = 1, C%nSedimentLayers
                    C_contaminant_layers(l) = 0.0_dp
                    r = sediment%get_m_contaminant_l(l)
                    if (r%hasCriticalError() .or. .not. allocated(r%data)) cycle
                    select type (data => r%data)
                        type is (Contaminant); layer_cont = data
                        class default; cycle
                    end select
                    if (trim(C%sedimentPECUnits) == 'kg/kg') then
                        basis = sediment%colBedSedimentLayers(l)%item%M_f_layer()
                    else
                        basis = sediment%colBedSedimentLayers(l)%item%V_w_layer()
                    end if
                    if (basis > C%epsilon) C_contaminant_layers(l) = total_or_zero(layer_cont) / basis
                end do

                if (C%netCDFWriteMode == 'end') then
                    me%output_sediment__m_contaminant_total(:,w,x,y,tInChunk) = m_active * area
                    me%output_sediment__C_contaminant_total(w,x,y,tInChunk) = C_total
                    me%output_sediment__C_contaminant_free(w,x,y,tInChunk) = C_free
                    me%output_sediment__C_contaminant_attached(w,x,y,tInChunk) = C_attached
                    me%output_sediment__C_contaminant_layers(:, w, x, y, tInChunk) = C_contaminant_layers
                    me%output_sediment__m_contaminant_buried(:,w,x,y,tInChunk) = phase_totals(cont_buried) * area
                    me%output_sediment__bed_area(w,x,y,tInChunk) = area
                    me%output_sediment__mass(w,x,y,tInChunk) = sediment%Mf_bed_all() * area
                else if (C%netCDFWriteMode == 'itr') then
                    call put(me%nc__sediment__m_contaminant_total, m_active * area, [1, w, x, y, t])
                    call put(me%nc__sediment__C_contaminant_total, C_total, [w, x, y, t])
                    call put(me%nc__sediment__C_contaminant_free, C_free, [w, x, y, t])
                    call put(me%nc__sediment__C_contaminant_attached, C_attached, [w, x, y, t])
                    call put(me%nc__sediment__C_contaminant_layers, C_contaminant_layers, [1, w, x, y, t])
                    call put(me%nc__sediment__m_contaminant_buried, phase_totals(cont_buried) * area, [1, w, x, y, t])
                    call put(me%nc__sediment__bed_area, area, [w, x, y, t])
                    call put(me%nc__sediment__mass, sediment%Mf_bed_all() * area, [w, x, y, t])
                end if
            end associate
        end do
    end subroutine

    !> Update either the NetCDF file or the in-memory output variables on this time step.
    !! Concentrations follow soil_pec_units: 'kg/kg' = per kg of dry soil (as in the
    !! CSV output), otherwise per m3 of bulk soil.
    subroutine updateSoilNetCDFOutput(me, t, tInChunk, x, y)
        class(NetCDFOutput) :: me
        integer             :: t, tInChunk, x, y
        integer             :: p, l
        type(Contaminant)   :: cont
        real(dp)            :: basis, layer_basis, C_total, C_free, C_attached
        real(dp)            :: C_contaminant_layers(C%nSoilLayers)
        real(dp)            :: C_contaminant_free_layers(C%nSoilLayers)
        real(dp)            :: C_contaminant_attached_layers(C%nSoilLayers)
        real(dp)            :: eroded(2)
        logical             :: byMass

        byMass = trim(C%soilPECUnits) == 'kg/kg'
        do p = 1, me%env%item%colGridCells(x,y)%item%nSoilProfiles
            associate(profile => me%env%item%colGridCells(x,y)%item%colSoilProfiles(p)%item)
                cont = profile%get_m_contaminant()
                basis = 0.0_dp
                do l = 1, C%nSoilLayers
                    associate (layer => profile%colSoilLayers(l)%item)
                        layer_basis = layer%volume
                        if (byMass) layer_basis = layer%volume * profile%bulkDensity
                        basis = basis + layer_basis
                        C_contaminant_layers(l) = 0.0_dp
                        C_contaminant_free_layers(l) = 0.0_dp
                        C_contaminant_attached_layers(l) = 0.0_dp
                        if (layer_basis > C%epsilon) then
                            C_contaminant_layers(l) = total_or_zero(layer%m_contaminant) / layer_basis
                            C_contaminant_free_layers(l) = sum(layer%m_contaminant%get_phase(PFAS_AQ)) / layer_basis
                            C_contaminant_attached_layers(l) = sum(layer%m_contaminant%get_phase(PFAS_SOL)) / layer_basis
                        end if
                    end associate
                end do
                C_total = 0.0_dp; C_free = 0.0_dp; C_attached = 0.0_dp
                if (basis > C%epsilon) then
                    C_total = total_or_zero(cont) / basis
                    C_free = sum(cont%get_phase(PFAS_AQ)) / basis
                    C_attached = sum(cont%get_phase(PFAS_SOL)) / basis
                end if
                ! Eroded PFAS: (dissolved, sorbed); the eroded package carries soil-sorbed PFAS
                eroded = 0.0_dp
                if (allocated(profile%m_contaminant_eroded%c)) eroded = &
                    [sum(profile%m_contaminant_eroded%c(:,:,PFAS_AQ)), sum(profile%m_contaminant_eroded%c(:,:,PFAS_SOL))]

                if (C%netCDFWriteMode == 'end') then
                    me%output_soil__m_contaminant_total(:, x, y, tInChunk) = phase_totals(cont)
                    me%output_soil__C_contaminant_total(x, y, tInChunk) = C_total
                    if (C%includeSoilStateBreakdown) then
                        me%output_soil__C_contaminant_free(x, y, tInChunk) = C_free
                        me%output_soil__C_contaminant_attached(x, y, tInChunk) = C_attached
                        me%output_soil__C_contaminant_free_layers(:, x, y, tInChunk) = C_contaminant_free_layers
                        me%output_soil__C_contaminant_attached_layers(:, x, y, tInChunk) = C_contaminant_attached_layers
                    end if
                    if (C%includeSoilLayerBreakdown) &
                        me%output_soil__C_contaminant_layers(:, x, y, tInChunk) = C_contaminant_layers
                    if (C%includeSoilErosionYields) then
                        me%output_soil__m_soil_eroded(x, y, tInChunk) = sum(profile%erodedSediment) * profile%area
                        me%output_soil__m_contaminant_eroded(:, x, y, tInChunk) = eroded
                    end if
                    me%output_soil__m_contaminant_buried(:, x, y, tInChunk) = phase_totals(profile%m_contaminant_buried)
                else if (C%netCDFWriteMode == 'itr') then
                    call put(me%nc__soil__m_contaminant_total, phase_totals(cont), [1, x, y, t])
                    call put(me%nc__soil__C_contaminant_total, C_total, [x, y, t])
                    if (C%includeSoilStateBreakdown) then
                        call put(me%nc__soil__C_contaminant_free, C_free, [x, y, t])
                        call put(me%nc__soil__C_contaminant_attached, C_attached, [x, y, t])
                        call put(me%nc__soil__C_contaminant_free_layers, C_contaminant_free_layers, [1, x, y, t])
                        call put(me%nc__soil__C_contaminant_attached_layers, C_contaminant_attached_layers, [1, x, y, t])
                    end if
                    if (C%includeSoilLayerBreakdown) &
                        call put(me%nc__soil__C_contaminant_layers, C_contaminant_layers, [1, x, y, t])
                    if (C%includeSoilErosionYields) then
                        call put(me%nc__soil__m_soil_eroded, sum(profile%erodedSediment) * profile%area, [x, y, t])
                        call put(me%nc__soil__m_contaminant_eroded, eroded, [1, x, y, t])
                    end if
                    call put(me%nc__soil__m_contaminant_buried, phase_totals(profile%m_contaminant_buried), [1, x, y, t])
                end if
            end associate
        end do
    end subroutine

    !> Create the NetCDF file and fill with variables and their attributes
    subroutine initFileNetCDFOutput(me)
        class(NetCDFOutput) :: me
        type(datetime)      :: simDatetime
        type(NcVariable)    :: var
        integer             :: i
        integer             :: t(C%nTimestepsInBatch)
        integer             :: waterbodyType(DATASET%gridShape(1), DATASET%gridShape(2))

        ! Create file + metadata (unchanged) ...
        me%nc = NcDataset(trim(C%outputPath)//'output'//trim(C%outputHash)//'.nc', 'w')

        call me%nc%setAttribute('title', trim('FASE model output data: '//trim(C%runDescription)))
        call me%nc%setAttribute('source', trim('FASE model v'//trim(C%modelVersion)// &
                                    ': https://github.com/nerc-ceh/nanofase/tree/'//trim(C%modelVersion)))
        simDatetime = simDatetime%now()
        call me%nc%setAttribute('history', trim(simDatetime%isoformat()// &
                                    ' - model run completed'))

        ! Encourage xarray to treat the CRS as a coordinate (unchanged) ...
        call me%nc%setAttribute('coordinates', 'spatial_ref')

        ! CRS variable (unchanged, but attribute strings trimmed)
        var = me%nc%setVariable('spatial_ref', 'i32')
        call var%setAttribute('spatial_ref', trim(DATASET%crsWKT))
        call var%setAttribute('crs_wkt', trim(DATASET%crsWKT))
        call var%setAttribute('epsg_code', DATASET%epsgCode)

        ! --- IMPORTANT ---
        ! Dynamic dispatch: this calls the *derived* createDimensions()
        call me%createDimensions()

        ! Record time dimension (unchanged; with trim)
        var = me%nc%setVariable('t', 'i32', [me%t_dim])
        call var%setAttribute('units', trim('seconds since '//C%batchStartDate%isoformat()))
        call var%setAttribute('standard_name', 'time')
        call var%setAttribute('calendar', 'gregorian')
        do i = 1, C%nTimeStepsInBatch
            t(i) = i * C%timeStep
        end do
        call var%setData(t)

        ! x, y coordinates (unchanged; trim attributes)
        var = me%nc%setVariable('x', 'i32', xy_first([me%x_dim]))
        call var%setAttribute('units', 'm')
        call var%setAttribute('standard_name', 'projection_x_coordinate')
        call var%setAttribute('axis', 'X')
        call var%setData(DATASET%x)

        var = me%nc%setVariable('y', 'i32', [me%y_dim])
        call var%setAttribute('units', 'm')
        call var%setAttribute('standard_name', 'projection_y_coordinate')
        call var%setAttribute('axis', 'Y')
        call var%setData(DATASET%y)

        ! Waterbody type (unchanged; grid_mapping string trimmed)
        where (DATASET%isEstuary .and. .not. DATASET%gridMask .and. DATASET%nWaterbodies > 0)
            waterbodyType = 2
        elsewhere (.not. DATASET%isEstuary .and. .not. DATASET%gridMask .and. DATASET%nWaterbodies > 0)
            waterbodyType = 1
        elsewhere (.not. DATASET%gridMask)
            waterbodyType = 0
        elsewhere
            waterbodyType = nf90_fill_int      ! outside the model domain
        end where

        me%nc__water__waterbody_type = me%nc%setVariable('water__waterbody_type', 'i32', xy_first([me%x_dim, me%y_dim]))
        call me%nc__water__waterbody_type%setAttribute('long_name', 'waterbody type (0 land, 1 river, 2 estuary)')
        call me%nc__water__waterbody_type%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__waterbody_type%setAttribute('_FillValue', nf90_fill_int)
        call me%nc__water__waterbody_type%setData(waterbodyType)

        ! --- IMPORTANT ---
        ! Virtual calls: the derived (aggregated) overrides will run here.
        call me%initWater()
        call me%initSediment()
        call me%initSoil()
        if (DATASET%hasBiota) call me%initBiota()
    end subroutine

    !> Create the variables for water
    subroutine initWaterNetCDFOutput(me)
        class(NetCDFOutput) :: me

        me%contaminant_form_dim = me%nc%setDimension('pfas_phase', PFAS_NPHASES)
        me%nc__water__m_contaminant = me%nc%setVariable('water__m_contaminant', 'f64', &
            xy_first([me%contaminant_form_dim, me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__m_contaminant%setAttribute('units', 'kg')
        call me%nc__water__m_contaminant%setAttribute &
        ('long_name', 'PFAS mass in surface water by phase (AQ,SOL,SPM,AWI,FOAM,AIR)')
        call me%nc__water__m_contaminant%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__m_contaminant%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__C_contaminant = me%nc%setVariable('water__C_contaminant', 'f64', &
            xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__C_contaminant%setAttribute('units', 'kg/m3')
        call me%nc__water__C_contaminant%setAttribute('long_name', 'Total concentration of contaminant in surface water')
        call me%nc__water__C_contaminant%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__C_contaminant%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__C_contaminant_free = me%nc%setVariable('water__C_contaminant_free', 'f64', &
            xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__C_contaminant_free%setAttribute('units', 'kg/m3')
        call me%nc__water__C_contaminant_free%setAttribute('long_name', &
        'Concentration of aqueous PFAS in surface water')
        call me%nc__water__C_contaminant_free%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__C_contaminant_free%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__C_contaminant_attached = me%nc%setVariable('water__C_contaminant_attached', 'f64', &
            xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__C_contaminant_attached%setAttribute('units', 'kg/m3')
        call me%nc__water__C_contaminant_attached%setAttribute('long_name', &
        'Concentration of solid/sorbed PFAS in surface water')
        call me%nc__water__C_contaminant_attached%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__C_contaminant_attached%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__j_contaminant_outflow = me%nc%setVariable('water__j_contaminant_outflow', 'f64', &
            xy_first([me%contaminant_form_dim, me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_outflow%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_outflow%setAttribute('long_name', &
        'Mass of contaminant outflowing downstream')
        call me%nc__water__j_contaminant_outflow%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_outflow%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__j_contaminant_deposited = me%nc%setVariable('water__j_contaminant_deposited', 'f64', &
            xy_first([me%contaminant_form_dim, me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_deposited%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_deposited%setAttribute('long_name', &
        'PFAS deposited to bed sediment (SPM slot: settling; AQ slot: diffusion into the bed); negative = to bed')
        call me%nc__water__j_contaminant_deposited%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_deposited%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__j_contaminant_resuspended = me%nc%setVariable('water__j_contaminant_resuspended', 'f64', &
            xy_first([me%contaminant_form_dim, me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_resuspended%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_resuspended%setAttribute('long_name', &
        'Mass of contaminant resuspended from bed sediment')
        call me%nc__water__j_contaminant_resuspended%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_resuspended%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__m_spm = me%nc%setVariable('water__m_spm', 'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__m_spm%setAttribute('units', 'kg')
        call me%nc__water__m_spm%setAttribute('long_name', &
        'Mass of suspended particulate matter in surface water')
        call me%nc__water__m_spm%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__m_spm%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__j_contaminant_foam = me%nc%setVariable('water__j_contaminant_foam', 'f64', &
            xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_foam%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_foam%setAttribute('long_name', &
            'PFAS exported from the water surface (air-water interface) to foam; negative = loss')
        call me%nc__water__j_contaminant_foam%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_foam%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__j_contaminant_atmosphere = me%nc%setVariable('water__j_contaminant_atmosphere', 'f64', &
            xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__j_contaminant_atmosphere%setAttribute('units', 'kg/timestep')
        call me%nc__water__j_contaminant_atmosphere%setAttribute('long_name', &
            'PFAS lost to the atmosphere by volatilisation and sea-spray aerosol; negative = loss')
        call me%nc__water__j_contaminant_atmosphere%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__j_contaminant_atmosphere%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__C_spm = me%nc%setVariable('water__C_spm', 'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__C_spm%setAttribute('units', 'kg/m3')
        call me%nc__water__C_spm%setAttribute('long_name', &
        'Concentration of suspended particulate matter in surface water')
        call me%nc__water__C_spm%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__C_spm%setAttribute('_FillValue', nf90_fill_double)
        if (C%includeSedimentFluxes) then
            me%nc__water__m_spm_erosion = me%nc%setVariable('water__m_spm_erosion', &
            'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_erosion%setAttribute('units', 'kg')
            call me%nc__water__m_spm_erosion%setAttribute('long_name', &
            'Mass of suspended particulate matter from soil erosion')
            call me%nc__water__m_spm_erosion%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_erosion%setAttribute('_FillValue', nf90_fill_double)
            me%nc__water__m_spm_deposited = me%nc%setVariable('water__m_spm_deposited', &
            'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_deposited%setAttribute('units', 'kg')
            call me%nc__water__m_spm_deposited%setAttribute('long_name', &
            'Mass of suspended particulate matter deposited to bed sediment')
            call me%nc__water__m_spm_deposited%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_deposited%setAttribute('_FillValue', nf90_fill_double)
            me%nc__water__m_spm_resuspended = me%nc%setVariable('water__m_spm_resuspended', &
            'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_resuspended%setAttribute('units', 'kg')
            call me%nc__water__m_spm_resuspended%setAttribute('long_name', &
            'Mass of suspended particulate matter resuspended from bed sediment')
            call me%nc__water__m_spm_resuspended%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_resuspended%setAttribute('_FillValue', nf90_fill_double)
            me%nc__water__m_spm_inflow = me%nc%setVariable('water__m_spm_inflow', &
            'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_inflow%setAttribute('units', 'kg')
            call me%nc__water__m_spm_inflow%setAttribute('long_name', &
            'Mass of suspended particulate matter inflowing from upstream')
            call me%nc__water__m_spm_inflow%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_inflow%setAttribute('_FillValue', nf90_fill_double)
            me%nc__water__m_spm_outflow = me%nc%setVariable('water__m_spm_outflow', &
            'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_outflow%setAttribute('units', 'kg')
            call me%nc__water__m_spm_outflow%setAttribute('long_name', &
            'Mass of suspended particulate matter outflowing downstream')
            call me%nc__water__m_spm_outflow%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_outflow%setAttribute('_FillValue', nf90_fill_double)
            me%nc__water__m_spm_bank_erosion = me%nc%setVariable('water__m_spm_bank_erosion', &
            'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__water__m_spm_bank_erosion%setAttribute('units', 'kg')
            call me%nc__water__m_spm_bank_erosion%setAttribute('long_name', &
            'Mass of suspended particulate matter from bank erosion')
            call me%nc__water__m_spm_bank_erosion%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__water__m_spm_bank_erosion%setAttribute('_FillValue', nf90_fill_double)
        end if
        me%nc__water__volume = me%nc%setVariable('water__volume', 'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__volume%setAttribute('units', 'm3')
        call me%nc__water__volume%setAttribute('long_name', 'Volume of water')
        call me%nc__water__volume%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__volume%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__depth = me%nc%setVariable('water__depth', 'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__depth%setAttribute('units', 'm')
        call me%nc__water__depth%setAttribute('standard_name', 'depth')
        call me%nc__water__depth%setAttribute('long_name', 'Depth of water')
        call me%nc__water__depth%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__depth%setAttribute('_FillValue', nf90_fill_double)
        me%nc__water__flow = me%nc%setVariable('water__flow', 'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__water__flow%setAttribute('units', 'm3/s')
        call me%nc__water__flow%setAttribute('standard_name', 'water_volume_transport_in_river_channel')
        call me%nc__water__flow%setAttribute('long_name', 'Flow of water')
        call me%nc__water__flow%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__water__flow%setAttribute('_FillValue', nf90_fill_double)
    end subroutine

    !> Create variables for bed sediments
    subroutine initSedimentNetCDFOutput(me)
        class(NetCDFOutput) :: me

        me%nc__sediment__m_contaminant_total = me%nc%setVariable('sediment__m_contaminant_total', 'f64', &
            xy_first([me%contaminant_form_dim, me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__m_contaminant_total%setAttribute('units', 'kg')
        call me%nc__sediment__m_contaminant_total%setAttribute('long_name', &
        'PFAS mass in the active bed sediment by phase (layers plus deposit and resuspension pools, excluding buried)')
        call me%nc__sediment__m_contaminant_total%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__m_contaminant_total%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__C_contaminant_total = me%nc%setVariable('sediment__C_contaminant_total', 'f64', &
            xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__C_contaminant_total%setAttribute('units', trim(C%sedimentPECUnits))
        call me%nc__sediment__C_contaminant_total%setAttribute('long_name', &
        'Total PFAS concentration in bed sediment (all layers) (per kg dry sediment, or per m3 porewater, per sediment_pec_units)')
        call me%nc__sediment__C_contaminant_total%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__C_contaminant_total%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__C_contaminant_free = me%nc%setVariable('sediment__C_contaminant_free', 'f64', &
            xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__C_contaminant_free%setAttribute('units', trim(C%sedimentPECUnits))
        call me%nc__sediment__C_contaminant_free%setAttribute('long_name', &
        'Porewater (dissolved) PFAS concentration in bed sediment (per kg dry sediment, or per m3 porewater, per sediment_pec_units)')
        call me%nc__sediment__C_contaminant_free%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__C_contaminant_free%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__C_contaminant_attached = me%nc%setVariable('sediment__C_contaminant_attached', 'f64', &
            xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__C_contaminant_attached%setAttribute('units', trim(C%sedimentPECUnits))
        call me%nc__sediment__C_contaminant_attached%setAttribute('long_name', &
        'Sediment-sorbed PFAS concentration in bed sediment (per kg dry sediment, or per m3 porewater, per sediment_pec_units)')
        call me%nc__sediment__C_contaminant_attached%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__C_contaminant_attached%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__C_contaminant_layers = me%nc%setVariable('sediment__C_contaminant_layers', 'f64', &
            xy_first([me%sed_l_dim, me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__C_contaminant_layers%setAttribute('units', trim(C%sedimentPECUnits))
        call me%nc__sediment__C_contaminant_layers%setAttribute('long_name', &
        'Total PFAS concentration by bed sediment layer (per kg dry sediment, or per m3 porewater, per sediment_pec_units)')
        call me%nc__sediment__C_contaminant_layers%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__C_contaminant_layers%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__m_contaminant_buried = me%nc%setVariable('sediment__m_contaminant_buried', 'f64', &
            xy_first([me%contaminant_form_dim, me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__m_contaminant_buried%setAttribute('units', 'kg')
        call me%nc__sediment__m_contaminant_buried%setAttribute('long_name', &
        'PFAS buried below the active bed sediment, cumulative since the start of the run')
        call me%nc__sediment__m_contaminant_buried%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__m_contaminant_buried%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__bed_area = me%nc%setVariable('sediment__bed_area', 'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__bed_area%setAttribute('units', 'm2')
        call me%nc__sediment__bed_area%setAttribute('long_name', 'Surface area of bed sediment')
        call me%nc__sediment__bed_area%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__bed_area%setAttribute('_FillValue', nf90_fill_double)
        me%nc__sediment__mass = me%nc%setVariable('sediment__mass', 'f64', xy_first([me%w_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__sediment__mass%setAttribute('units', 'kg')
        call me%nc__sediment__mass%setAttribute('long_name', 'Mass of fine sediment in bed sediment')
        call me%nc__sediment__mass%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__sediment__mass%setAttribute('_FillValue', nf90_fill_double)
    end subroutine


    !> Create the soil variables in the NetCDF file
    subroutine initSoilNetCDFOutput(me)
        use, intrinsic :: ieee_arithmetic
        class(NetCDFOutput) :: me
        type(NcDimension)   :: eroded_contaminant_form_dim

        ! -----------------------------
        ! Land-use category (argmax over categories)
        ! OUTPUT shape: (x, y) integer category index
        ! -----------------------------
        integer, parameter        :: i4 = selected_int_kind(9)
        integer                   :: nx, ny, ix, iy, k
        character(len=23), parameter :: landUseNames(12) = [character(len=23) :: 'urban_no_soil', &
            'urban_parks_leisure', 'urban_industrial_soil', 'urban_green_residential', 'arable', 'grassland', &
            'deciduous', 'coniferous', 'heathland', 'water', 'desert', 'other']
        integer(i4), allocatable  :: land_use_idx(:,:)
        integer, parameter :: sp = kind(1.0)
        real(sp), allocatable :: bd(:,:)

        nx   = DATASET%gridShape(1)
        ny   = DATASET%gridShape(2)

        ! The dominant land use the soil model assigned to each cell (SoilProfile). The
        ! input 'land_use' variable is not read by the model at present, so this shows
        ! what was actually simulated; cells outside the model domain are fill.
        allocate(land_use_idx(nx, ny))
        land_use_idx = nf90_fill_int
        do iy = 1, ny
            do ix = 1, nx
                if (DATASET%gridMask(ix, iy)) cycle
                if (.not. associated(me%env%item%colGridCells(ix, iy)%item)) cycle
                associate (cell => me%env%item%colGridCells(ix, iy)%item)
                    if (cell%nSoilProfiles < 1 .or. .not. allocated(cell%colSoilProfiles)) cycle
                    if (.not. allocated(cell%colSoilProfiles(1)%item)) cycle
                    k = findloc(landUseNames, trim(cell%colSoilProfiles(1)%item%dominantLandUseName), dim=1)
                    if (k == 0) k = 12
                    land_use_idx(ix, iy) = int(k, kind=i4)
                end associate
            end do
        end do

        me%nc__soil__land_use = me%nc%setVariable('land_use', 'i32', xy_first([me%x_dim, me%y_dim]))
        call me%nc__soil__land_use%setAttribute('units', '-')
        call me%nc__soil__land_use%setAttribute('long_name', 'Land use')
        call me%nc__soil__land_use%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__soil__land_use%setAttribute('_FillValue', nf90_fill_int)
        call me%nc__soil__land_use%setAttribute('category_lookup', '1: urban_no_soil. 2: urban_parks_leisure. ' // &
                                                '3: urban_industrial_soil. 4: urban_green_residential. 5: arable. ' // &
                                                '6: grassland. 7: deciduous. 8: coniferous. 9: heathland. 10: water. ' // &
                                                '11: desert. 12/other: other')
        call me%nc__soil__land_use%setData(land_use_idx)
        deallocate(land_use_idx)

        ! -----------------------------
        ! Mass & concentration (unchanged)
        ! -----------------------------
        me%nc__soil__m_contaminant_total = me%nc%setVariable('soil__m_contaminant_total', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__soil__m_contaminant_total%setAttribute('units', 'kg')
        call me%nc__soil__m_contaminant_total%setAttribute('long_name', &
            'Mass of contaminant in soil (AQ, SOL, SPM, AWI, FOAM, AIR)')
        call me%nc__soil__m_contaminant_total%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__soil__m_contaminant_total%setAttribute('_FillValue', nf90_fill_double)

        me%nc__soil__C_contaminant_total = me%nc%setVariable('soil__C_contaminant_total', 'f64', &
            xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__soil__C_contaminant_total%setAttribute('units', C%soilPECUnits)
        call me%nc__soil__C_contaminant_total%setAttribute('long_name', 'Total concentration of contaminant in soil')
        call me%nc__soil__C_contaminant_total%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__soil__C_contaminant_total%setAttribute('_FillValue', nf90_fill_double)

        if (C%includeSoilStateBreakdown) then
            me%nc__soil__C_contaminant_free = me%nc%setVariable('soil__C_contaminant_free', 'f64', &
                xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__soil__C_contaminant_free%setAttribute('units', C%soilPECUnits)
            call me%nc__soil__C_contaminant_free%setAttribute('long_name', 'Concentration of aqueous PFAS in soil')
            call me%nc__soil__C_contaminant_free%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__soil__C_contaminant_free%setAttribute('_FillValue', nf90_fill_double)

            me%nc__soil__C_contaminant_attached = me%nc%setVariable('soil__C_contaminant_attached', 'f64', &
                xy_first([me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__soil__C_contaminant_attached%setAttribute('units', C%soilPECUnits)
            call me%nc__soil__C_contaminant_attached%setAttribute('long_name', 'Concentration of solid/sorbed PFAS in soil')
            call me%nc__soil__C_contaminant_attached%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__soil__C_contaminant_attached%setAttribute('_FillValue', nf90_fill_double)

            me%nc__soil__C_contaminant_free_layers = me%nc%setVariable('soil__C_contaminant_free_layers', 'f64', &
                xy_first([me%soil_l_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__soil__C_contaminant_free_layers%setAttribute('units', C%soilPECUnits)
            call me%nc__soil__C_contaminant_free_layers%setAttribute('long_name', 'Concentration of aqueous PFAS by soil layer')
            call me%nc__soil__C_contaminant_free_layers%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__soil__C_contaminant_free_layers%setAttribute('_FillValue', nf90_fill_double)

            me%nc__soil__C_contaminant_attached_layers = me%nc%setVariable('soil__C_contaminant_attached_layers', 'f64', &
                xy_first([me%soil_l_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__soil__C_contaminant_attached_layers%setAttribute('units', C%soilPECUnits)
            call me%nc__soil__C_contaminant_attached_layers%setAttribute('long_name', &
            'Concentration of solid/sorbed PFAS by soil layer')
            call me%nc__soil__C_contaminant_attached_layers%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__soil__C_contaminant_attached_layers%setAttribute('_FillValue', nf90_fill_double)
        end if

        if (C%includeSoilLayerBreakdown) then
            me%nc__soil__C_contaminant_layers = me%nc%setVariable('soil__C_contaminant_layers', 'f64', &
                xy_first([me%soil_l_dim, me%x_dim, me%y_dim, me%t_dim]))
            call me%nc__soil__C_contaminant_layers%setAttribute('units', C%soilPECUnits)
            call me%nc__soil__C_contaminant_layers%setAttribute('long_name', 'Total concentration of contaminant by soil layer')
            call me%nc__soil__C_contaminant_layers%setAttribute('grid_mapping', 'spatial_ref')
            call me%nc__soil__C_contaminant_layers%setAttribute('_FillValue', nf90_fill_double)
        end if

        me%nc__soil__m_soil_eroded = me%nc%setVariable('soil__m_soil_eroded', 'f64', xy_first([me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__soil__m_soil_eroded%setAttribute('units', 'kg')
        call me%nc__soil__m_soil_eroded%setAttribute('long_name', 'Mass of soil eroded')
        call me%nc__soil__m_soil_eroded%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__soil__m_soil_eroded%setAttribute('_FillValue', nf90_fill_double)

        eroded_contaminant_form_dim = me%nc%setDimension('pfas_eroded_phase', 2)

        me%nc__soil__m_contaminant_eroded = me%nc%setVariable('soil__m_contaminant_eroded', 'f64', &
            xy_first([eroded_contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__soil__m_contaminant_eroded%setAttribute('units', 'kg')
        call me%nc__soil__m_contaminant_eroded%setAttribute('long_name', &
        'Mass of PFAS eroded from soil (dissolved, sorbed)')
        call me%nc__soil__m_contaminant_eroded%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__soil__m_contaminant_eroded%setAttribute('_FillValue', nf90_fill_double)

        me%nc__soil__m_contaminant_buried = me%nc%setVariable('soil__m_contaminant_buried', 'f64', &
            xy_first([me%contaminant_form_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__soil__m_contaminant_buried%setAttribute('units', 'kg')
        call me%nc__soil__m_contaminant_buried%setAttribute('long_name', 'Mass of contaminant buried from soil')
        call me%nc__soil__m_contaminant_buried%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__soil__m_contaminant_buried%setAttribute('_FillValue', nf90_fill_double)

        ! DATASET%soilBulkDensity is stored (y, x); written as (x, y) in memory, i.e. (y, x)
        ! in the file. Cells outside the model domain, or without a valid value, are fill.
        me%nc__soil__bulk_density = me%nc%setVariable('soil__bulk_density', 'f32', xy_first([me%x_dim, me%y_dim]))
        call me%nc__soil__bulk_density%setAttribute('units', 'kg/m3')
        call me%nc__soil__bulk_density%setAttribute('long_name', 'Bulk density of the soil')
        call me%nc__soil__bulk_density%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__soil__bulk_density%setAttribute('_FillValue', nf90_fill_float)
        allocate(bd(nx, ny))
        bd = nf90_fill_float
        do iy = 1, ny
            do ix = 1, nx
                if (DATASET%gridMask(ix, iy)) cycle
                if (iy > size(DATASET%soilBulkDensity, 1) .or. ix > size(DATASET%soilBulkDensity, 2)) cycle
                if (ieee_is_finite(DATASET%soilBulkDensity(iy, ix)) .and. DATASET%soilBulkDensity(iy, ix) > 0.0 &
                    .and. DATASET%soilBulkDensity(iy, ix) < 1.0e30) bd(ix, iy) = real(DATASET%soilBulkDensity(iy, ix), sp)
            end do
        end do
        call me%nc__soil__bulk_density%setData(bd)
    end subroutine

    subroutine createDimensionsNetCDFOutput(me)
        class(NetCDFOutput)     :: me
        ! Create the dimensions
        me%t_dim = me%nc%setDimension('t', C%nTimestepsInBatch)
        me%x_dim = me%nc%setDimension('x', DATASET%gridShape(1))
        me%y_dim = me%nc%setDimension('y', DATASET%gridShape(2))
        me%sed_l_dim = me%nc%setDimension('sed_l', C%nSedimentLayers)
        me%soil_l_dim = me%nc%setDimension('soil_l', C%nSoilLayers)
        ! Size 'w' to the actual maximum number of reaches in the environment
        me%w_dim = me%nc%setDimension('w', max(1, me%w_count))
    end subroutine

    !> Allocate space for the in-memory output variables and fill with NetCDF fill value.
    !! Only call this if we're in iterative write mode.
    subroutine allocateVariablesNetCDFOutput(me, k)
        class(NetCDFOutput) :: me
        integer             :: k
        integer             :: nx, ny, nt, nw, nls, nld

        nx  = DATASET%gridShape(1)
        ny  = DATASET%gridShape(2)
        nt  = C%batchNTimesteps(k)
        nw  = max(1, me%w_count) 
        nls = C%nSoilLayers
        nld = C%nSedimentLayers

        ! --------------------------
        ! WATER (form, w, x, y, t)
        ! --------------------------
        allocate(me%output_water__waterbody_type(1:nx, 1:ny))
        me%output_water__waterbody_type = nf90_fill_double

        allocate(me%output_water__m_contaminant(1:PFAS_NPHASES, 1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__m_contaminant = nf90_fill_double

        allocate(me%output_water__C_contaminant(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__C_contaminant = nf90_fill_double

        allocate(me%output_water__C_contaminant_free(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__C_contaminant_free = nf90_fill_double

        allocate(me%output_water__C_contaminant_attached(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__C_contaminant_attached = nf90_fill_double

        allocate(me%output_water__j_contaminant_outflow(1:PFAS_NPHASES, 1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__j_contaminant_outflow = nf90_fill_double

        allocate(me%output_water__j_contaminant_deposited(1:PFAS_NPHASES, 1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__j_contaminant_deposited = nf90_fill_double

        allocate(me%output_water__j_contaminant_resuspended(1:PFAS_NPHASES, 1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__j_contaminant_resuspended = nf90_fill_double

        allocate(me%output_water__m_spm(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__m_spm = nf90_fill_double
        allocate(me%output_water__j_contaminant_foam(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__j_contaminant_foam = nf90_fill_double
        allocate(me%output_water__j_contaminant_atmosphere(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__j_contaminant_atmosphere = nf90_fill_double

        allocate(me%output_water__C_spm(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__C_spm = nf90_fill_double

        if (C%includeSedimentFluxes) then
            allocate(me%output_water__m_spm_erosion(1:nw, 1:nx, 1:ny, 1:nt))
            me%output_water__m_spm_erosion = nf90_fill_double

            allocate(me%output_water__m_spm_deposition(1:nw, 1:nx, 1:ny, 1:nt))
            me%output_water__m_spm_deposition = nf90_fill_double

            allocate(me%output_water__m_spm_resuspended(1:nw, 1:nx, 1:ny, 1:nt))
            me%output_water__m_spm_resuspended = nf90_fill_double

            allocate(me%output_water__m_spm_inflow(1:nw, 1:nx, 1:ny, 1:nt))
            me%output_water__m_spm_inflow = nf90_fill_double

            allocate(me%output_water__m_spm_outflow(1:nw, 1:nx, 1:ny, 1:nt))
            me%output_water__m_spm_outflow = nf90_fill_double

            allocate(me%output_water__m_spm_bank_erosion(1:nw, 1:nx, 1:ny, 1:nt))
            me%output_water__m_spm_bank_erosion = nf90_fill_double
        end if

        allocate(me%output_water__volume(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__volume = nf90_fill_double

        allocate(me%output_water__depth(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__depth = nf90_fill_double

        allocate(me%output_water__flow(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_water__flow = nf90_fill_double

        ! --------------------------
        ! SEDIMENT (form-first; layers-first)
        ! --------------------------
        allocate(me%output_sediment__m_contaminant_total(1:PFAS_NPHASES, 1:nw, 1:nx, 1:ny, 1:nt))
        me%output_sediment__m_contaminant_total = nf90_fill_double

        allocate(me%output_sediment__C_contaminant_total(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_sediment__C_contaminant_total = nf90_fill_double

        allocate(me%output_sediment__C_contaminant_free(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_sediment__C_contaminant_free = nf90_fill_double

        allocate(me%output_sediment__C_contaminant_attached(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_sediment__C_contaminant_attached = nf90_fill_double

        allocate(me%output_sediment__C_contaminant_layers(1:nld, 1:nw, 1:nx, 1:ny, 1:nt))
        me%output_sediment__C_contaminant_layers = nf90_fill_double

        allocate(me%output_sediment__m_contaminant_buried(1:PFAS_NPHASES, 1:nw, 1:nx, 1:ny, 1:nt))
        me%output_sediment__m_contaminant_buried = nf90_fill_double

        allocate(me%output_sediment__bed_area(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_sediment__bed_area = nf90_fill_double

        allocate(me%output_sediment__mass(1:nw, 1:nx, 1:ny, 1:nt))
        me%output_sediment__mass = nf90_fill_double

        call me%allocateSoilBiota(k)
    end subroutine

    !> Reallocate output variable memory for a new chunk. This subroutine should
    !! only be called if we're writing to the NetCDF file, in write-at-end mode
    !! and at the start of a new chunk, so be sure of that when calling it
    subroutine newChunkNetCDFOutput(me, k)
        class(NetCDFOutput) :: me       !! This NetCDF output class
        integer             :: k        !! This chunk index
        ! Allocate the variables. They should have been deallocated at the end of the previous chunk
        call me%allocateVariables(k)
    end subroutine

    !> Write the output variables to the NetCDF file. This subroutine should be called
    !! at the end of a chunk if we're in write-at-end mode and writing to a NetCDF file.
    !! Arrays held as (..., x, y, t) are reordered to the file's (x, y, ..., t) order.
    subroutine finaliseChunkNetCDFOutput(me, tStart)
        class(NetCDFOutput) :: me
        integer             :: tStart

        call me%nc__water__m_contaminant%setData(xy_first_data(me%output_water__m_contaminant), start=[1,1,1,1,tStart])
        call me%nc__water__C_contaminant%setData(xy_first_data(me%output_water__C_contaminant), start=[1,1,1,tStart])
        call me%nc__water__C_contaminant_free%setData(xy_first_data(me%output_water__C_contaminant_free), &
            start=[1,1,1,tStart])
        call me%nc__water__C_contaminant_attached%setData(xy_first_data(me%output_water__C_contaminant_attached), &
            start=[1,1,1,tStart])
        call me%nc__water__j_contaminant_outflow%setData(xy_first_data(me%output_water__j_contaminant_outflow), &
            start=[1,1,1,1,tStart])
        call me%nc__water__j_contaminant_deposited%setData(xy_first_data(me%output_water__j_contaminant_deposited), &
            start=[1,1,1,1,tStart])
        call me%nc__water__j_contaminant_resuspended%setData(xy_first_data(me%output_water__j_contaminant_resuspended), &
            start=[1,1,1,1,tStart])
        call me%nc__water__m_spm%setData(xy_first_data(me%output_water__m_spm), start=[1,1,1,tStart])
        call me%nc__water__j_contaminant_foam%setData(xy_first_data(me%output_water__j_contaminant_foam), &
            start=[1,1,1,tStart])
        call me%nc__water__j_contaminant_atmosphere%setData(xy_first_data(me%output_water__j_contaminant_atmosphere), &
            start=[1,1,1,tStart])
        call me%nc__water__C_spm%setData(xy_first_data(me%output_water__C_spm), start=[1,1,1,tStart])
        if (C%includeSedimentFluxes) then
            call me%nc__water__m_spm_erosion%setData(xy_first_data(me%output_water__m_spm_erosion), start=[1,1,1,tStart])
            call me%nc__water__m_spm_deposited%setData(xy_first_data(me%output_water__m_spm_deposition), &
                start=[1,1,1,tStart])
            call me%nc__water__m_spm_resuspended%setData(xy_first_data(me%output_water__m_spm_resuspended), &
                start=[1,1,1,tStart])
            call me%nc__water__m_spm_inflow%setData(xy_first_data(me%output_water__m_spm_inflow), start=[1,1,1,tStart])
            call me%nc__water__m_spm_outflow%setData(xy_first_data(me%output_water__m_spm_outflow), start=[1,1,1,tStart])
            call me%nc__water__m_spm_bank_erosion%setData(xy_first_data(me%output_water__m_spm_bank_erosion), &
                start=[1,1,1,tStart])
        end if
        call me%nc__water__volume%setData(xy_first_data(me%output_water__volume), start=[1,1,1,tStart])
        call me%nc__water__depth%setData(xy_first_data(me%output_water__depth), start=[1,1,1,tStart])
        call me%nc__water__flow%setData(xy_first_data(me%output_water__flow), start=[1,1,1,tStart])

        call me%nc__sediment__m_contaminant_total%setData(xy_first_data(me%output_sediment__m_contaminant_total), &
            start=[1,1,1,1,tStart])
        call me%nc__sediment__C_contaminant_total%setData(xy_first_data(me%output_sediment__C_contaminant_total), &
            start=[1,1,1,tStart])
        call me%nc__sediment__C_contaminant_free%setData(xy_first_data(me%output_sediment__C_contaminant_free), &
            start=[1,1,1,tStart])
        call me%nc__sediment__C_contaminant_attached%setData(xy_first_data(me%output_sediment__C_contaminant_attached), &
            start=[1,1,1,tStart])
        call me%nc__sediment__C_contaminant_layers%setData(xy_first_data(me%output_sediment__C_contaminant_layers), &
            start=[1,1,1,1,tStart])
        call me%nc__sediment__m_contaminant_buried%setData(xy_first_data(me%output_sediment__m_contaminant_buried), &
            start=[1,1,1,1,tStart])
        call me%nc__sediment__bed_area%setData(xy_first_data(me%output_sediment__bed_area), start=[1,1,1,tStart])
        call me%nc__sediment__mass%setData(xy_first_data(me%output_sediment__mass), start=[1,1,1,tStart])

        call me%writeSoilBiotaChunk(tStart)

        if (allocated(me%output_water__waterbody_type))        deallocate(me%output_water__waterbody_type)
        if (allocated(me%output_water__m_contaminant))         deallocate(me%output_water__m_contaminant)
        if (allocated(me%output_water__C_contaminant))         deallocate(me%output_water__C_contaminant)
        if (allocated(me%output_water__C_contaminant_free))    deallocate(me%output_water__C_contaminant_free)
        if (allocated(me%output_water__C_contaminant_attached))deallocate(me%output_water__C_contaminant_attached)
        if (allocated(me%output_water__j_contaminant_outflow)) deallocate(me%output_water__j_contaminant_outflow)
        if (allocated(me%output_water__j_contaminant_deposited))deallocate(me%output_water__j_contaminant_deposited)
        if (allocated(me%output_water__j_contaminant_resuspended))deallocate(me%output_water__j_contaminant_resuspended)
        if (allocated(me%output_water__m_spm))                 deallocate(me%output_water__m_spm)
        if (allocated(me%output_water__j_contaminant_foam))    deallocate(me%output_water__j_contaminant_foam)
        if (allocated(me%output_water__j_contaminant_atmosphere)) deallocate(me%output_water__j_contaminant_atmosphere)
        if (allocated(me%output_water__C_spm))                 deallocate(me%output_water__C_spm)
        if (allocated(me%output_water__m_spm_erosion))         deallocate(me%output_water__m_spm_erosion)
        if (allocated(me%output_water__m_spm_deposition))      deallocate(me%output_water__m_spm_deposition)
        if (allocated(me%output_water__m_spm_resuspended))     deallocate(me%output_water__m_spm_resuspended)
        if (allocated(me%output_water__m_spm_inflow))          deallocate(me%output_water__m_spm_inflow)
        if (allocated(me%output_water__m_spm_outflow))         deallocate(me%output_water__m_spm_outflow)
        if (allocated(me%output_water__m_spm_bank_erosion))    deallocate(me%output_water__m_spm_bank_erosion)
        if (allocated(me%output_water__volume))                deallocate(me%output_water__volume)
        if (allocated(me%output_water__depth))                 deallocate(me%output_water__depth)
        if (allocated(me%output_water__flow))                  deallocate(me%output_water__flow)
        if (allocated(me%output_sediment__m_contaminant_total))deallocate(me%output_sediment__m_contaminant_total)
        if (allocated(me%output_sediment__C_contaminant_total))deallocate(me%output_sediment__C_contaminant_total)
        if (allocated(me%output_sediment__C_contaminant_free)) deallocate(me%output_sediment__C_contaminant_free)
        if (allocated(me%output_sediment__C_contaminant_attached))deallocate(me%output_sediment__C_contaminant_attached)
        if (allocated(me%output_sediment__C_contaminant_layers))deallocate(me%output_sediment__C_contaminant_layers)
        if (allocated(me%output_sediment__m_contaminant_buried))deallocate(me%output_sediment__m_contaminant_buried)
        if (allocated(me%output_sediment__bed_area))           deallocate(me%output_sediment__bed_area)
        if (allocated(me%output_sediment__mass))               deallocate(me%output_sediment__mass)
        call me%deallocateSoilBiota()
    end subroutine

    !> Write the grid-cell soil and the biota output chunks (shared by the per-waterbody
    !! and the aggregated output), reordered to the file's (x, y, ..., t) order.
    subroutine writeSoilBiotaChunkNetCDFOutput(me, tStart)
        class(NetCDFOutput) :: me
        integer             :: tStart
        call me%nc__soil__m_contaminant_total%setData(xy_first_data(me%output_soil__m_contaminant_total), &
            start=[1,1,1,tStart])
        call me%nc__soil__C_contaminant_total%setData(me%output_soil__C_contaminant_total, start=[1,1,tStart])
        if (allocated(me%output_soil__C_contaminant_free)) then
            call me%nc__soil__C_contaminant_free%setData(me%output_soil__C_contaminant_free, start=[1,1,tStart])
            call me%nc__soil__C_contaminant_attached%setData(me%output_soil__C_contaminant_attached, start=[1,1,tStart])
            call me%nc__soil__C_contaminant_free_layers%setData(xy_first_data(me%output_soil__C_contaminant_free_layers), &
                start=[1,1,1,tStart])
            call me%nc__soil__C_contaminant_attached_layers%setData( &
                xy_first_data(me%output_soil__C_contaminant_attached_layers), start=[1,1,1,tStart])
        end if
        if (allocated(me%output_soil__C_contaminant_layers)) then
            call me%nc__soil__C_contaminant_layers%setData(xy_first_data(me%output_soil__C_contaminant_layers), &
                start=[1,1,1,tStart])
        end if
        if (allocated(me%output_soil__m_soil_eroded)) then
            call me%nc__soil__m_soil_eroded%setData(me%output_soil__m_soil_eroded, start=[1,1,tStart])
            call me%nc__soil__m_contaminant_eroded%setData(xy_first_data(me%output_soil__m_contaminant_eroded), &
                start=[1,1,1,tStart])
        end if
        call me%nc__soil__m_contaminant_buried%setData(xy_first_data(me%output_soil__m_contaminant_buried), &
            start=[1,1,1,tStart])
        if (allocated(me%output_biota__C_active)) then
            call me%nc__biota__C_active%setData(xy_first_data(me%output_biota__C_active), start=[1,1,1,1,tStart])
            call me%nc__biota__C_stored%setData(xy_first_data(me%output_biota__C_stored), start=[1,1,1,1,tStart])
        end if
    end subroutine

    !> Allocate the grid-cell soil and the biota chunk arrays, filled with the NetCDF
    !! fill value (shared by the per-waterbody and the aggregated output)
    subroutine allocateSoilBiotaNetCDFOutput(me, k)
        class(NetCDFOutput) :: me
        integer             :: k
        integer             :: nx, ny, nt, nls
        nx  = DATASET%gridShape(1)
        ny  = DATASET%gridShape(2)
        nt  = C%batchNTimesteps(k)
        nls = C%nSoilLayers
        call me%deallocateSoilBiota()
        ! --------------------------
        ! SOIL (form-first; layers-first)
        ! --------------------------
        allocate(me%output_soil__land_use(1:nx, 1:ny))
        me%output_soil__land_use = nf90_fill_double

        allocate(me%output_soil__m_contaminant_total(1:PFAS_NPHASES, 1:nx, 1:ny, 1:nt))
        me%output_soil__m_contaminant_total = nf90_fill_double

        allocate(me%output_soil__C_contaminant_total(1:nx, 1:ny, 1:nt))
        me%output_soil__C_contaminant_total = nf90_fill_double

        if (C%includeSoilStateBreakdown) then
            allocate(me%output_soil__C_contaminant_free(1:nx, 1:ny, 1:nt))
            me%output_soil__C_contaminant_free = nf90_fill_double

            allocate(me%output_soil__C_contaminant_attached(1:nx, 1:ny, 1:nt))
            me%output_soil__C_contaminant_attached = nf90_fill_double

            allocate(me%output_soil__C_contaminant_free_layers(1:nls, 1:nx, 1:ny, 1:nt))
            me%output_soil__C_contaminant_free_layers = nf90_fill_double

            allocate(me%output_soil__C_contaminant_attached_layers(1:nls, 1:nx, 1:ny, 1:nt))
            me%output_soil__C_contaminant_attached_layers = nf90_fill_double
        end if

        if (C%includeSoilLayerBreakdown) then
            allocate(me%output_soil__C_contaminant_layers(1:nls, 1:nx, 1:ny, 1:nt))
            me%output_soil__C_contaminant_layers = nf90_fill_double
        end if

        if (C%includeSoilErosionYields) then
            allocate(me%output_soil__m_soil_eroded(1:nx, 1:ny, 1:nt))
            me%output_soil__m_soil_eroded = nf90_fill_double

            allocate(me%output_soil__m_contaminant_eroded(1:2, 1:nx, 1:ny, 1:nt))
            me%output_soil__m_contaminant_eroded = nf90_fill_double
        end if

        allocate(me%output_soil__m_contaminant_buried(1:PFAS_NPHASES, 1:nx, 1:ny, 1:nt))
        me%output_soil__m_contaminant_buried = nf90_fill_double

        allocate(me%output_soil__bulk_density(1:nx, 1:ny))
        me%output_soil__bulk_density = nf90_fill_double

        ! Biota arrays — only when biota are configured
        if (DATASET%hasBiota .and. DATASET%nBiota > 0) then
            allocate(me%output_biota__C_active(1:C%contaminantDim(1), 1:DATASET%nBiota, 1:nx, 1:ny, 1:nt))
            me%output_biota__C_active = nf90_fill_double
            allocate(me%output_biota__C_stored(1:C%contaminantDim(1), 1:DATASET%nBiota, 1:nx, 1:ny, 1:nt))
            me%output_biota__C_stored = nf90_fill_double
        end if
    end subroutine

    !> Deallocate the soil and biota chunk arrays
    subroutine deallocateSoilBiotaNetCDFOutput(me)
        class(NetCDFOutput) :: me
        if (allocated(me%output_soil__land_use))              deallocate(me%output_soil__land_use)
        if (allocated(me%output_soil__m_contaminant_total))   deallocate(me%output_soil__m_contaminant_total)
        if (allocated(me%output_soil__C_contaminant_total))   deallocate(me%output_soil__C_contaminant_total)
        if (allocated(me%output_soil__C_contaminant_free))    deallocate(me%output_soil__C_contaminant_free)
        if (allocated(me%output_soil__C_contaminant_attached))deallocate(me%output_soil__C_contaminant_attached)
        if (allocated(me%output_soil__C_contaminant_layers))  deallocate(me%output_soil__C_contaminant_layers)
        if (allocated(me%output_soil__C_contaminant_free_layers))     deallocate(me%output_soil__C_contaminant_free_layers)
        if (allocated(me%output_soil__C_contaminant_attached_layers)) deallocate(me%output_soil__C_contaminant_attached_layers)
        if (allocated(me%output_soil__m_soil_eroded))         deallocate(me%output_soil__m_soil_eroded)
        if (allocated(me%output_soil__m_contaminant_eroded))  deallocate(me%output_soil__m_contaminant_eroded)
        if (allocated(me%output_soil__m_contaminant_buried))  deallocate(me%output_soil__m_contaminant_buried)
        if (allocated(me%output_soil__bulk_density))          deallocate(me%output_soil__bulk_density)
        if (allocated(me%output_biota__C_active)) deallocate(me%output_biota__C_active)
        if (allocated(me%output_biota__C_stored)) deallocate(me%output_biota__C_stored)
    end subroutine
    
    !> Close the NetCDF dataset
    subroutine closeNetCDFOutput(me)
        class(NetCDFOutput) :: me
        call me%nc%close()
    end subroutine

    !> Initialise the biota NetCDF variables (C_active and C_stored per species per biota group)
    subroutine initBiotaNetCDFOutput(me)
        class(NetCDFOutput) :: me
        type(NcDimension)   :: biota_dim, species_dim

        if (.not. DATASET%hasBiota .or. DATASET%nBiota < 1) return

        biota_dim   = me%nc%setDimension('biota',   DATASET%nBiota)
        species_dim = me%nc%setDimension('species', max(1, C%contaminantDim(1)))

        ! C_active: [species, biota, x, y, t]
        me%nc__biota__C_active = me%nc%setVariable('biota__C_active', 'f64', &
            xy_first([species_dim, biota_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__biota__C_active%setAttribute('units', 'kg/kg dw')
        call me%nc__biota__C_active%setAttribute('long_name', &
            'Active PFAS body burden in biota, indexed by PFAS species')
        call me%nc__biota__C_active%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__biota__C_active%setAttribute('_FillValue', nf90_fill_double)

        ! C_stored: [species, biota, x, y, t]
        me%nc__biota__C_stored = me%nc%setVariable('biota__C_stored', 'f64', &
            xy_first([species_dim, biota_dim, me%x_dim, me%y_dim, me%t_dim]))
        call me%nc__biota__C_stored%setAttribute('units', 'kg/kg dw')
        call me%nc__biota__C_stored%setAttribute('long_name', &
            'Stored PFAS body burden in biota, indexed by PFAS species')
        call me%nc__biota__C_stored%setAttribute('grid_mapping', 'spatial_ref')
        call me%nc__biota__C_stored%setAttribute('_FillValue', nf90_fill_double)
    end subroutine

    !> Update (or store) biota output variables for this timestep
    subroutine updateBiotaNetCDFOutput(me, t, tInChunk, x, y)
        class(NetCDFOutput) :: me
        integer, intent(in) :: t, tInChunk, x, y
        integer             :: w, b, s, bidx, nSpecies

        if (.not. DATASET%hasBiota) return
        nSpecies = C%contaminantDim(1)

        ! Water reaches: water biota
        do w = 1, me%env%item%colGridCells(x,y)%item%nReaches
            associate (reach => me%env%item%colGridCells(x,y)%item%colRiverReaches(w)%item)
                do b = 1, reach%nBiota
                    bidx = reach%biotaIndices(b)
                    if (bidx < 1 .or. bidx > DATASET%nBiota) cycle
                    associate (bio => reach%biota(b))
                        if (.not. allocated(bio%C_active) .or. .not. allocated(bio%C_stored)) cycle
                        do s = 1, nSpecies
                            if (C%netCDFWriteMode == 'end') then
                                if (s <= size(bio%C_active)) &
                                    me%output_biota__C_active(s, bidx, x, y, tInChunk) = bio%C_active(s)
                                if (s <= size(bio%C_stored)) &
                                    me%output_biota__C_stored(s, bidx, x, y, tInChunk) = bio%C_stored(s)
                            else if (C%netCDFWriteMode == 'itr') then
                                if (s <= size(bio%C_active)) &
                                    call put(me%nc__biota__C_active, bio%C_active(s), [s, bidx, x, y, t])
                                if (s <= size(bio%C_stored)) &
                                    call put(me%nc__biota__C_stored, bio%C_stored(s), [s, bidx, x, y, t])
                            end if
                        end do
                    end associate
                end do
            end associate
        end do
        
    end subroutine

    !> Total mass in a flux holder (all species, forms and phases), zero if unallocated
    function total_or_zero(cont) result(m)
        type(Contaminant), intent(in) :: cont
        real(dp) :: m
        m = 0.0_dp
        if (allocated(cont%c)) m = sum(cont%c)
    end function

    !> PFAS mass per phase (AQ, SOL, SPM, AWI, FOAM, AIR), summed over species and
    !! forms; zero where the object is unallocated
    function phase_totals(cont) result(v)
        type(Contaminant), intent(in) :: cont
        real(dp) :: v(PFAS_NPHASES)
        integer :: ph
        v = 0.0_dp
        if (.not. allocated(cont%c)) return
        do ph = 1, min(PFAS_NPHASES, size(cont%c, 3))
            v(ph) = sum(cont%c(:,:,ph))
        end do
    end function

    !> A variable's dimensions with x and y moved to the front of the (Fortran-order)
    !! list, the others kept in order. NetCDF lists dimensions in reverse, so in the
    !! file x and y come LAST, e.g. (t, pfas_phase, y, x), which is the layout GIS
    !! tools and map viewers read as a map.
    function xy_first(dims) result(out)
        type(NcDimension), intent(in) :: dims(:)
        type(NcDimension) :: out(size(dims))
        integer :: i, n
        n = 0
        do i = 1, size(dims)
            if (trim(dims(i)%getName()) == 'x') then
                n = n + 1; out(n) = dims(i)
            end if
        end do
        do i = 1, size(dims)
            if (trim(dims(i)%getName()) == 'y') then
                n = n + 1; out(n) = dims(i)
            end if
        end do
        do i = 1, size(dims)
            if (trim(dims(i)%getName()) /= 'x' .and. trim(dims(i)%getName()) /= 'y') then
                n = n + 1; out(n) = dims(i)
            end if
        end do
    end function

    !> An in-memory chunk (a, x, y, t) reordered to (x, y, a, t), matching xy_first
    function xy_first_4(arr) result(out)
        real(dp), intent(in) :: arr(:,:,:,:)
        real(dp), allocatable :: out(:,:,:,:)
        integer :: i, ix, iy, it
        allocate(out(size(arr,2), size(arr,3), size(arr,1), size(arr,4)))
        do it = 1, size(arr,4)
            do i = 1, size(arr,1)
                do iy = 1, size(arr,3)
                    do ix = 1, size(arr,2)
                        out(ix, iy, i, it) = arr(i, ix, iy, it)
                    end do
                end do
            end do
        end do
    end function

    !> An in-memory chunk (a, b, x, y, t) reordered to (x, y, a, b, t), matching xy_first
    function xy_first_5(arr) result(out)
        real(dp), intent(in) :: arr(:,:,:,:,:)
        real(dp), allocatable :: out(:,:,:,:,:)
        integer :: i, j, ix, iy, it
        allocate(out(size(arr,3), size(arr,4), size(arr,1), size(arr,2), size(arr,5)))
        do it = 1, size(arr,5)
            do j = 1, size(arr,2)
                do i = 1, size(arr,1)
                    do iy = 1, size(arr,4)
                        do ix = 1, size(arr,3)
                            out(ix, iy, i, j, it) = arr(i, j, ix, iy, it)
                        end do
                    end do
                end do
            end do
        end do
    end function

    !> Start (or count) indices given in the in-memory order (..., x, y, t), reordered
    !! to the file's order (x, y, ..., t)
    pure function xy_index(idx) result(out)
        integer, intent(in) :: idx(:)
        integer :: out(size(idx))
        integer :: n
        n = size(idx)
        if (n < 3) then
            out = idx
        else
            out = [idx(n-2), idx(n-1), idx(1:n-3), idx(n)]
        end if
    end function

    !> 'itr' mode: write one value at start (given in the in-memory order)
    subroutine put_scalar(var, value, start)
        type(NcVariable), intent(in) :: var
        real(dp), intent(in) :: value
        integer, intent(in) :: start(:)
        call var%setData(value, start=xy_index(start))
    end subroutine

    !> 'itr' mode: write a vector along the first non-spatial dimension at start
    !! (given in the in-memory order, with 1 for that dimension)
    subroutine put_vector(var, values, start)
        type(NcVariable), intent(in) :: var
        real(dp), intent(in) :: values(:)
        integer, intent(in) :: start(:)
        integer :: cnt(size(start))
        cnt = 1
        cnt(1) = size(values)
        call var%setData(values, start=xy_index(start), cnt=xy_index(cnt))
    end subroutine

end module
