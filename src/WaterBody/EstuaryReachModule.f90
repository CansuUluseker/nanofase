module EstuaryReachModule
    use GlobalsModule
    use ReachModule
    use UtilModule
    use ResultModule
    use BedSedimentModule
    use LoggerModule, only: LOGR
    use ReactorModule
    use ContaminantModule
    use DataInputModule, only: DATASET  
    use PFASConstantsModule, only: PFAS_AQ
    implicit none

    type, public, extends(Reach) :: EstuaryReach
        real(dp) :: meanDepth           !! Mean estuary depth for use in tidal depth calculations [m]
        real(dp) :: distanceToMouth     !! Distance to the mouth of the estuary [m]
        real(dp) :: tidalM2             !! Tidal harmonic coefficient M2 [-]
        real(dp) :: tidalS2             !! Tidal harmonic coefficient S2 [-]
        ! Estuary reaches step through each day together, hour by hour (see updateEstuaryReach).
        ! Set up for the time step by update and used by every displacement:
        integer  :: nDispStep = 0                   !! Displacements in this time step
        real(dp) :: dtStep = 0.0_dp                 !! Length of a displacement [s]
        real(dp) :: dQ_inStep = 0.0_dp              !! Water from runoff and upstream rivers per displacement [m3]
        real(dp) :: T_waterStep = 0.0_dp            !! Water temperature this time step [C]
        real(dp), allocatable :: dj_spm_erosionStep(:), dj_spm_inflowStep(:)  !! SPM in per displacement [kg]
        type(Contaminant) :: dj_sourcesStep         !! PFAS from erosion, runoff and sources per displacement [kg]
        type(Contaminant) :: dj_inflowStep          !! PFAS from upstream rivers per displacement [kg]
        ! Exchange with the reach below in the current displacement, read by that reach in the
        ! same displacement:
        real(dp) :: q_down = 0.0_dp                 !! Water sent down, + ebb / - flood [m3]
        type(Contaminant) :: cont_ebb               !! PFAS sent down on the ebb [kg]
        real(dp), allocatable :: spm_ebb(:)         !! SPM sent down on the ebb [kg]
        type(Contaminant) :: cont_drawn             !! PFAS drawn up from the reach below on the flood [kg]
        real(dp), allocatable :: spm_drawn(:)       !! SPM drawn up from the reach below on the flood [kg]
      contains
        procedure :: create => createEstuaryReach
        procedure :: update => updateEstuaryReach
        procedure :: updateDisplacement => updateDisplacementEstuaryReach
        procedure :: stepDisplacement => stepDisplacementEstuaryReach
        procedure :: finishStep => finishStepEstuaryReach
        procedure :: setDimensions
        procedure :: parseInputData => parseInputDataEstuaryReach
        procedure :: calculateDepth => calculateDepth
        procedure :: calculateVelocity => calculateVelocity
        procedure :: calculateDistanceToMouth => calculateDistanceToMouth
        procedure :: changeInVolume => changeInVolume
        procedure :: finalise => finaliseEstuaryReach  
    end type

contains

    function createEstuaryReach(me, x, y, w, distributionSediment) result(rslt)
        class(EstuaryReach), intent(inout)     :: me
        integer,           intent(in)           :: x, y, w
        real(dp),        intent(in)           :: distributionSediment(C%nSizeClassesSPM)
        type(Result)                          :: rslt
        integer                               :: i

        call rslt%addErrors(.errors. me%WaterBody%create(x, y, w, distributionSediment))
        me%ref = trim(ref("EstuaryReach", x, y, w))

        call rslt%addErrors(.errors. me%parseInputData())
        call rslt%addErrors(.errors. me%m_contaminant%create_from_data( &
            'estuary', &
            DATASET%contaminantDensity, &
            DATASET%soilAttachmentEfficiencyConstant, &
            DATASET%riverAttachmentEfficiency, &
            DATASET%estuaryAttachmentEfficiency, &
            DATASET%contaminant_k_diss_pristine, &
            DATASET%contaminant_k_diss_transformed, &
            DATASET%contaminant_k_transform_pristine, &
            DATASET%waterTemperature(C%startDate%yearday()), x=me%x, y=me%y &
        ))

        call me%setDimensions(0)

        ! Allocate and zero SPM carrier arrays so reactor%create receives valid arrays.
        ! These are updated each timestep in updateEstuaryReach; zero is correct for initialisation.
        if (allocated(me%C_spm)) deallocate(me%C_spm)
        allocate(me%C_spm(C%nSizeClassesSpm))
        me%C_spm = 0.0_dp

        if (allocated(me%W_settle_spm)) deallocate(me%W_settle_spm)
        allocate(me%W_settle_spm(C%nSizeClassesSpm))
        me%W_settle_spm = 0.0_dp

        allocate(BedSediment :: me%bedSediment)
        allocate(Reactor :: me%reactor)
        call rslt%addErrors([ &
            .errors. me%bedSediment%create(me%x, me%y, me%w), &
            .errors. me%reactor%create( &
                me%x, me%y, 'estuary', &
                me%m_contaminant, me%volume, &
                DATASET%waterTemperature(C%startDate%yearday()), &
                C_spm=me%C_spm, W_settle_spm=me%W_settle_spm, &
                G=DATASET%shearRate, velocity=me%velocity) &
        ])

        allocate(me%biotaIndices(0))
        if (DATASET%hasBiota) then
            do i = 1, DATASET%nBiota
                if (trim(DATASET%biotaCompartment(i)) == 'water') then
                    me%nBiota = me%nBiota + 1
                    me%biotaIndices = [me%biotaIndices, i]
                end if
            end do
        end if
        allocate(me%biota(me%nBiota))
        do i = 1, me%nBiota
            call rslt%addErrors(.errors. me%biota(i)%create(me%biotaIndices(i)))
        end do

        call rslt%addToTrace('Creating ' // trim(me%ref))
        call LOGR%toFile("Creating " // trim(me%ref) // ": success")
    end function

    subroutine updateEstuaryReach(me, t, q_runoff, q_overland, j_spm_runoff, j_contaminant_runoff, &
                                  contributingArea, isWarmUp)
        class(EstuaryReach), intent(inout) :: me
        integer, intent(in) :: t
        real(dp), intent(in) :: q_runoff, q_overland
        real(dp), intent(in) :: j_spm_runoff(:)
        type(Contaminant), intent(in) :: j_contaminant_runoff
        real(dp), intent(in) :: contributingArea
        logical, intent(in) :: isWarmUp
        type(Result) :: rslt
        real(dp) :: changeInVolume
        real(dp) :: Q_outflow                   ! Provisional outflow, used only to decide the sense of the tide
        real(dp) :: j_spm_in_total(C%nSizeClassesSpm)
        integer :: i, d, k, nDisp, nChain
        type(Contaminant) :: j_contaminant_delivered    ! PFAS delivered by upstream river reaches this step [kg]
        real(dp) :: j_spm_delivered(C%nSizeClassesSpm)  ! SPM delivered by upstream river reaches this step [kg]
        real(dp) :: Q_delivered                          ! Water delivered by upstream river reaches this step [m3]
        type(ReachPointer), allocatable :: chain(:)      ! Estuary reaches above this one, upstream first
        logical :: isLast
        type(datetime) :: currentDate
        real(dp) :: T_water_t

        call me%emptyFlows()

        currentDate = C%startDate + timedelta(t-1)
        T_water_t = me%T_water(currentDate%yearday())

        call rslt%addErrors(.errors. j_contaminant_delivered%create())
        j_spm_delivered = 0.0_dp
        Q_delivered = 0.0_dp
        do i = 1, me%nInflows
            select type (up => me%inflows(i)%item)
                type is (EstuaryReach)
                class default
                    me%Q%inflow = me%Q%inflow - up%Q%outflow
                    me%j_spm%inflow = me%j_spm%inflow - up%j_spm%outflow
                    call me%j_contaminant_inflow%add(up%get_j_contaminant_outflow())
                    Q_delivered = Q_delivered - up%Q%outflow
                    j_spm_delivered = j_spm_delivered - up%j_spm%outflow
                    call j_contaminant_delivered%add(up%get_j_contaminant_outflow())
            end select
        end do

        me%Q%runoff = q_runoff * contributingArea

        if (.not. C%ignoreContaminant .and. .not. isWarmUp) then
            call me%updateSources(t)
        end if

        call me%setDimensions((t-1) * C%timeStep / C%minEstuaryTimestep)
        changeInVolume = me%changeInVolume((t-1)*24, t*24)
        
        Q_outflow = changeInVolume - me%Q%inflow - me%Q%runoff - me%Q%transfers
        me%Q_in_total = me%Q%runoff + me%Q%transfers
        j_spm_in_total = me%j_spm%soilErosion + me%j_spm%transfers
        
        if (Q_outflow > 0) then
            me%Q_in_total = me%Q_in_total + Q_outflow
            j_spm_in_total = j_spm_in_total + me%j_spm%outflow
        end if
        if (me%Q%inflow > 0.0_dp) then
            me%Q_in_total = me%Q_in_total + me%Q%inflow
            j_spm_in_total = j_spm_in_total + me%j_spm%inflow
        end if
        me%velocity = me%calculateVelocity(me%depth, me%Q_in_total/C%timeStep, me%width)

        call me%setErosionYields(j_spm_runoff, q_overland, contributingArea, j_contaminant_runoff)

        call me%setResuspensionRate(me%Q_in_total / C%timeStep, T_water_t)
        call me%setSettlingRate(T_water_t)

        ! Hourly displacements, the same in every estuary reach so that they can step together.
        ! (Finer steps also froze the tide: setDimensions and changeInVolume take whole hours.)
        nDisp = C%timeStep / C%minEstuaryTimestep
        me%nDispStep = nDisp
        me%dtStep = C%timeStep / nDisp
        me%T_waterStep = T_water_t
        ! Water entering in every displacement: runoff, transfers and the upstream rivers'
        ! outflow (the exchange with upstream estuary reaches is added per displacement). This
        ! was Q_in_total / nDisp, which also counted a net flood from the reach below and left
        ! out a net flow to the reach above, so the exchange with the reach below did not
        ! balance the change in volume.
        me%dQ_inStep = (me%Q%runoff + me%Q%transfers + Q_delivered) / nDisp
        me%dj_spm_erosionStep = (me%j_spm%soilErosion + me%j_spm%bankErosion) / nDisp
        ! River deliveries enter spread over the displacements, like the other inputs: entering
        ! all at once, a reach whose volume is replaced several times a day was flushed seaward
        ! before the day ended, and the upper estuary showed no PFAS below a contaminated river.
        me%dj_spm_inflowStep = j_spm_delivered / nDisp
        ! Eroded PFAS scaled by the sediment transport capacity (setErosionYields), as in
        ! RiverReach, so it matches the eroded SPM that actually reaches the estuary
        call me%dj_sourcesStep%multiply_scalar(me%j_contaminant_soilErosion, 1.0_dp/nDisp)
        call me%dj_sourcesStep%add_scaled(me%j_contaminant_pointSources, 1.0_dp/nDisp)
        call me%dj_sourcesStep%add_scaled(me%j_contaminant_diffuseSources, 1.0_dp/nDisp)
        call me%dj_sourcesStep%add_scaled(me%j_contaminant_dissolvedRunoff, 1.0_dp/nDisp)
        call me%dj_inflowStep%multiply_scalar(j_contaminant_delivered, 1.0_dp/nDisp)
        call j_contaminant_delivered%finalise()
        ! Nothing exchanged with the reach below yet
        me%q_down = 0.0_dp
        call me%cont_ebb%multiply_scalar(me%m_contaminant, 0.0_dp)
        call me%cont_drawn%multiply_scalar(me%m_contaminant, 0.0_dp)
        if (.not. allocated(me%spm_ebb)) allocate(me%spm_ebb(C%nSizeClassesSpm))
        if (.not. allocated(me%spm_drawn)) allocate(me%spm_drawn(C%nSizeClassesSpm))
        me%spm_ebb = 0.0_dp
        me%spm_drawn = 0.0_dp

        call rslt%addToTrace("Updating " // trim(me%ref) // " on timestep #" // trim(str(t)))
        call LOGR%toFile(errors = .errors. rslt)
        call ERROR_HANDLER%trigger(errors = .errors. rslt)

        
        isLast = .true.
        if (associated(me%outflow%item)) then
            select type (dn => me%outflow%item)
                type is (EstuaryReach)
                    isLast = .false.
            end select
        end if
        if (.not. isLast) return

        nChain = 0
        allocate(chain(0))
        call collectEstuaryChain(me, chain, nChain)
        do d = 1, nDisp
            do k = 1, nChain
                select type (r => chain(k)%item)
                    type is (EstuaryReach)
                        call r%stepDisplacement(t, d)
                end select
            end do
            call me%stepDisplacement(t, d)
        end do
        do k = 1, nChain
            select type (r => chain(k)%item)
                type is (EstuaryReach)
                    call r%finishStep(t)
            end select
        end do
        call me%finishStep(t)
    end subroutine

    !> The estuary reaches that drain into this one, directly or through others, each after
    !! every reach above it (so stepping them in this order goes upstream first)
    recursive subroutine collectEstuaryChain(r, chain, n)
        class(Reach), intent(in) :: r
        type(ReachPointer), allocatable, intent(inout) :: chain(:)
        integer, intent(inout) :: n
        type(ReachPointer), allocatable :: tmp(:)
        integer :: i
        do i = 1, r%nInflows
            select type (up => r%inflows(i)%item)
                type is (EstuaryReach)
                    call collectEstuaryChain(up, chain, n)
                    if (n >= size(chain)) then
                        allocate(tmp(max(4, 2 * n)))
                        tmp(1:n) = chain(1:n)
                        call move_alloc(tmp, chain)
                    end if
                    n = n + 1
                    chain(n)%item => r%inflows(i)%item
            end select
        end do
    end subroutine

    !> One displacement of this time step, with the inputs set up by update
    subroutine stepDisplacementEstuaryReach(me, t, d)
        class(EstuaryReach), intent(inout) :: me
        integer, intent(in) :: t, d
        real(dp) :: dt, dQ_in, T_water
        real(dp) :: dj_spm_erosion(C%nSizeClassesSpm), dj_spm_inflow(C%nSizeClassesSpm)
        type(Contaminant) :: dj_sources, dj_inflow
        ! Local copies, so that no component of me is also passed as a separate argument
        dt = me%dtStep
        dQ_in = me%dQ_inStep
        T_water = me%T_waterStep
        dj_spm_erosion = me%dj_spm_erosionStep
        dj_spm_inflow = me%dj_spm_inflowStep
        call dj_sources%multiply_scalar(me%dj_sourcesStep, 1.0_dp)
        call dj_inflow%multiply_scalar(me%dj_inflowStep, 1.0_dp)
        call me%updateDisplacement(t, d, dt, dQ_in, dj_spm_erosion, dj_spm_inflow, dj_sources, dj_inflow, T_water)
        call dj_sources%finalise()
        call dj_inflow%finalise()
    end subroutine

    !> After the displacements: the time step's in-channel processes, biota and records
    subroutine finishStepEstuaryReach(me, t)
        class(EstuaryReach), intent(inout) :: me
        integer, intent(in) :: t
        type(Result) :: rslt
        integer :: i

        ! What was exchanged with the upstream estuary reaches, for the inflow records
        do i = 1, me%nInflows
            select type (up => me%inflows(i)%item)
                type is (EstuaryReach)
                    me%Q%inflow = me%Q%inflow - up%Q%outflow
                    me%j_spm%inflow = me%j_spm%inflow - up%j_spm%outflow
                    call me%j_contaminant_inflow%add(up%get_j_contaminant_outflow())
            end select
        end do
        if (allocated(me%bedSediment)) call me%bedSediment%report_stripped(me%ref, t, me%nDispStep)

        me%C_spm = divideCheckZero(me%m_spm, me%volume)

        ! Run the reactor's in-channel processes (partitioning, transformation, foam, atmosphere).

        if (.not. C%ignoreContaminant .and. .not. isZero(me%volume)) then
            ! Bed porewater partitioning/transformation and the dissolved
            ! sediment-water exchange, once per time step
            call me%exchangePfasWithBed(real(C%timeStep, dp))
            ! Refresh the reactor's copies of this step's volume, SPM, settling,
            ! temperature and surface (air-water interface) area before it runs
            call me%reactor%setState(me%volume, me%T_waterStep, me%C_spm, me%W_settle_spm, me%surfaceArea)
            call rslt%addErrors(.errors. me%reactor%update(dt=real(C%timeStep, dp)))
            call me%recordSurfaceLosses()
            ! me%reactor%contaminant IS a pointer to me%m_contaminant, so no copy is needed.
            if (me%volume > 0.0_dp) then
                me%C_dissolved = me%m_contaminant%m_dissolved / me%volume
            else
                me%C_dissolved = 0.0_dp
            end if
        end if

        do i = 1, me%nBiota
            ! Dietary exposure from the prey's current burden (food web)
            call update_diets(me%biota)
            call rslt%addErrors(.errors. me%biota(i)%update(t, me%m_contaminant%divideCheckZero(me%volume)))
        end do

        call rslt%addToTrace("Finishing " // trim(me%ref) // " on timestep #" // trim(str(t)))
        call LOGR%toFile(errors = .errors. rslt)
        call ERROR_HANDLER%trigger(errors = .errors. rslt)
    end subroutine

    subroutine updateDisplacementEstuaryReach(me, t, d, dt, dQ_in, dj_spm_erosion, dj_spm_inflow, &
                                              dj_contaminant_erosion_sources, dj_contaminant_inflow, T_water)
        class(EstuaryReach), intent(inout) :: me
        integer, intent(in) :: t, d
        real(dp), intent(in) :: dt, dQ_in
        real(dp), intent(in) :: dj_spm_erosion(:), dj_spm_inflow(:)
        type(Contaminant), intent(in) :: dj_contaminant_erosion_sources, dj_contaminant_inflow
        real(dp), intent(in) :: T_water
        real(dp) :: dQ_out, changeInVolume
        type(Contaminant) :: dj_contaminant_out
        type(Contaminant) :: dj_contaminant_in
        real(dp) :: spm_x(C%nSizeClassesSpm)           ! SPM sent to (+) or drawn from (-) the reach below [kg]
        real(dp) :: f_x                                ! Share of the source reach's water exchanged
        real(dp) :: q_up_net                           ! Net water from the upstream estuary reaches [m3]
        integer :: n_in                                ! Number of reaches flowing into the reach below
        integer :: i
        real(dp) :: dj_spm_deposit(C%nSizeClassesSpm), dj_spm_resus(C%nSizeClassesSpm)
        real(dp) :: dj_spm_deposit_perArea(C%nSizeClassesSpm), dj_spm_resus_perArea(C%nSizeClassesSpm)
        real(dp) :: tmp_dj_spm_resus_perArea(C%nSizeClassesSpm)
        type(Contaminant) :: dj_contaminant_deposit, dj_contaminant_resus
        type(Result) :: rslt
        type(Contaminant) :: dj_contaminant_deposit_perArea

        call rslt%addErrors(.errors. dj_contaminant_out%create())
        call rslt%addErrors(.errors. dj_contaminant_in%create())
        call rslt%addErrors(.errors. dj_contaminant_deposit%create())
        call rslt%addErrors(.errors. dj_contaminant_resus%create())

        call me%setDimensions((t-1)*C%timeStep/3600 + d*(int(dt)/3600))
        changeInVolume = me%changeInVolume((t-1)*24 + (d-1)*(int(dt)/3600), (t-1)*24 + d*(int(dt)/3600))
        ! What the upstream estuary reaches did in this displacement (they step first): water
        ! from (+) or to (-) them, the PFAS and SPM of their ebb, and what they drew up from this
        ! reach on their flood. The draws were taken from this reach's store as it stood at the
        ! end of the last displacement and capped at it, so removing them first cannot go below
        ! zero.
        q_up_net = 0.0_dp
        do i = 1, me%nInflows
            select type (up => me%inflows(i)%item)
                type is (EstuaryReach)
                    q_up_net = q_up_net + up%q_down
                    if (allocated(up%spm_drawn)) me%m_spm = me%m_spm - up%spm_drawn + up%spm_ebb
                    call me%m_contaminant%add_scaled(up%cont_drawn, -1.0_dp)
                    call me%m_contaminant%add(up%cont_ebb)
            end select
        end do
        me%m_spm = flushToZero(max(me%m_spm, 0.0_dp))
        call me%m_contaminant%clamp_negative()
        dQ_out = -(dQ_in + q_up_net) + changeInVolume
        call me%setResuspensionRate(abs(dQ_out) / dt, T_water)

        ! Erosion, sources and river inflow of this displacement
        me%m_spm = me%m_spm + dj_spm_erosion + dj_spm_inflow
        call me%m_contaminant%add(dj_contaminant_erosion_sources)
        call me%m_contaminant%add(dj_contaminant_inflow)

        ! Tidal exchange with the reach below, as one signed transfer [kg], positive to the
        ! reach below, recorded for it to read in this displacement
        me%q_down = -dQ_out
        call me%cont_ebb%multiply_scalar(me%m_contaminant, 0.0_dp)
        call me%cont_drawn%multiply_scalar(me%m_contaminant, 0.0_dp)
        me%spm_ebb = 0.0_dp
        me%spm_drawn = 0.0_dp
        spm_x = 0.0_dp
        call dj_contaminant_out%multiply_scalar(me%m_contaminant, 0.0_dp)
        if (dQ_out < 0.0_dp .and. me%volume - dQ_out > C%epsilon) then
            ! Ebb: the water leaving is a share of the water held before it left, i.e. the
            ! end-of-displacement volume plus the outflow. (Dividing by the end volume alone
            ! gave shares > 1 near low water, so shallow reaches emptied on every ebb.)
            f_x = min(1.0_dp, -dQ_out / (me%volume - dQ_out))
            spm_x = max(0.0_dp, me%m_spm) * f_x
            call dj_contaminant_out%multiply_scalar(me%m_contaminant, f_x)
            me%spm_ebb = spm_x
            call me%cont_ebb%multiply_scalar(dj_contaminant_out, 1.0_dp)
        else if (dQ_out > 0.0_dp .and. associated(me%outflow%item)) then
            ! Flood: draw up a share of the estuary reach below as it stood at the end of the
            ! last displacement (it steps after this one), capped so that all the reaches
            ! drawing from it together take no more than it holds. The sea is clean.
            select type (dn => me%outflow%item)
                type is (EstuaryReach)
                    if (dn%volume > C%epsilon .and. allocated(dn%m_contaminant%c) &
                        .and. allocated(me%cont_drawn%c)) then
                        f_x = min(1.0_dp, dQ_out / dn%volume)
                        n_in = max(1, dn%nInflows)
                        me%spm_drawn = min(max(0.0_dp, dn%m_spm) * f_x, max(0.0_dp, dn%m_spm) / n_in)
                        me%cont_drawn%c = min(max(0.0_dp, dn%m_contaminant%c) * f_x, &
                                              max(0.0_dp, dn%m_contaminant%c) / n_in)
                        me%cont_drawn%m_dissolved = sum(me%cont_drawn%c(:,:,PFAS_AQ))
                        spm_x = -me%spm_drawn
                        call dj_contaminant_out%multiply_scalar(me%cont_drawn, -1.0_dp)
                    end if
            end select
        end if
        me%m_spm = flushToZero(max(me%m_spm - spm_x, 0.0_dp))
        call me%m_contaminant%add_scaled(dj_contaminant_out, -1.0_dp)
        call me%m_contaminant%clamp_negative()

        ! Deposition, sized on the pool left after the exchange (so the deposit and the
        ! outflow can't both take the same sediment)
        dj_spm_deposit = min(me%k_settle * dt * max(0.0_dp, me%m_spm), max(0.0_dp, me%m_spm))

        ! Resuspension demand is a flux per m2 of bed [kg/m2]: Mf_bed_by_size is per m2.
        ! (It was divided by the bed area a second time, making it almost nil.)
        dj_spm_resus_perArea = flushToZero(me%k_resus * me%bedSediment%Mf_bed_by_size() * dt)
        dj_spm_deposit_perArea = divideCheckZero(dj_spm_deposit, me%bedArea)
        tmp_dj_spm_resus_perArea = dj_spm_resus_perArea

        if (C%includeBedSediment) then
            call rslt%addErrors(.errors. me%bedSediment%resuspend(tmp_dj_spm_resus_perArea))
            ! resuspend returns the demand it could not meet; the rest left the bed
            dj_spm_resus_perArea = dj_spm_resus_perArea - tmp_dj_spm_resus_perArea
            dj_spm_resus = dj_spm_resus_perArea * me%bedArea
            ! depositToBed takes an absolute mass [kg] and divides by bedArea itself, so it doesn't
            ! want the perArea version here
            call rslt%addErrors(.errors. me%depositToBed(dj_spm_deposit))
            if (.not. C%ignoreContaminant) then
                ! SPM-sorbed contaminant deposits in proportion to the SPM mass
                ! deposited (PFAS_SPM slot package) and is removed from the water. The
                ! fraction is of the SPM pool after inflow and outflow, the pool the PFAS
                ! store now matches.
                call me%m_contaminant%deposition(divideCheckZero(sum(dj_spm_deposit), sum(me%m_spm)), &
                                                 dj_contaminant_deposit)
                call me%m_contaminant%add_scaled(dj_contaminant_deposit, -1.0_dp)

                ! One matrix per displacement: normalise delta_sed (filled with raw masses
                ! by resuspend/deposit) into transfer coefficients, move the deposit into
                ! the bed and the resuspended layers' PFAS into the resuspension pool,
                ! then export that pool to the water (absolute kg)
                call me%bedSediment%getmatrix(dj_spm_deposit_perArea, dj_spm_resus_perArea)
                if (me%bedArea > C%epsilon) then
                    dj_contaminant_deposit_perArea = dj_contaminant_deposit * (1.0_dp / me%bedArea)
                else
                    call rslt%addErrors(.errors. dj_contaminant_deposit_perArea%create())
                end if
                call rslt%addErrors(.errors. me%bedSediment%transferContaminant(dj_contaminant_deposit_perArea))
                call rslt%addErrors(.errors. me%bedSediment%resuspend_spm(me%bedArea, dj_contaminant_resus))
                call me%m_contaminant%add(dj_contaminant_resus)

                call me%m_contaminant%clamp_negative()
            end if
            ! The suspended sediment that settled leaves the water, and the resuspended
            ! sediment enters it. Neither was applied before: settled sediment was created
            ! in the bed and resuspended sediment vanished.
            me%m_spm = flushToZero(max(me%m_spm - dj_spm_deposit + dj_spm_resus, 0.0_dp))
        else
            ! No bed: nothing settles or resuspends
            dj_spm_deposit = 0.0_dp
            dj_spm_resus = 0.0_dp
        end if

        me%Q%outflow = me%Q%outflow + dQ_out
        me%j_spm%outflow = me%j_spm%outflow - spm_x                 ! legacy SPM convention: outflow -ve
        call me%j_contaminant_outflow%add(dj_contaminant_out)
        me%j_spm%deposition = me%j_spm%deposition - dj_spm_deposit
        me%j_spm%resuspension = me%j_spm%resuspension + dj_spm_resus
        call me%j_contaminant_deposition%add_scaled(dj_contaminant_deposit, -1.0_dp)
        call me%j_contaminant_resuspension%add(dj_contaminant_resus)

        call dj_contaminant_out%finalise()
        call dj_contaminant_in%finalise()
        call dj_contaminant_deposit%finalise()
        call dj_contaminant_deposit_perArea%finalise()
        call dj_contaminant_resus%finalise()

        call rslt%addToTrace("Updating time displacement #" // trim(str(d)))
        call rslt%addToTrace("Updating " // trim(me%ref) // " on timestep #" // trim(str(t)))
        call LOGR%toFile(errors = .errors. rslt)
        call ERROR_HANDLER%trigger(errors = .errors. rslt)
    end subroutine

    subroutine setDimensions(me, tHours)
        class(EstuaryReach), intent(inout) :: me
        integer, intent(in) :: tHours
        me%depth = me%calculateDepth(tHours)
        me%xsArea = me%depth * me%width
        me%bedArea = me%width * me%length * me%f_m
        if (allocated(me%bedSediment)) call me%bedSediment%set_area(me%bedArea)
        me%surfaceArea = me%bedArea
        me%volume = me%depth * me%width * me%length * me%f_m
    end subroutine

    function changeInVolume(me, tStart, tFinal) result(volChange)
        class(EstuaryReach), intent(in) :: me
        integer, intent(in) :: tStart, tFinal
        real(dp) :: volChange
        volChange = (me%calculateDepth(tFinal) - me%calculateDepth(tStart)) * &
                    me%width * me%length * me%f_m
    end function

    function parseInputDataEstuaryReach(me) result(rslt)
        class(EstuaryReach), intent(inout) :: me
        type(Result) :: rslt
        me%distanceToMouth = me%calculateDistanceToMouth(DATASET%x(me%x), DATASET%y(me%y), &
                                                        DATASET%estuaryMeanderingFactor, &
                                                        DATASET%estuaryMouthCoords(1), &
                                                        DATASET%estuaryMouthCoords(2))
        me%width = DATASET%estuaryWidthExpA * exp(-DATASET%estuaryWidthExpB * me%distanceToMouth)
        me%meanDepth = DATASET%estuaryMeanDepthExpA * exp(-DATASET%estuaryMeanDepthExpB * me%distanceToMouth)
        me%f_m = DATASET%estuaryMeanderingFactor
        me%alpha_hetero = DATASET%estuaryAttachmentEfficiency
        me%alpha_resus = DATASET%resuspensionAlpha(me%x, me%y)
        me%beta_resus = DATASET%resuspensionBeta(me%x, me%y)
        me%a_stc = DATASET%sedimentTransport_a(me%x, me%y)
        me%b_stc = DATASET%sedimentTransport_b(me%x, me%y)
        me%c_stc = DATASET%sedimentTransport_c(me%x, me%y)
        me%T_water = DATASET%waterTemperature
        call rslt%addErrors(.errors. me%parseInflowsAndOutflow())
        call me%setReachLengthAndSlope()
        call rslt%addToTrace('Parsing input data')
    end function

    function calculateDistanceToMouth(me, x, y, f, x_mouth, y_mouth) result(distanceToMouth)
        class(EstuaryReach), intent(in) :: me
        real, intent(in) :: x, y, f, x_mouth, y_mouth
        real :: distanceToMouth
        distanceToMouth = f * sqrt((x_mouth - x)**2 + (y_mouth - y)**2)
    end function

    function calculateDepth(me, tHours) result(depth)
        class(EstuaryReach), intent(in) :: me
        integer, intent(in) :: tHours
        real(dp) :: depth
        depth = DATASET%estuaryTidalS2 * cos(2.0_dp*C%pi*tHours/12.0_dp) + &
                DATASET%estuaryTidalM2 * cos(2.0_dp*C%pi*tHours/12.42_dp) + &
                (0.75_dp) * ((me%distanceToMouth * DATASET%estuaryTidalM2 ** 2) / &
                (me%meanDepth * 22356.0_dp * sqrt(9.81_dp * me%meanDepth))) * &
                cos(2*C%pi*tHours/6.21_dp) + me%meanDepth
        if (depth < 0) depth = 0.0_dp
    end function

    function calculateVelocity(me, D, Q, W) result(v)
        class(EstuaryReach), intent(in) :: me
        real(dp), intent(in) :: D, Q, W
        real(dp) :: v
        if (isZero(Q) .or. isZero(W) .or. isZero(D)) then
            v = 0.0_dp
        else
            v = Q / (W * D)
        end if
    end function

    subroutine finaliseEstuaryReach(me)
        class(EstuaryReach), intent(inout) :: me
        integer :: i
        call me%WaterBody%finalise()
        if (allocated(me%biota)) then
            do i = 1, me%nBiota
                call me%biota(i)%finalise()
            end do
            deallocate(me%biota)
        end if
        if (allocated(me%biotaIndices)) deallocate(me%biotaIndices)
        if (allocated(me%bedSediment)) then
            call me%bedSediment%finalise()
            deallocate(me%bedSediment)
        end if
        if (allocated(me%reactor)) then
            call me%reactor%finalise()
            deallocate(me%reactor)
        end if
    end subroutine
end module