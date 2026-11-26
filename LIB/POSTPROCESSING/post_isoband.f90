!> \brief Band refinement around an iso-value: keep only the blocks that contain the iso-surface and
!! refine them (wavelet prolongation of order X for CDFX0/CDFXY) to level J_target, so the surface can be
!! extracted on a much finer grid than the one the field is stored on, without ever building the dense grid.
!! WABBIT's coarse extension is applied to the loaded field first, so that blocks next to each other stay consistent.
!! Coarse extension only: with J_target at or below the coarsest level of the file (e.g. --J_target=0) nothing is refined: the
!! field is read and coarse extended, the blocks without the iso-value are discarded and the rest is written.
!! The input file is never overwritten: the routine aborts at the start if the output is the same file.
!!
!! Why do we need this? Because the iso-surface crossing CF-interfaces can be inconsistent and visual streaks occur.
subroutine post_isoband(params)
    use module_globals
    use module_mesh
    use module_params
    use module_mpi
    use module_helpers
    use module_forestMetaData
    use mpi

    implicit none

    type (type_params), intent(inout)   :: params
    character(len=chuge)                :: fname, fname_out
    character(len=chuge), allocatable   :: str_box(:)
    real(kind=rk), allocatable          :: hvy_block(:, :, :, :, :), hvy_tmp(:, :, :, :, :)
    real(kind=rk)                       :: time, domain(1:3), iso, margin, box(1:6), x0(1:3), dx(1:3), vmin, vmax, w
    integer(kind=ik)                    :: iteration, tc_length, Bs(1:3), dim, J, g, tree_ID = 1
    integer(kind=ik)                    :: k, lgt_id, hvy_id, Nfile, lo, hi(1:3), counts(1:2), ierr
    logical                             :: help1, help2, help3, same_file, refined

    ! this routine works only on one tree
    allocate( hvy_n(1), lgt_n(1) )

    call get_cmd_arg( "--help", help1, default=.false. )
    call get_cmd_arg( "--h", help2, default=.false. )
    call get_cmd_arg( "-h", help3, default=.false. )
    if (help1 .or. help2 .or. help3) then
        if (params%rank==0) then
            write(*,'(A)') "-----------------------------------------------------------"
            write(*,'(A)') " Wabbit isoband: refine the field to level J only around an iso-value"
            write(*,'(A)') "-----------------------------------------------------------"
            write(*,'(A)') " [mpirun -n N] ./wabbit-post --isoband --file=in.h5 --iso=0.4 --J_target=8 --blocks_per_rank=S --wavelet=CDF42 --output=out.h5"
            write(*,'(A)') ""
            write(*,'(A)') " --file, --output  - input field (3D, one component) and output file (only the kept blocks, default isoband.h5)."
            write(*,'(A)') "                      Aborts at the start if the output is the input file (also by another path or a link)."
            write(*,'(A)') " --iso             - iso-value; blocks without it between their node values are discarded"
            write(*,'(A)') " --J_target        - level the kept blocks are refined to (default: max_level stored in the file; blocks already finer than J are kept unrefined)"
            write(*,'(A)') "                      Coarse extension only: J at or below the coarsest level of the file (--J_target=0 always is) refines nothing:"
            write(*,'(A)') "                      read, coarse extension, discard the blocks without iso, write the rest on their own levels (--margin unused)."
            write(*,'(A)') " --wavelet=CDF42   - CDFX0 or CDFXY, use the one of the run: prolongation of order X (CDF20 linear); X and Y also set"
            write(*,'(A)') "                      the coarse extension applied to the loaded field (CDF40 and CDF42 therefore give different values)"
            write(*,'(A)') " --margin=0.25     - blocks below J are kept if iso lies within [min - m*(max-min), max + m*(max-min)]"
            write(*,'(A)') "                      of their nodes (+1 node ring), as the prolongation overshoots; 0 = strict"
            write(*,'(A)') " --blocks_per_rank=S - block slots per rank (default: 8/7 * blocks of the file / N + 64). Needed: S >= 8/7 * blocks of the file / N"
            write(*,'(A)') "                      (the coarse extension builds all mother blocks), and about 1.3 * (kept blocks at J) / N"
            write(*,'(A)') "                      + 7 * (blocks refined per batch) / N. The kept blocks at J are about 4**(J-l) times the"
            write(*,'(A)') "                      blocks of level l < J that contain the iso-surface (the log of a first run on a lower J or a --box shows the counts)."
            write(*,'(A)') "                      Memory is about 145 kB per slot and rank (Bs=16, CDF42). While the coarse extension runs, a work array adds"
            write(*,'(A)') "                      111 kB for every block then present (8/7 of the file; freed before the refinement). Choose N (mpirun -n) so that"
            write(*,'(A)') "                      both fit into the memory per core. Fewer slots only mean smaller batches; ghost nodes are not synced during refinement."
            write(*,'(A)') " --box=x0,x1,y0,y1,z0,z1 - optional: keep only blocks touching this box"
            write(*,'(A)') " Blocks on J or finer are kept only if iso lies strictly inside their own nodes. Memory: all blocks of the"
            write(*,'(A)') " file are read, the slots are set by this option, not by --memory."
            write(*,'(A)') " Coarse extension: the loaded field is changed in blocks with a coarser neighbor, within 11 points of it (CDF42), so"
            write(*,'(A)') " that they carry no wavelet details there. Next to such a level jump the surface comes from this modified field; blocks"
            write(*,'(A)') " sharing a node then agree on it up to round-off. Meant for Bs >= 'CE minimum BS for decoupling' printed at the start."
            write(*,'(A)') "-----------------------------------------------------------"
        end if
        return
    endif

    call get_cmd_arg( "--file", fname, "none" )
    call get_cmd_arg( "--output", fname_out, "isoband.h5" )
    call get_cmd_arg( "--iso", iso, default=huge(1.0_rk) )
    call get_cmd_arg( "--margin", margin, default=0.25_rk )
    call get_cmd_arg( "--wavelet", params%wavelet, default="CDF42" )
    call get_cmd_arg( "--box", str_box )
    if (iso > 0.5_rk*huge(1.0_rk)) call abort(261124, "--iso must be given")
    box = (/-huge(1.0_rk), huge(1.0_rk), -huge(1.0_rk), huge(1.0_rk), -huge(1.0_rk), huge(1.0_rk)/)
    if (allocated(str_box)) then
        if (size(str_box) /= 6) call abort(261124, "--box needs 6 values x0,x1,y0,y1,z0,z1")
        do k = 1, 6
            read(str_box(k), *) box(k)
        enddo
    endif

    call check_file_exists( fname )
    ! The output must not overwrite the input, also under another name (relative/absolute path, symlink, hard link): gfortran's
    ! INQUIRE by file name looks for a unit connected to the same file by device and inode, not by name. So connect the input
    ! and ask for the output. Rank 0 only, like check_file_exists; nothing can be saved without it (the save is collective).
    if (params%rank==0) then
        open(newunit=k, file=trim(adjustl(fname)), status="old", action="read")
        inquire(file=trim(adjustl(fname_out)), opened=same_file)
        close(k)
        if (same_file) call abort(261126, "isoband: --output="//trim(adjustl(fname_out))//" is the input file, choose another --output")
    endif
    call read_attributes(fname, lgt_n(tree_ID), time, iteration, domain, Bs, tc_length, dim, &
    periodic_BC=params%periodic_BC, symmetry_BC=params%symmetry_BC)
    if (dim /= 3) call abort(261124, "--isoband works on 3D data only")
    call get_cmd_arg( "--J_target", J, default=tc_length )

    ! in postprocessing the parameter struct has to be filled by hand (see sparse_to_dense.f90)
    params%dim = dim
    params%Bs = Bs
    params%domain_size = domain
    params%domainSizeCropped = domain
    params%Jmax = max(J, tc_length)
    params%Jmin = 1
    params%n_eqn = 1
    params%block_distribution = "sfc_hilbert"
    allocate(params%butcher_tableau(1,1))
    call setup_wavelet(params, params%g, params%g_rhs)   ! g = minimal ghost width of this wavelet
    g = params%g

    ! The sync buffers are allocated for every slot (worst case), so the slots are set here and not by --memory. Default: the
    ! blocks of the file (all are read, spread over the ranks) and their mothers (coarse extension) + room for a few refinements;
    ! the kept blocks on J must also fit (about 4x the iso blocks per level above the file), so give --blocks_per_rank for J above
    ! the finest level of the file. hvy_tmp (one component) is the work array of the coarse extension.
    Nfile = lgt_n(tree_ID)
    call get_cmd_arg( "--blocks_per_rank", params%number_blocks, default=ceiling(8.0_rk*real(Nfile, kind=rk)/(7.0_rk*real(params%number_procs, kind=rk))) + 64 )
    call allocate_forest(params, hvy_block, hvy_tmp=hvy_tmp, neqn_hvy_tmp=1)
    if (params%rank==0) write(*,'("isoband: ",i0," blocks in file, Bs=",i0,", g=",i0,", wavelet ",A,", predictor ",A,", ",i0," slots/rank")') &
    Nfile, Bs(1), g, trim(params%wavelet), trim(params%order_predictor), params%number_blocks

    ! Coarse extension (CE) of the loaded field with WABBIT's own routine: adapt_tree without coarsening, on the full tree
    ! (as recommended in coarseExtensionUpdate_tree.f90). Leaf blocks with a coarser neighbor lose their wavelet details near it,
    ! there their nodes become the interpolation of the nodes the coarser side knows. All other blocks keep their values.
    call readHDF5vct_tree( (/fname/), params, hvy_block, tree_ID, synchronize_ghosts=.false. )
    params%useCoarseExtension = .true.   ! also for CDFX0: it needs zero details at the level jumps too
    call adapt_tree( time, params, hvy_block, tree_ID, "nothing (external)", hvy_tmp, ignore_coarsening=.true. )
    deallocate(hvy_tmp)
    ! The only sync after the CE. adapt_tree ends with a low-pass filtered one; ignore_Filter: ghost values from finer neighbors
    ! are the stored values of the finer block, so the coarser side holds exactly the nodes the finer block interpolates from.
    call sync_ghosts_tree( params, hvy_block, tree_ID, ignore_Filter=.true. )

    ! All blocks start as "new" (status REF_FRESHLY_REFINED). The levels below J are refined one after the other, lowest first,
    ! in batches until a level is done: discard the new blocks without the iso-value (first the file blocks, then daughters),
    ! balance the kept ones, refine as many blocks of the level as free slots allow (7 extra slots per block).
    ! NO ghost sync from here on. After the CE and its sync, the arrays (including ghost nodes) of any two blocks of the same level
    ! agree where they overlap: file blocks by the sync; a file block and the daughter of a coarser neighbor because the file block
    ! has no details there, i.e. holds the same interpolation (CDF42: removed up to 5 / 7 points from a coarser minus / plus
    ! side, g = 4; CDFX0 only up to g-1 from a minus side). Daughters of agreeing arrays agree again (a daughter's ghost layer
    ! needs at most the same number of ghost points of the mother), so this holds on every level up to J: shared nodes of kept
    ! blocks are equal up to round-off, also if the block owning them is absent (hole), where no sync could write them.
    ! refineBlock sets all points of a daughter (never old memory of the slot), and balancing moves whole blocks with ghost nodes,
    ! so values do not depend on the batches (--blocks_per_rank, ranks).
    do k = 1, hvy_n(tree_ID)
        call hvy2lgt( lgt_id, hvy_active(k, tree_ID), params%rank, params%number_blocks )
        lgt_block(lgt_id, IDX_REFINE_STS) = REF_FRESHLY_REFINED
    enddo

    refined = .false.
    do
        do k = 1, hvy_n(tree_ID)
            hvy_id = hvy_active(k, tree_ID)
            call hvy2lgt( lgt_id, hvy_id, params%rank, params%number_blocks )
            if (lgt_block(lgt_id, IDX_REFINE_STS) /= REF_FRESHLY_REFINED) cycle

            ! node range tested: own nodes g+1..g+Bs+1 (+1 = shared plane, a ghost node). Below J plus a ring of 1 node, limited by the array
            w = margin
            lo = g + 1
            hi = g + Bs + 1
            if (lgt_block(lgt_id, IDX_MESH_LVL) < J) then
                lo = max(g, 1)
                hi = min(g + Bs + 2, Bs + 2*g)
            else
                w = 0.0_rk
            endif
            vmin = minval(hvy_block(lo:hi(1), lo:hi(2), lo:hi(3), 1, hvy_id))
            vmax = maxval(hvy_block(lo:hi(1), lo:hi(2), lo:hi(3), 1, hvy_id))
            call get_block_spacing_origin( params, lgt_id, x0, dx )

            if ( iso > vmin - w*(vmax-vmin) .and. iso < vmax + w*(vmax-vmin) .and. all(x0 < box(2:6:2)) &
            .and. all(x0 + Bs*dx > box(1:5:2)) ) then
                lgt_block(lgt_id, IDX_REFINE_STS) = 0
            else
                lgt_block(lgt_id, :) = -1       ! frees the slot
            endif
        enddo
        call synchronize_lgt_data( params, refinement_status_only=.false. )
        call createActiveSortedLists_tree( params, tree_ID )
        ! the kept blocks sit where the file chunks were (the iso-surface is in a few of them): spread them over the ranks.
        ! allow_incomplete_tree: the tree has holes, the neighbour search inside the balancing must tolerate them.
        call balanceLoad_tree( params, hvy_block, tree_ID, full_tree_grid=.true., allow_incomplete_tree=.true. )

        lo = minActiveLevel_tree(tree_ID)

        ! flag a batch: blocks of level lo while free slots remain; counts = (blocks below J, blocks flagged)
        counts = 0
        do k = 1, hvy_n(tree_ID)
            call hvy2lgt( lgt_id, hvy_active(k, tree_ID), params%rank, params%number_blocks )
            if (lgt_block(lgt_id, IDX_MESH_LVL) >= J) cycle
            counts(1) = counts(1) + 1
            ! only the lowest level present is refined in one batch: this keeps the blocks present 2:1 balanced
            if (lgt_block(lgt_id, IDX_MESH_LVL) > lo) cycle
            if (7*(counts(2)+1) <= params%number_blocks - hvy_n(tree_ID)) then
                lgt_block(lgt_id, IDX_REFINE_STS) = +1
                counts(2) = counts(2) + 1
            endif
        enddo
        call MPI_Allreduce(MPI_IN_PLACE, counts, 2, MPI_INTEGER4, MPI_SUM, WABBIT_COMM, ierr)
        if (params%rank==0) write(*,'("isoband: ",i0," blocks kept (",i0," on rank 0, levels ",i0,"..",i0,"), refining ",i0," of ",i0," blocks below J")') &
        lgt_n(tree_ID), hvy_n(tree_ID), minActiveLevel_tree(tree_ID), maxActiveLevel_tree(tree_ID), counts(2), counts(1)
        if (counts(1) == 0) exit
        if (counts(2) == 0) call abort(261124, "isoband: out of block slots. Use --box or a lower --J_target.")

        call synchronize_lgt_data( params, refinement_status_only=.true. )
        call refinement_execute_tree( params, hvy_block, tree_ID )
        call createActiveSortedLists_tree( params, tree_ID )
        refined = .true.
    enddo
    if (lgt_n(tree_ID) == 0) call abort(261124, "isoband: no block contains the iso-value (or box) - nothing to write")
    if (.not. refined .and. params%rank==0) write(*,'("isoband: no kept block is below J=",i0,", no refinement needed: coarse extension and band only")') J

    call saveHDF5_tree( fname_out, time, iteration, 1, params, hvy_block, tree_ID, no_sync=.true. )

    if (params%rank==0) write(*,'("isoband: wrote ",i0," blocks to ",A)') lgt_n(tree_ID), trim(fname_out)
    call deallocate_forest(params, hvy_block)
end subroutine post_isoband
