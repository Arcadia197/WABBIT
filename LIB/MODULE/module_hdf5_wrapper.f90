!> \brief Read a field from a file
!> \note a single file can contain many arrays, if required
!!
!! |INPUT      |                                                                  |
!! |-----------|------------------------------------------------------------------|
!! |filename   |     file to write to/read from                                   |
!! |dsetname   |     datasetname, i.e. the name of the array in the file          |
!! |field      |     actual data (ALLOCATED!!!)                                   |
!! |rared      |     lower bounds of memory portion hold by the CPU               |
!! |rbred      |     upper bounds of memory portion hold by the CPU               |
!!                   \note rared and rbred are 1:3 arrays. if running on one proc
!!                   they are rared=(/0,0,0/) rbred=(/nx-1,ny-1,nz-1/). If the data
!!                   is distributed among procs, each proc has to indicate which
!!                   portion of the array it holds \n
!! |OUTPUT     |                                                                  |
!! |-----------|------------------------------------------------------------------|
!! |field      |     data read from file/written to file                          |
! ********************************************************************************************

module module_hdf5_wrapper
    use hdf5
    use mpi
    use module_params       ! global parameters
    use module_globals

    implicit none

    ! Precision of doubles
    character(len=cshort) :: field_precision = "double" !"single"
    integer(kind=hsize_t), parameter :: max_chunk = 128

    ! interface for writing attributes. an attribute is an object which is attached
    ! to a dataset, in our case a array saved in the file. we put useful information
    ! in attributes, for example the time, resolution and domain size
    ! both routines take vector values input
    interface write_attribute
        module procedure write_attrib_dble, write_attrib_int, write_attrib_str
    end interface

    ! we can also read attributes from existing files and datasets. thus, for example
    ! when reading a field from file, we check the attribute nxyz for the size,
    ! so we know how much memory to allocate
    interface read_attribute
        module procedure read_attrib_dble, read_attrib_dble2, read_attrib_int, read_attrib_int2
    end interface read_attribute

    interface read_dset_mpi_hdf5
      module procedure read_int_dset_mpi_hdf5_1D, read_dble_dset_mpi_hdf5_1D, &
        read_int_dset_mpi_hdf5_2D, read_dble_dset_mpi_hdf5_2D, &
        read_int_dset_mpi_hdf5_3D, read_dble_dset_mpi_hdf5_3D, &
        read_int_dset_mpi_hdf5_4D, read_dble_dset_mpi_hdf5_4D, &
        read_long_dset_mpi_hdf5_1D
    end interface read_dset_mpi_hdf5

    interface write_dset_mpi_hdf5
      module procedure write_int_dset_mpi_hdf5_1D, write_dble_dset_mpi_hdf5_1D, &
        write_int_dset_mpi_hdf5_2D, write_dble_dset_mpi_hdf5_2D, &
        write_int_dset_mpi_hdf5_3D, write_dble_dset_mpi_hdf5_3D, &
        write_int_dset_mpi_hdf5_4D, write_dble_dset_mpi_hdf5_4D, &
        write_long_dset_mpi_hdf5_1D
    end interface write_dset_mpi_hdf5

contains

  !-----------------------------------------------------------------------------
  ! name of the file a handle (file, dataset, ...) belongs to, for error messages
  !-----------------------------------------------------------------------------
  function hdf5_filename(obj_id)
    implicit none
    integer(hid_t), intent(in) :: obj_id
    character(len=1024) :: hdf5_filename
    integer(size_t) :: name_len
    integer :: error

    hdf5_filename = ' '
    call h5fget_name_f(obj_id, hdf5_filename, name_len, error)
    if (error /= 0) hdf5_filename = '(unknown file name)'
  end function hdf5_filename

  !-----------------------------------------------------------------------------
  ! abort if a HDF5 call failed (error /= 0). HDF5 does not stop the code by itself,
  ! all following calls would just fail as well. Any rank may call this alone:
  ! abort uses MPI_ABORT, which stops all ranks.
  !-----------------------------------------------------------------------------
  subroutine check_hdf5(error, file_id, what)
    implicit none
    integer, intent(in) :: error
    integer(hid_t), intent(in) :: file_id
    character(len=*), intent(in) :: what

    if (error /= 0) then
        call abort(261126, "ERROR: HDF5 failed: "//what//" | file: "//trim(hdf5_filename(file_id)))
    endif
  end subroutine check_hdf5

  !-----------------------------------------------------------------------------
  ! a missing attribute is replaced by an assumed or deduced value: print a warning on
  ! rank 0, only once per file and attribute (the same file is often read several times).
  ! Does nothing if warn_if_missing is absent or false.
  !-----------------------------------------------------------------------------
  subroutine warn_missing_attribute(file_id, dsetname, aname, value_used, warn_if_missing)
    implicit none
    integer(hid_t), intent(in) :: file_id
    character(len=*), intent(in) :: dsetname, aname, value_used
    logical, intent(in), optional :: warn_if_missing

    character(len=1024+cshort), save :: warned(1:100) = ' '   ! if full, warnings may repeat
    integer, save :: n_warned = 0
    character(len=1024+cshort) :: key
    integer :: rank, ierr

    if (.not. present(warn_if_missing)) return
    if (.not. warn_if_missing) return
    call MPI_Comm_rank(WABBIT_COMM, rank, ierr)
    if (rank /= 0) return

    key = trim(hdf5_filename(file_id))//" "//aname
    if (any(warned(1:n_warned) == key)) return
    if (n_warned < size(warned)) then
        n_warned = n_warned + 1
        warned(n_warned) = key
    endif

    write(*,'(A)') "WARNING: attribute '"//trim(aname)//"' of dataset '"//trim(dsetname)//"' is missing, using value "// &
    trim(value_used)//" | file: "//trim(hdf5_filename(file_id))
  end subroutine warn_missing_attribute

  !-----------------------------------------------------------------------------
  ! open an hdf5 file with parallel (MPI-IO) access, return handle file_id
  !   overwrite=.true.  : to write. The file is created, an existing one is overwritten.
  !                     If that is not possible, the code aborts.
  !   overwrite=.false. : to read. The file is opened read-only and is never created;
  !                     if it is missing or cannot be opened, the code aborts.
  !-----------------------------------------------------------------------------
  subroutine open_file_hdf5(filename, file_id, overwrite)
    implicit none
    integer(hid_t), intent(out) ::  file_id
    character(len=*), intent (in) :: filename
    logical, intent(in) :: overwrite

    integer(hid_t) :: plist_id
    integer  :: error
    
    ! Initialize HDF5 library and Fortran interfaces.
    call h5open_f(error)
    ! Setup file access property list with parallel I/O access.
    ! this sets up a property list (plist_id) with standard values for
    ! FILE_ACCESS
    call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, error)
    ! Modify the property list and store the MPI IO comminucator
    ! information in the file access property list
    call h5pset_fapl_mpio_f(plist_id, WABBIT_COMM, MPI_INFO_NULL, error)

    !---------------------------------------------------------------------------
    ! open the file
    !---------------------------------------------------------------------------
    if (overwrite) then
        ! create the file collectively, an existing file is overwritten
        call h5fcreate_f(trim(adjustl(filename)), H5F_ACC_TRUNC_F, file_id, error, access_prp = plist_id)
        ! without a valid handle nothing is written, and an existing file keeps its old content
        if (error /= 0) then
            call abort(261126, "ERROR: cannot create/overwrite HDF5 file for writing (no write permission, missing &
            &directory, disk full or quota?): "//trim(adjustl(filename)))
        endif
    else
        ! read only: the file on disk cannot be modified or created through this handle
        call h5fopen_f(trim(adjustl(filename)), H5F_ACC_RDONLY_F, file_id, error, access_prp = plist_id)
        ! checked on every rank: without a valid handle all following reads fail silently
        if (error /= 0) then
            call abort(261126, "ERROR: cannot open HDF5 file for reading (missing, no read permission or not a valid &
            &HDF5 file): "//trim(adjustl(filename)))
        endif
    endif

    ! this closes the property list plist_id (we'll re-use it)
    call h5pclose_f(plist_id, error)
  end subroutine open_file_hdf5

  !-----------------------------------------------------------------------------
  ! close a file handle. Aborts if that fails: buffered data may then not be on disk.
  !-----------------------------------------------------------------------------
  subroutine close_file_hdf5(file_id)
    implicit none
    integer(hid_t),intent(inout) ::  file_id

    integer :: error
    character(len=1024) :: fname

    ! the name cannot be queried anymore after closing
    fname = hdf5_filename(file_id)
    !!! Close dataspaces:
    call h5fclose_f(file_id, error) ! Close the file.
    if (error /= 0) then
        call abort(261126, "ERROR: HDF5 failed: close file, its content may be incomplete (disk full or quota?) &
        &| file: "//trim(fname))
    endif
    call h5close_f(error) ! Close Fortran interfaces and HDF5 library.
  end subroutine close_file_hdf5

  !-----------------------------------------------------------------------------
  ! open an existing hdf5 file without MPI-IO, return handle file_id. Always
  ! read-only (overwrite is not used); if the file cannot be opened, the code aborts.
  !-----------------------------------------------------------------------------
  subroutine open_file_hdf5_serial(filename, file_id, overwrite)
      implicit none
      integer(hid_t),intent(out) ::  file_id
      character(len=*), intent (in) :: filename
      logical, intent(in) :: overwrite

      integer(hid_t) :: plist_id
      integer :: error
      logical :: exist

      ! Initialize HDF5 library and Fortran interfaces.
      call h5open_f(error)

      call h5fopen_f(trim(adjustl(filename)), H5F_ACC_RDONLY_F, file_id, error)
      if (error /= 0) then
          call abort(261126, "ERROR: cannot open HDF5 file for reading (missing, no read permission or not a valid &
          &HDF5 file): "//trim(adjustl(filename)))
      endif

  end subroutine open_file_hdf5_serial


  !-----------------------------------------------------------------------------
  ! close a file handle.
  !-----------------------------------------------------------------------------
  subroutine close_file_hdf5_serial(file_id)
      implicit none
      integer(hid_t),intent(inout) ::  file_id

      integer :: error
      !!! Close dataspaces:
      call h5fclose_f(file_id, error) ! Close the file.
      call h5close_f(error) ! Close Fortran interfaces and HDF5 library.
  end subroutine close_file_hdf5_serial


  subroutine get_size_datafield(datarank, file_id, dsetname, dims_file)
    implicit none
    integer, intent(in)                       :: datarank ! Data dimensionality

    integer(hid_t), intent(in)                :: file_id
    character(len=*),intent(in)               :: dsetname
    integer(hsize_t), dimension(datarank)     :: dims_file, dims_dummy
    integer(hid_t)                            :: dset_id       ! dataset identifier
    integer(hid_t)                            :: filespace     ! dataspace identifier in file
    integer                                   :: error  ! error flags

    ! Open an existing dataset.
    call h5dopen_f(file_id, dsetname, dset_id, error)
    ! get its dataspace
    call h5dget_space_f(dset_id, filespace, error)
    ! get the dimensions of the field in the file
    call h5sget_simple_extent_dims_f(filespace, dims_file, dims_dummy, error)
    ! Close dataset
    call h5dclose_f(dset_id, error)
  end subroutine get_size_datafield


  subroutine get_rank_datafield(file_id, dsetname, datarank)
    implicit none
    ! returns dimensionality (datarank) of the array in the file (e.g. 4D array)
    integer, intent(out)             :: datarank ! Data dimensionality
    integer(hid_t), intent(in)       :: file_id
    character(len=*),intent(in)      :: dsetname
    integer(hid_t)                   :: dset_id       ! dataset identifier
    integer(hid_t)                   :: filespace     ! dataspace identifier in file
    integer                          :: error  ! error flags

    ! Open an existing dataset.
    call h5dopen_f(file_id, dsetname, dset_id, error)
    ! get its dataspace
    call h5dget_space_f(dset_id, filespace, error)
    ! get the dimensions of the field in the file
    call h5sget_simple_extent_ndims_f(filespace, datarank, error)
    ! Close dataset
    call h5dclose_f(dset_id, error)
  end subroutine get_rank_datafield


  ! This function call is massive, but since every read or write of dataset
  ! does the same thing this ensures it works for all
  !> \brief Common preparations for dataset read or writes with HDF5
  subroutine prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, memspace, plist_id, &
    file_precision, dims_global, dims_local, file_mode)

    implicit none
    integer, intent(in)                     :: datarank         !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU


    integer(hid_t), intent(out) :: dset_id   !< dataset identifier
    integer(hid_t), intent(out) :: filespace !< dataspace identifier in file
    integer(hid_t), intent(out) :: memspace  !< dataspace identifier in memory
    integer(hid_t), intent(out) :: plist_id  !< property list identifier

    integer(hid_t), intent(in)  :: file_precision  !< file precision for saving
    !> Prepare for reading or writing: "r" - read, "w" - write, "f" - force-write
    character, intent(in)       :: file_mode

    integer(hsize_t), dimension(datarank)              :: dims_file, dims_dummy
    integer(hsize_t), dimension(datarank), intent(out) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank), intent(out) :: dims_local  !< hyperslab dimensions
    integer(hsize_t), dimension(datarank)              :: chunk_dims  !< chunk dimensions
    integer(hsize_t), dimension(datarank)              :: h5_count  !< how many blocks to select from dataspace
    integer(hssize_t), dimension(datarank)             :: h5_offset  !< offset, set after lbounds
    !> stride is spacing between elements, this is 1 here. striding is done in the
    !! caller; here, we just write the entire (possibly downsampled) field to disk.
    integer(hsize_t), dimension(datarank)              :: h5_stride
    
    ! temporary variables
    integer :: error  ! error flag
    integer :: i_dim, mindim, maxdim
    logical :: exist  ! for file checking

    ! debugging: write what is written or saved
    ! write(*, '(a, " : ", a, " in dimension ", i0)') file_mode, dsetname, datarank

    ! ----------------------------------------------------------------------------
    ! Initializes the size of the data as well as hdf5 write settings
    ! ----------------------------------------------------------------------------
    do i_dim = 1, datarank
      ! ----------------------------------------------------------------------------
      ! Compute the dimension of the complete field (i.e. the union of all CPU's)
      ! which we will write to file.
      ! ----------------------------------------------------------------------------
      call MPI_ALLREDUCE ( lbounds(i_dim),mindim,1,MPI_INTEGER,MPI_MIN,WABBIT_COMM,error)
      call MPI_ALLREDUCE ( ubounds(i_dim),maxdim,1,MPI_INTEGER,MPI_MAX,WABBIT_COMM,error)
      ! size of the global array
      dims_global(i_dim) = int( maxdim-mindim+1, kind=hsize_t )
      ! size of array on this cpu
      dims_local(i_dim) = ubounds(i_dim)-lbounds(i_dim) + 1

      !-----------------------------------------------------------------------------
      ! chunking.
      ! HDF writes "chunks" of data at once, and their size can be used for tuning
      ! i/o performance. For example, when chunks fit the cache of the HDD, the performance
      ! may be better.
      !-----------------------------------------------------------------------------
      ! Each process knows how much data it has and where to store it.
      ! now, define the dataset chunking. Chunking is largest dimension in
      ! each direction, but no more than 128 points (so biggest possible chunk is 128^3
      ! which is about 16MB)
      call MPI_ALLREDUCE ( dims_local(i_dim),chunk_dims(i_dim),1,MPI_INTEGER8,MPI_MAX,WABBIT_COMM,error)
      chunk_dims(i_dim) = min(chunk_dims(i_dim), max_chunk )

      ! Tell HDF5 how our data is organized:
      h5_offset(i_dim) = lbounds(i_dim)
      h5_count(i_dim) = 1
      h5_stride(i_dim) = 1
    enddo

    !-----------------------------------------------------------------------------
    ! create dataspace "filespace" to write to
    !-----------------------------------------------------------------------------
    ! Create the data space for the  dataset.
    ! Dataspace in the file: contains all data from all procs
    call h5screate_simple_f(datarank, dims_global, filespace, error)
    !-----------------------------------------------------------------------------
    ! create dataspace "memspace" to be written
    !-----------------------------------------------------------------------------
    ! dataspace in memory: contains only local data
    call h5screate_simple_f(datarank, dims_local, memspace, error)

    ! Create chunked dataset.
    call h5pcreate_f(H5P_DATASET_CREATE_F, plist_id, error)
    call h5pset_chunk_f(plist_id, datarank, chunk_dims, error)

    !-----------------------------------------------------------------------------
    ! Check about dataset existence
    !-----------------------------------------------------------------------------
    call h5lexists_f(file_id, dsetname, exist, error)
    if (exist .and. file_mode == "w") then
      write(*,'("Write_hdf5 error: You are trying to write to an existing dataset...this is not supported.")')
      call MPI_ABORT(WABBIT_COMM,4441,error)
    elseif (.not. exist .and. file_mode == "r") then
      write(*,'("Read_hdf5 error: You are trying to read a dataset that does not exist: ", a, " | file: ", a)') &
          dsetname, trim(hdf5_filename(file_id))
      call MPI_ABORT(WABBIT_COMM,4441,error)
    endif

    !-----------------------------------------------------------------------------
    ! Open or create dataset
    !-----------------------------------------------------------------------------
    if (file_mode == "r") then
      ! Open an existing dataset.
      call h5dopen_f(file_id, dsetname, dset_id, error)
      call h5dget_space_f(dset_id, filespace, error)
    
      ! get the dimensions of the field in the file and check if they match
      call h5sget_simple_extent_dims_f(filespace, dims_file, dims_dummy, error)
      if ( any(dims_global(1:datarank)/=dims_file(1:datarank)) ) then
        write(*,'("Read_hdf5 error: File dimensions do not match.")')
        write(*,'("Anticipated size by simulation: ", 5(i0, 1x))') dims_global
        write(*,'("Actual size in file: ", 5(i0, 1x))') dims_file
        call MPI_ABORT(WABBIT_COMM, 100043, error)
      endif
    elseif (file_mode == "w" .or. file_mode == "f") then
      ! create the dataset
      call h5dcreate_f(file_id, dsetname, file_precision, filespace, dset_id, error, plist_id)
      call check_hdf5(error, file_id, "create dataset '"//trim(dsetname)//"'")
    
      call h5sclose_f(filespace, error)
      call h5dget_space_f(dset_id, filespace, error)
    endif

    ! Select hyperslab in the file.
    call h5sselect_hyperslab_f (filespace, H5S_SELECT_SET_F, h5_offset, h5_count, &
    error, h5_stride, dims_local)

    ! Create property list for collective dataset read or write
    call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, error)
    call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, error)
  end subroutine


  !-------------------------------------------------------------------------------
  !> \brief Read 1D integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_int_dset_mpi_hdf5_1D(file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 1     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=ik), intent(inout)            :: field(lbounds(1):ubounds(1))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_INTEGER, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_NATIVE_INTEGER, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_int_dset_mpi_hdf5_1D


  !-------------------------------------------------------------------------------
  !> \brief Read 2D integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_int_dset_mpi_hdf5_2D(file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 2     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=ik), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_INTEGER, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_NATIVE_INTEGER, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_int_dset_mpi_hdf5_2D


  !-------------------------------------------------------------------------------
  !> \brief Read 3D integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_int_dset_mpi_hdf5_3D(file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 3     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=ik), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2),lbounds(3):ubounds(3))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_INTEGER, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_NATIVE_INTEGER, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_int_dset_mpi_hdf5_3D


  !-------------------------------------------------------------------------------
  !> \brief Read 4D integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_int_dset_mpi_hdf5_4D(file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 4     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=ik), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2),lbounds(3):ubounds(3),lbounds(4):ubounds(4))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_INTEGER, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_NATIVE_INTEGER, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_int_dset_mpi_hdf5_4D


  !-------------------------------------------------------------------------------
  !> \brief Read 1D long integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_long_dset_mpi_hdf5_1D(file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 1     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=tsize), intent(inout)      :: field(lbounds(1):ubounds(1))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_STD_I64LE, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_STD_I64LE, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_long_dset_mpi_hdf5_1D


  !-------------------------------------------------------------------------------
  !> \brief Read 1D double array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_dble_dset_mpi_hdf5_1D( file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 1     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    real(kind=rk), intent(inout)            :: field(lbounds(1):ubounds(1))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_DOUBLE, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_NATIVE_DOUBLE, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_dble_dset_mpi_hdf5_1D


  !-------------------------------------------------------------------------------
  !> \brief Read 2D double array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_dble_dset_mpi_hdf5_2D( file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 2     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    real(kind=rk), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_DOUBLE, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_NATIVE_DOUBLE, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_dble_dset_mpi_hdf5_2D


  !-------------------------------------------------------------------------------
  !> \brief Read 3D double array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_dble_dset_mpi_hdf5_3D( file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 3     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    real(kind=rk), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2),lbounds(3):ubounds(3))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_DOUBLE, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_NATIVE_DOUBLE, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_dble_dset_mpi_hdf5_3D


  !-------------------------------------------------------------------------------
  !> \brief Read 4D double array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !! \attention Ensure field is already allocated
  !-------------------------------------------------------------------------------
  subroutine read_dble_dset_mpi_hdf5_4D( file_id, dsetname, lbounds, ubounds, field )
    implicit none
    integer, parameter                      :: datarank = 4     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    real(kind=rk), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2),lbounds(3):ubounds(3),lbounds(4):ubounds(4))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_DOUBLE, dims_global, dims_local, "r")

    ! Everything is prepared - we can read!
    call h5dread_f( dset_id, H5T_NATIVE_DOUBLE, field, dims_local, error, &
    mem_space_id = memspace, file_space_id = filespace, xfer_prp = plist_id )

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
  end subroutine read_dble_dset_mpi_hdf5_4D


  !-------------------------------------------------------------------------------
  !> \brief Write 1D integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_int_dset_mpi_hdf5_1D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 1     !< data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=ik), intent(inout)            :: field(lbounds(1):ubounds(1))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_INTEGER, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_int_dset_mpi_hdf5_1D


  !-------------------------------------------------------------------------------
  !> \brief Write 2D integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_int_dset_mpi_hdf5_2D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 2     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=ik), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_INTEGER, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_int_dset_mpi_hdf5_2D


  !-------------------------------------------------------------------------------
  !> \brief Write 3D integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_int_dset_mpi_hdf5_3D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 3     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=ik), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2),lbounds(3):ubounds(3))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_INTEGER, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_int_dset_mpi_hdf5_3D


  !-------------------------------------------------------------------------------
  !> \brief Write 4D integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_int_dset_mpi_hdf5_4D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 4     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=ik), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2),lbounds(3):ubounds(3),lbounds(4):ubounds(4))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_INTEGER, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_int_dset_mpi_hdf5_4D


  !-------------------------------------------------------------------------------
  !> \brief Write 1D long integer array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_long_dset_mpi_hdf5_1D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 1     !< data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    integer(kind=tsize), intent(inout)            :: field(lbounds(1):ubounds(1))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_STD_I64LE, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_STD_I64LE, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_long_dset_mpi_hdf5_1D


  !-------------------------------------------------------------------------------
  !> \brief Write 1D double array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_dble_dset_mpi_hdf5_1D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 1     !< data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    real(kind=rk), intent(inout)            :: field(lbounds(1):ubounds(1))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_DOUBLE, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_dble_dset_mpi_hdf5_1D


  !-------------------------------------------------------------------------------
  !> \brief Write 2D double array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_dble_dset_mpi_hdf5_2D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 2     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    real(kind=rk), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_DOUBLE, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_dble_dset_mpi_hdf5_2D


  !-------------------------------------------------------------------------------
  !> \brief Write 3D double array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_dble_dset_mpi_hdf5_3D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 3     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    real(kind=rk), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2),lbounds(3):ubounds(3))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_DOUBLE, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_dble_dset_mpi_hdf5_3D


  !-------------------------------------------------------------------------------
  !> \brief Write 4D double array to dataset of a HDF5 file
  !> \note a single file can contain many arrays, if required
  !!
  !> `lbounds` and `ubounds` are arays of size 3/4. If running on n proc they are
  !! `lbounds=(0,0,0,0)`, `ubounds=(nx-1,ny-1,nz-1,n)`. If the data is distributed
  !!  among procs, each proc has to indicate which portion of the array it holds.
  !-------------------------------------------------------------------------------
  subroutine write_dble_dset_mpi_hdf5_4D(file_id, dsetname, lbounds, ubounds, field)
    implicit none
    integer, parameter                      :: datarank = 4     !< Data dimensionality
    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer,dimension(datarank), intent(in) :: lbounds, ubounds !< Bounds of memory portion hold by the CPU
    !> Field data to be read
    real(kind=rk), intent(inout)            :: field(lbounds(1):ubounds(1),lbounds(2):ubounds(2),lbounds(3):ubounds(3),lbounds(4):ubounds(4))

    integer(hid_t) :: dset_id       !< dataset identifier
    integer(hid_t) :: filespace     !< dataspace identifier in file
    integer(hid_t) :: memspace      !< dataspace identifier in memory
    integer(hid_t) :: plist_id      !< property list identifier

    integer(hsize_t), dimension(datarank) :: dims_global  !< dataset dimensions in the file.
    integer(hsize_t), dimension(datarank) :: dims_local   !< hyperslab dimensions
    integer :: error  ! error flags

    !----------------------------------------------------------------------------
    ! init size of the data and hdf5 write settings
    ! init hdf5 dataset
    !----------------------------------------------------------------------------
    call prepare_dset_hdf5(file_id, dsetname, lbounds, ubounds, datarank, dset_id, filespace, &
      memspace, plist_id, H5T_NATIVE_DOUBLE, dims_global, dims_local, "w")

    !-----------------------------------------------------------------------------
    ! actual writing of heavy data
    !-----------------------------------------------------------------------------
    ! Write the dataset collectively, double precision in memory
    call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, field, dims_local, &
    error, file_space_id = filespace, mem_space_id = memspace,xfer_prp = plist_id)
    call check_hdf5(error, file_id, "write dataset '"//trim(dsetname)//"'")

    ! Make sure to close everythig properly (every create or open)
    call h5sclose_f(filespace, error)
    call h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error) ! Close properties
    call h5dclose_f(dset_id, error)  ! Close dataset
    call check_hdf5(error, file_id, "close written dataset '"//trim(dsetname)//"'")
  end subroutine write_dble_dset_mpi_hdf5_4D


  ! write an array of strings (of length slen)  to a separate dataset in an HDF5
  ! file. used to backup parameter files.
  subroutine write_string_dset_hdf5(file_id, dsetname, data, slen)
      ! use h5lt
      implicit none

      integer(hid_t), intent(in) :: file_id
      integer, intent(in) :: slen
      character(len=*), intent(in) :: dsetname
      character(len=slen), DIMENSION(:), intent(in) :: data

      INTEGER(HID_T)  :: c_type, dset_id, dspace_id
      integer :: hdferr
      integer(HSIZE_T), dimension(:), allocatable  :: dims
      integer(SIZE_T):: s_dim


      allocate(dims(1))
      dims  = size(data,1)
      s_dim = slen

      call h5tcopy_f(H5T_FORTRAN_S1, c_type, hdferr)

      call h5tset_size_f(c_type, s_dim, hdferr)

      call h5screate_simple_f(1, dims, dspace_id, hdferr)

      call h5dcreate_f(file_id, dsetname, c_type, dspace_id, dset_id, hdferr)
      call check_hdf5(hdferr, file_id, "create dataset '"//trim(dsetname)//"'")

      call h5dwrite_f(dset_id, c_type, data, dims, hdferr)
      call check_hdf5(hdferr, file_id, "write dataset '"//trim(dsetname)//"'")

      call h5tclose_f(c_type, hdferr)
      call h5dclose_f(dset_id, hdferr)
      call check_hdf5(hdferr, file_id, "close written dataset '"//trim(dsetname)//"'")
      call h5sclose_f(dspace_id, hdferr)
  end subroutine


  !> \brief Check if a dataset is present in the data
  function dset_exists(file_id, dsetname)
    implicit none

    integer(hid_t), intent(in)              :: file_id          !< File identifier
    character(len=*),intent(in)             :: dsetname         !< Name of set
    integer :: hdferr

    logical   :: dset_exists  !< Output logical
    !-----------------------------------------------------------------------------
    ! Check about dataset existence
    !-----------------------------------------------------------------------------
    call h5lexists_f(file_id, dsetname, dset_exists, hdferr)
  end function


  !-------------------------------------------------------------------------------
  ! write an attribute
  ! INPUT:
  !   filename  what file to write to (e.g. hallo.h5)
  !   dsetname  what dataset to write to (e.g. stuff to append to hallo.h5:stuff)
  !   aname     the name of the attribute to write
  !   attribute the vector that will hold the attribute. note: this routine uses
  !             assumed shaped arrays: it will try to read as many values as the size of the vectors
  ! OUTPUT:
  !   none
  !-------------------------------------------------------------------------------
  subroutine write_attrib_dble(file_id,dsetname,aname,attribute)
    implicit none

    integer(hid_t), intent(in) :: file_id
    character(len=*), intent (in) :: dsetname, aname
    real(kind=rk), DIMENSION(:), intent (in) :: attribute

    integer, parameter :: arank = 1
    integer :: dim
    integer :: error  ! error flags
    integer(hid_t) :: aspace_id ! Attribute Dataspace identifier
    integer(hid_t) :: attr_id   ! Attribute identifier
    integer(hid_t) :: dset_id  ! dataset identifier
    integer(hsize_t) :: adims(1)  ! Attribute dimension
    logical :: exists
    character(len=cshort*2) :: what

    ! convert input data for the attribute to the precision required by the HDF library
    dim = size(attribute)
    adims = int(dim, kind=hsize_t)

    ! error messages
    what = "attribute '"//trim(aname)//"' of dataset '"//trim(dsetname)//"'"

    ! open the dataset
    call h5dopen_f(file_id, dsetname, dset_id, error)
    call check_hdf5(error, file_id, "open dataset to write "//trim(what))

    ! check if attribute exists already
    call h5aexists_f(dset_id, aname, exists, error)
    call check_hdf5(error, file_id, "check existence before writing "//trim(what))

    if (exists) then
      ! open attribute (it exists already)
      call h5aopen_f(dset_id, aname, attr_id, error)
      call check_hdf5(error, file_id, "open to write "//trim(what))
      ! Get dataspace
      call h5aget_space_f(attr_id, aspace_id, error)
      ! Write the attribute data attribute to the attribute identifier attr_id.
      call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attribute, adims, error)
      call check_hdf5(error, file_id, "write "//trim(what))
    else
      ! Determine the dataspace identifier aspace_id
      call h5screate_simple_f(arank,adims,aspace_id,error)
      ! set attr_id, ie create an attribute attached to the object dset_id
      call h5acreate_f(dset_id,aname,H5T_NATIVE_DOUBLE,aspace_id,attr_id,error)
      call check_hdf5(error, file_id, "create "//trim(what))
      ! Write the attribute data attribute to the attribute identifier attr_id.
      call h5awrite_f(attr_id,H5T_NATIVE_DOUBLE,attribute,adims,error)
      call check_hdf5(error, file_id, "write "//trim(what))
    endif

    call h5aclose_f(attr_id,error) ! Close the attribute.
    call check_hdf5(error, file_id, "close written "//trim(what))
    call h5sclose_f(aspace_id,error) ! Terminate access to the data space.
    call h5dclose_f(dset_id,error)
    call check_hdf5(error, file_id, "close dataset after writing "//trim(what))

  end subroutine write_attrib_dble

  !-------------------------------------------------------------------------------
  ! write an attribute
  ! INPUT:
  !   filename  what file to write to (e.g. hallo.h5)
  !   dsetname  what dataset to write to (e.g. stuff to append to hallo.h5:stuff)
  !   aname     the name of the attribute to write
  !   attribute the vector that will hold the attribute. note: this routine uses
  !             assumed shaped arrays: it will try to read as many values as the size of the vectors
  ! OUTPUT:
  !   none
  !-------------------------------------------------------------------------------
  subroutine write_attrib_int(file_id,dsetname,aname,attribute)

    implicit none

    integer(hid_t), intent(in) :: file_id
    character(len=*), intent (in) :: dsetname, aname
    integer(kind=ik), DIMENSION(:), intent (in) :: attribute

    integer(hsize_t) :: adims(1)  ! Attribute dimension
    integer, parameter :: arank = 1
    integer :: dim
    integer :: error  ! error flags
    integer(hid_t) :: aspace_id ! Attribute Dataspace identifier
    integer(hid_t) :: attr_id   ! Attribute identifier
    integer(hid_t) :: dset_id  ! dataset identifier
    logical :: exists
    character(len=cshort*2) :: what


    ! convert input data for the attribute to the precision required by the HDF library
    dim = size(attribute)
    adims = int(dim, kind=hsize_t)

    ! error messages
    what = "attribute '"//trim(aname)//"' of dataset '"//trim(dsetname)//"'"

    ! open the dataset
    call h5dopen_f(file_id, dsetname, dset_id, error)
    call check_hdf5(error, file_id, "open dataset to write "//trim(what))

    ! check if attribute exists already
    call h5aexists_f(dset_id, aname, exists, error)
    call check_hdf5(error, file_id, "check existence before writing "//trim(what))

    if (exists) then
      ! open attribute (it exists already)
      call h5aopen_f(dset_id, aname, attr_id, error)
      call check_hdf5(error, file_id, "open to write "//trim(what))
      ! Get dataspace
      call h5aget_space_f(attr_id, aspace_id, error)
      ! Write the attribute data attribute to the attribute identifier attr_id.
      call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, attribute, adims, error)
      call check_hdf5(error, file_id, "write "//trim(what))
    else
      ! Determine the dataspace identifier aspace_id
      call h5screate_simple_f(arank,adims,aspace_id,error)
      ! set attr_id, ie create an attribute attached to the object dset_id
      call h5acreate_f(dset_id,aname,H5T_NATIVE_INTEGER,aspace_id,attr_id,error)
      call check_hdf5(error, file_id, "create "//trim(what))
      ! Write the attribute data attribute to the attribute identifier attr_id.
      call h5awrite_f(attr_id,H5T_NATIVE_INTEGER,attribute,adims,error)
      call check_hdf5(error, file_id, "write "//trim(what))
    endif

    call h5aclose_f(attr_id,error) ! Close the attribute.
    call check_hdf5(error, file_id, "close written "//trim(what))
    call h5sclose_f(aspace_id,error) ! Terminate access to the data space.
    call h5dclose_f(dset_id,error)
    call check_hdf5(error, file_id, "close dataset after writing "//trim(what))

  end subroutine write_attrib_int


  subroutine write_attrib_str(file_id, dsetname, aname, attribute)

    implicit none

    integer(hid_t), intent(in) :: file_id
    character(len=*), intent(in) :: dsetname, aname
    character(len=*), intent(in) :: attribute

    integer(hsize_t) :: adims(1)  ! Attribute dimension
    integer, parameter :: arank = 1
    integer :: dim
    integer :: error  ! error flags
    integer(hid_t) :: aspace_id ! Attribute Dataspace identifier
    integer(hid_t) :: attr_id   ! Attribute identifier
    integer(hid_t) :: dset_id  ! dataset identifier
    logical :: exists
    character(len=cshort*2) :: what


    adims = 1

    ! error messages
    what = "attribute '"//trim(aname)//"' of dataset '"//trim(dsetname)//"'"

    ! open the dataset
    call h5dopen_f(file_id, dsetname, dset_id, error)
    call check_hdf5(error, file_id, "open dataset to write "//trim(what))

    ! check if attribute exists already
    call h5aexists_f(dset_id, aname, exists, error)
    call check_hdf5(error, file_id, "check existence before writing "//trim(what))

    if (exists) then
      ! open attribute (it exists already)
      call h5aopen_f(dset_id, aname, attr_id, error)
      call check_hdf5(error, file_id, "open to write "//trim(what))
      ! Get dataspace
      call h5aget_space_f(attr_id, aspace_id, error)
      ! Write the attribute data attribute to the attribute identifier attr_id.
      call h5awrite_f(attr_id, H5T_FORTRAN_S1, attribute, adims, error)
      call check_hdf5(error, file_id, "write "//trim(what))
    else
      ! Determine the dataspace identifier aspace_id
      call h5screate_simple_f(arank,adims,aspace_id,error)
      ! set attr_id, ie create an attribute attached to the object dset_id
      call h5acreate_f(dset_id,aname,H5T_FORTRAN_S1,aspace_id,attr_id,error)
      call check_hdf5(error, file_id, "create "//trim(what))
      ! Write the attribute data attribute to the attribute identifier attr_id.
      call h5awrite_f(attr_id,H5T_FORTRAN_S1,attribute,adims,error)
      call check_hdf5(error, file_id, "write "//trim(what))
    endif

    call h5aclose_f(attr_id,error) ! Close the attribute.
    call check_hdf5(error, file_id, "close written "//trim(what))
    call h5sclose_f(aspace_id,error) ! Terminate access to the data space.
    call h5dclose_f(dset_id,error)
    call check_hdf5(error, file_id, "close dataset after writing "//trim(what))

  end subroutine write_attrib_str



  !-------------------------------------------------------------------------------
  ! Read an attribute
  ! INPUT:
  !   filename  what file to read from (e.g. hallo.h5)
  !   dsetname  what dataset to read from within the file (e.g. stuff to read hallo.h5:stuff)
  !   aname     the name of the attribute to read
  !   attribute the vector that will hold the attribute. note: this routine uses
  !             assumed shaped arrays: it will try to read as many values as the size of the vectors
  ! OUTPUT:
  !   attribute the values read from file
  ! An attribute is optional only if default_value is passed, which is then returned if
  ! it is missing (with a warning if warn_if_missing=.true.). Otherwise it is required.
  ! If it cannot be read, the code aborts.
  !-------------------------------------------------------------------------------
  subroutine read_attrib_dble(file_id,dsetname,aname,attribute,default_value,warn_if_missing)
    implicit none

    integer(hid_t), intent(in)                  :: file_id
    character(len=*), intent (in)               :: dsetname, aname
    real(kind=rk), DIMENSION(:), intent (inout) :: attribute
    real(kind=rk), DIMENSION(1:size(attribute)), intent (in), optional :: default_value
    logical, intent(in), optional               :: warn_if_missing

    integer            :: dim
    integer            :: error  ! error flags
    integer(hid_t)     :: aspace_id ! Attribute Dataspace identifier
    integer(hid_t)     :: attr_id   ! Attribute identifier
    integer(hid_t)     :: dset_id  ! dataset identifier
    integer(hsize_t)   :: adims(1)  ! Attribute dimension
    logical            :: exists
    character(len=cshort*2) :: what
    character(len=cshort*2) :: value_used

    ! convert input data for the attribute to the precision required by the HDF library
    dim = size(attribute)
    adims = int(dim, kind=hsize_t)

    ! error messages
    what = "attribute '"//trim(aname)//"' of dataset '"//trim(dsetname)//"'"

    ! open the dataset
    call h5dopen_f(file_id, dsetname, dset_id, error)
    call check_hdf5(error, file_id, "open dataset to read "//trim(what))

    ! check if attribute exists
    call h5aexists_f(dset_id, aname, exists, error)
    call check_hdf5(error, file_id, "check existence of "//trim(what))

    if (exists) then
      ! open attribute
      call h5aopen_f(dset_id, aname, attr_id, error)
      call check_hdf5(error, file_id, "open "//trim(what))
      ! Get dataspace for attribute
      call h5aget_space_f(attr_id, aspace_id, error)
      ! read attribute data
      call h5aread_f( attr_id, H5T_NATIVE_DOUBLE, attribute, adims, error)
      call check_hdf5(error, file_id, "read "//trim(what))
      ! close attribute
      call h5aclose_f(attr_id,error) ! Close the attribute.
      call h5sclose_f(aspace_id,error) ! Terminate access to the data space.
    else
      if (present(default_value)) then
          attribute = default_value
          write(value_used, '(*(g0,:,1x))') attribute
          call warn_missing_attribute(file_id, dsetname, aname, value_used, warn_if_missing)
      else
          call abort(261126, "ERROR: required " // trim(what) // " is missing | file: "//trim(hdf5_filename(file_id)))
      endif
    endif

    call h5dclose_f(dset_id,error)

  end subroutine read_attrib_dble

  subroutine read_attrib_dble2(file_id, dsetname, aname, attribute, default_value, warn_if_missing)
    implicit none

    integer(hid_t), intent(in)                  :: file_id
    character(len=*), intent (in)               :: dsetname, aname
    real(kind=rk), intent (inout) :: attribute
    real(kind=rk), intent (in), optional :: default_value
    logical, intent(in), optional :: warn_if_missing

    integer            :: dim
    integer            :: error  ! error flags
    integer(hid_t)     :: aspace_id ! Attribute Dataspace identifier
    integer(hid_t)     :: attr_id   ! Attribute identifier
    integer(hid_t)     :: dset_id  ! dataset identifier
    integer(hsize_t)   :: adims(1)  ! Attribute dimension
    logical            :: exists
    character(len=cshort*2) :: what
    character(len=cshort*2) :: value_used

    ! convert input data for the attribute to the precision required by the HDF library
    dim = 1
    adims = int(dim, kind=hsize_t)

    ! error messages
    what = "attribute '"//trim(aname)//"' of dataset '"//trim(dsetname)//"'"

    ! open the dataset
    call h5dopen_f(file_id, dsetname, dset_id, error)
    call check_hdf5(error, file_id, "open dataset to read "//trim(what))

    ! check if attribute exists
    call h5aexists_f(dset_id, aname, exists, error)
    call check_hdf5(error, file_id, "check existence of "//trim(what))

    if (exists) then
      ! open attribute
      call h5aopen_f(dset_id, aname, attr_id, error)
      call check_hdf5(error, file_id, "open "//trim(what))
      ! Get dataspace for attribute
      call h5aget_space_f(attr_id, aspace_id, error)
      ! read attribute data
      call h5aread_f( attr_id, H5T_NATIVE_DOUBLE, attribute, adims, error)
      call check_hdf5(error, file_id, "read "//trim(what))
      ! close attribute
      call h5aclose_f(attr_id,error) ! Close the attribute.
      call h5sclose_f(aspace_id,error) ! Terminate access to the data space.
    else
      if (present(default_value)) then
          attribute = default_value
          write(value_used, '(*(g0,:,1x))') attribute
          call warn_missing_attribute(file_id, dsetname, aname, value_used, warn_if_missing)
      else
          call abort(261126, "ERROR: required " // trim(what) // " is missing | file: "//trim(hdf5_filename(file_id)))
      endif
    endif

    call h5dclose_f(dset_id,error)

  end subroutine read_attrib_dble2

  !-------------------------------------------------------------------------------
  ! Read an attribute
  ! INPUT:
  !   filename  what file to read from (e.g. hallo.h5)
  !   dsetname  what dataset to read from within the file (e.g. stuff to read hallo.h5:stuff)
  !   aname     the name of the attribute to read
  !   attribute the vector that will hold the attribute. note: this routine uses
  !             assumed shaped arrays: it will try to read as many values as the size of the vectors
  ! OUTPUT:
  !   attribute the values read from file
  ! An attribute is optional only if default_value is passed, which is then returned if
  ! it is missing (with a warning if warn_if_missing=.true.). Otherwise it is required.
  ! If it cannot be read, the code aborts.
  !-------------------------------------------------------------------------------
  subroutine read_attrib_int(file_id, dsetname, aname, attribute, default_value, warn_if_missing)
    implicit none

    integer(hid_t), intent(in)                     :: file_id
    character(len=*), intent (in)                  :: dsetname, aname
    integer(kind=ik), DIMENSION(:), intent (inout) :: attribute
    integer(kind=ik), DIMENSION(1:size(attribute)), intent (in), optional :: default_value
    logical, intent(in), optional                  :: warn_if_missing

    integer             :: dim
    integer             :: error  ! error flags
    integer(hid_t)      :: aspace_id ! Attribute Dataspace identifier
    integer(hid_t)      :: attr_id   ! Attribute identifier
    integer(hid_t)      :: dset_id  ! dataset identifier
    integer(hsize_t)    :: adims(1)  ! Attribute dimension
    logical             :: exists
    character(len=cshort*2) :: what
    character(len=cshort*2) :: value_used

    ! convert input data for the attribute to the precision required by the HDF library
    dim = size(attribute)
    adims = int(dim, kind=hsize_t)

    ! error messages
    what = "attribute '"//trim(aname)//"' of dataset '"//trim(dsetname)//"'"

    ! open the dataset
    call h5dopen_f(file_id, dsetname, dset_id, error)
    call check_hdf5(error, file_id, "open dataset to read "//trim(what))

    ! check if attribute exists
    call h5aexists_f(dset_id, aname, exists, error)
    call check_hdf5(error, file_id, "check existence of "//trim(what))

    if (exists) then
        ! open attribute
        call h5aopen_f(dset_id, aname, attr_id, error)
        call check_hdf5(error, file_id, "open "//trim(what))
        ! Get dataspace for attribute
        call h5aget_space_f(attr_id, aspace_id, error)
        ! read attribute data
        call h5aread_f( attr_id, H5T_NATIVE_INTEGER, attribute, adims, error)
        call check_hdf5(error, file_id, "read "//trim(what))
        ! close attribute
        call h5aclose_f(attr_id,error) ! Close the attribute.
        call h5sclose_f(aspace_id,error) ! Terminate access to the data space.
    else
        if (present(default_value)) then
            attribute = default_value
            write(value_used, '(*(g0,:,1x))') attribute
            call warn_missing_attribute(file_id, dsetname, aname, value_used, warn_if_missing)
        else
            call abort(261126, "ERROR: required " // trim(what) // " is missing | file: "//trim(hdf5_filename(file_id)))
        endif
    endif

    call h5dclose_f(dset_id,error)

  end subroutine read_attrib_int

  !-------------------------------------------------------------------------------
  ! Read an attribute
  ! INPUT:
  !   filename  what file to read from (e.g. hallo.h5)
  !   dsetname  what dataset to read from within the file (e.g. stuff to read hallo.h5:stuff)
  !   aname     the name of the attribute to read
  !   attribute the vector that will hold the attribute. note: this routine uses
  !             assumed shaped arrays: it will try to read as many values as the size of the vectors
  ! OUTPUT:
  !   attribute the values read from file
  !-------------------------------------------------------------------------------
  subroutine read_attrib_int2(file_id, dsetname, aname, attribute, default_value, warn_if_missing)
    implicit none

    integer(hid_t), intent(in)                     :: file_id
    character(len=*), intent (in)                  :: dsetname, aname
    integer(kind=ik), intent (inout)               :: attribute
    integer(kind=ik), intent (in), optional        :: default_value
    logical, intent(in), optional                  :: warn_if_missing

    integer             :: dim
    integer             :: error  ! error flags
    integer(kind=ik)    :: attribute_vct(1)
    integer(hid_t)      :: aspace_id ! Attribute Dataspace identifier
    integer(hid_t)      :: attr_id   ! Attribute identifier
    integer(hid_t)      :: dset_id  ! dataset identifier
    integer(hsize_t)    :: adims(1)  ! Attribute dimension
    logical             :: exists
    character(len=cshort*2) :: what
    character(len=cshort*2) :: value_used

    ! convert input data for the attribute to the precision required by the HDF library
    dim = 1
    adims = int(dim, kind=hsize_t)

    ! error messages
    what = "attribute '"//trim(aname)//"' of dataset '"//trim(dsetname)//"'"

    ! open the dataset
    call h5dopen_f(file_id, dsetname, dset_id, error)
    call check_hdf5(error, file_id, "open dataset to read "//trim(what))

    ! check if attribute exists
    call h5aexists_f(dset_id, aname, exists, error)
    call check_hdf5(error, file_id, "check existence of "//trim(what))

    if (exists) then
        ! open attribute
        call h5aopen_f(dset_id, aname, attr_id, error)
        call check_hdf5(error, file_id, "open "//trim(what))
        ! Get dataspace for attribute
        call h5aget_space_f(attr_id, aspace_id, error)
        ! read attribute data
        call h5aread_f( attr_id, H5T_NATIVE_INTEGER, attribute_vct, adims, error)
        call check_hdf5(error, file_id, "read "//trim(what))
        ! close attribute
        call h5aclose_f(attr_id,error) ! Close the attribute.
        call h5sclose_f(aspace_id,error) ! Terminate access to the data space.

        attribute = attribute_vct(1)
    else
        if (present(default_value)) then
            attribute = default_value
            write(value_used, '(*(g0,:,1x))') attribute
            call warn_missing_attribute(file_id, dsetname, aname, value_used, warn_if_missing)
        else
            call abort(261126, "ERROR: required " // trim(what) // " is missing | file: "//trim(hdf5_filename(file_id)))
        endif
    endif

    call h5dclose_f(dset_id,error)

  end subroutine read_attrib_int2


  ! overwrite and initialize file
  subroutine init_empty_file( fname )

    implicit none
    character (len=*), intent(in) :: fname

    open (55, file=fname, status='replace')
    close(55)

  end subroutine init_empty_file

end module module_hdf5_wrapper
