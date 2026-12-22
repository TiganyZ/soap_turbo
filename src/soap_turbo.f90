! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! HND X
! HND X   soap_turbo
! HND X
! HND X   soap_turbo is copyright (c) 2019-2021, Miguel A. Caro
! HND X
! HND X   soap_turbo is published and distributed under the
! HND X      Academic Software License v1.0 (ASL)
! HND X
! HND X   soap_turbo is distributed in the hope that it will be useful for non-commercial
! HND X   academic research, but WITHOUT ANY WARRANTY; without even the implied
! HND X   warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! HND X   ASL for more details.
! HND X
! HND X   You should have received a copy of the ASL along with this program
! HND X   (e.g. in a LICENSE.md file); if not, you can write to the original
! HND X   licensor, Miguel Caro (mcaroba@gmail.com). The ASL is also published at
! HND X   http://github.com/gabor1/ASL
! HND X
! HND X   When using this software, please cite the following reference:
! HND X
! HND X   Miguel A. Caro. Phys. Rev. B 100, 024112 (2019)
! HND X
! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

module soap_turbo_desc

! Kind parameters, declared locally on purpose: soap_turbo is a submodule with
! its own upstream and must not depend on the parent tree's kinds module.
 use, intrinsic :: iso_fortran_env, only: real32, real64, int32, int64



  use soap_turbo_radial
  use soap_turbo_angular
  use F_B_C
  use iso_c_binding
  use mpi

! private so a module that uses another does not inherit a second copy
 integer, parameter, private :: sp  = real32
 integer, parameter, private :: dp  = real64
 integer, parameter, private :: i32 = int32
 integer, parameter, private :: i64 = int64
 private :: real32
 private :: real64
 private :: int32
 private :: int64
 private :: dump_cnk_on
 private :: dump_radial_on


  contains

!**************************************************************************
! Whether the TURBOGAP_DUMP_CNK debug dump is requested.
  logical function dump_cnk_on()
    implicit none
    character(len=32) :: value
    integer :: length

    call get_environment_variable( "TURBOGAP_DUMP_CNK", value, length )
    dump_cnk_on = length > 0
  end function dump_cnk_on
!**************************************************************************
! Whether the TURBOGAP_DUMP_RADIAL debug dump is requested.
  logical function dump_radial_on()
    implicit none
    character(len=32) :: value
    integer :: length

    call get_environment_variable( "TURBOGAP_DUMP_RADIAL", value, length )
    dump_radial_on = length > 0
  end function dump_radial_on
!**************************************************************************
! Whether any debug dump is requested: the dumps read per-pair host arrays,
! which a batch built on the device does not fill.
  logical function soap_dumps_on()
    implicit none

    soap_dumps_on = dump_cnk_on() .or. dump_radial_on()
  end function soap_dumps_on
!**************************************************************************

!**************************************************************************
  subroutine get_soap(n_sites, n_neigh, n_species, species, species_multiplicity, n_atom_pairs, mask, rjs, &
                      thetas, phis, alpha_max_d, alpha_max, l_max, rcut_hard_d, rcut_hard, rcut_soft_d, nf_d, global_scaling_d, &
                      atom_sigma_r_d, atom_sigma_r, &
                      atom_sigma_r_scaling_d, atom_sigma_t_d, atom_sigma_t_scaling_d, &
                      amplitude_scaling_d, radial_enhancement, central_weight_d, central_weight, basis, scaling_mode, do_timing, &
                      do_derivatives, compress_soap, compress_soap_indices, soap, soap_cart_der, time_get_soap, &
                      soap_d,  soap_cart_der_d, n_neigh_d,&
                      & W_d, S_d, multiplicity_array_d,&
                      & st_W_d, st_S_d, st_multiplicity_array_d,&
                      & recompute_basis, cublas_handle , gpu_stream, keep_expansion, xyz_d, &
                      & rjs_dev, mask_dev)

    !, time_misca,time_get_rad, time_get_ang, time_get_cart)

  implicit none

!-------------------
! Input variables
!  real(dp), intent(inout) :: time_misca,time_get_rad, time_get_ang, time_get_cart
!  real(dp) :: tt_misca(2)=0.0,tt_rad(2)=0.0,tt_ang(2)=0.0,tt_cart(2)=0.0
 real(c_double), intent(in), target :: rjs(:)
 real(c_double), intent(in), target :: thetas(:)
 real(c_double), intent(in), target :: phis(:)
 real(c_double), intent(in), target :: central_weight(:)
 real(c_double), intent(in), target :: atom_sigma_r(:)
 real(c_double), intent(in), target :: rcut_hard(:)

 integer(c_int), intent(in) :: n_species
 integer(c_int), intent(in) :: radial_enhancement
 integer(c_int), intent(in), target :: species(:,:)
 integer(c_int), intent(in), target :: species_multiplicity(:)
 integer, intent(in) :: n_sites
 integer, intent(in) :: l_max
 integer, intent(in) :: n_atom_pairs
 integer, intent(in) :: alpha_max(:)
 integer, intent(in) :: compress_soap_indices(:)
 integer(c_int), intent(in), target :: n_neigh(:)
 logical, intent(in) :: do_derivatives
! Keep the expansion for gpu_soap_pair_contract instead of forming soap_cart_der_d.
 logical, intent(in), optional :: keep_expansion
 logical :: keep
! The pair vectors behind rjs on the device, 3 x n_atom_pairs; with them thetas
! and phis are not read.
 type(c_ptr), intent(in), optional :: xyz_d
! rjs and mask (bool) of a batch built on the device, used in their place and
! freed here as the copies would be.
 type(c_ptr), intent(in), optional :: rjs_dev
 type(c_ptr), intent(in), optional :: mask_dev
 logical, intent(in) :: do_timing
 logical, intent(in) :: compress_soap
 logical, intent(in), target :: mask(:,:)
 logical, allocatable :: keep_component(:)
 type(c_ptr) :: mask_int_d
 logical(c_bool) :: mask_elem

 character(*), intent(in) :: basis
 character(*), intent(in) :: scaling_mode

! Output variables
 real(c_double), intent(inout), target :: soap(:,:)
 real(c_double), intent(inout), target :: soap_cart_der(:,:,:)
 type(c_ptr), intent(inout) :: cublas_handle
 type(c_ptr), intent(inout) :: gpu_stream
!-------------------


!-------------------
! Internal variables
 complex(c_double_complex), allocatable, target :: angular_exp_coeff(:,:)
 complex(c_double_complex), allocatable, target :: cnk(:,:,:)
 complex(c_double_complex), allocatable, target :: angular_exp_coeff_rad_der(:,:)
 complex(c_double_complex), allocatable, target :: angular_exp_coeff_azi_der(:,:)
 complex(c_double_complex), allocatable, target :: cnk_azi_der(:,:,:)
 complex(c_double_complex), allocatable, target :: cnk_rad_der(:,:,:)
 complex(c_double_complex), allocatable, target :: cnk_pol_der(:,:,:)
! Debug dump of cnk_rad_der (see TURBOGAP_DUMP_CNK below)
 complex(c_double_complex), allocatable, target :: cnk_rad_der_dump(:,:,:)
 real(c_double), allocatable, target :: rad_exp_der_dump(:,:)
! Debug dump of the radial expansion coefficients (see TURBOGAP_DUMP_RADIAL)
 real(c_double), allocatable, target :: rad_exp_dump(:,:)
 complex(c_double_complex), allocatable, target :: ang_rad_der_dump(:,:)
 complex(c_double_complex), allocatable, target :: angular_exp_coeff_pol_der(:,:)
 complex(c_double_complex), allocatable, target :: eimphi(:)
 complex(c_double_complex), allocatable, target :: prefm(:)
 complex(c_double_complex), allocatable, target :: eimphi_rad_der(:)

 real(c_double), allocatable,target :: W(:,:)
 real(c_double), allocatable,target :: S(:,:)
 real(c_double), allocatable,target :: multiplicity_array(:)
!  real(c_double), allocatable,target ::W_check(:,:), S_check(:,:)
 real(c_double), allocatable,target :: soap_rad_der(:,:)
 real(c_double), allocatable,target :: sqrt_dot_p(:)
 real(c_double), allocatable,target :: soap_azi_der(:,:)
 real(dp), allocatable :: W_temp(:,:)
 real(dp), allocatable :: S_temp(:,:)
 real(c_double), allocatable,target :: radial_exp_coeff(:,:)
 real(c_double), allocatable,target :: soap_pol_der(:,:)
 real(dp), allocatable, target :: preflm(:)
 real(dp), allocatable, target :: plm_array(:)
 real(dp), allocatable, target :: prefl(:)
 real(dp), allocatable, target :: fact_array(:)
 real(dp), allocatable, target :: prefl_rad_der(:)
 real(c_double), allocatable,target :: radial_exp_coeff_der(:,:)
 real(dp) :: amplitude
 real(dp) :: multiplicity
 real(dp) :: pi
 real(dp) :: rcut_max
 real(dp) :: radial_time
 real(dp) :: angular_time
 real(dp) :: coeff_time
 real(dp) :: time3
 real(dp) :: total_time
 real(dp) :: soap_time
 real(dp) :: time1
 real(dp) :: time2
 real(dp) :: compress_time
 real(dp) :: memory_time
 real(dp) :: basis_time

 integer(c_int), allocatable, target :: i_beg(:)
 integer(c_int), allocatable, target :: i_end(:)
 integer(c_int), allocatable, target :: k3_index(:)
 integer(c_int), allocatable, target :: i_k2_start(:)
 integer(c_int), allocatable, target :: k2_start(:)
 real(c_double), allocatable, target :: A_operator(:,:)
 real(c_double), allocatable :: A_temp(:,:)
 integer :: max_alpha
 integer :: n_max_prev !! NOTE CHANGING FROM SAVE BEHAVIOUR
 integer :: k_max
 integer :: n_max
 integer :: i
 integer :: counter
 integer :: j
 integer :: k
 integer :: n_soap
 integer :: k2
 integer :: k3
 integer :: n
 integer :: l
 integer :: m
 integer :: np
 integer :: counter2
 logical(c_bool), allocatable, target :: skip_soap_component(:,:,:)
 logical, allocatable, target :: do_central(:)
 logical, intent(inout):: recompute_basis !! NOTE CHANGING FROM SAVE BEHAVIOUR
 integer(c_int) :: rank
 integer(c_int) :: ierr
 integer(c_int) :: n_multiplicity
 type(c_ptr) :: i_beg_d
 type(c_ptr) :: i_end_d
 type(c_ptr) :: preflm_d
 type(c_ptr) :: plm_array_d
 type(c_ptr) :: eimphi_d
 type(c_ptr) :: prefm_d
 type(c_ptr) :: prefl_d
 type(c_ptr) :: eimphi_rad_der_d
 type(c_ptr) :: prefl_rad_der_d
 type(c_ptr) :: cnk_d
 type(c_ptr) :: sqrt_dot_p_d
 type(c_ptr), intent(inout) :: multiplicity_array_d
 type(c_ptr), intent(inout) :: W_d
 type(c_ptr), intent(inout) :: S_d !! NOTE CHANGING FROM SAVE BEHAVIOUR
 type(c_ptr) :: skip_soap_component_d
 real(dp) :: ttt(2)=0.d0
 real(dp), intent(inout) :: time_get_soap
 integer :: maxneigh
 type(c_ptr) :: thetas_d
 type(c_ptr) :: phis_d
! cos theta, sin theta, cos phi, sin phi of every pair, n_atom_pairs each
 type(c_ptr) :: trig_d
 type(c_ptr) :: rjs_d
 type(c_ptr) :: k2_i_site_d
 type(c_ptr) :: k3_index_d
 type(c_ptr) :: i_k2_start_d
 type(c_ptr) :: n_neigh_d
 type(c_ptr) :: soap_rad_der_d
 type(c_ptr) :: soap_azi_der_d
 type(c_ptr) :: soap_pol_der_d
 type(c_ptr) :: cnk_rad_der_d
 type(c_ptr) :: cnk_azi_der_d
 type(c_ptr) :: cnk_pol_der_d
 type(c_ptr) :: radial_exp_coeff_d
 type(c_ptr) :: angular_exp_coeff_d
 type(c_ptr) :: radial_exp_coeff_der_d
 type(c_ptr) :: radial_exp_coeff_temp1_d
 type(c_ptr) :: radial_exp_coeff_temp2_d
 type(c_ptr) :: radial_exp_coeff_der_temp_d
 type(c_ptr) :: angular_exp_coeff_rad_der_d
 type(c_ptr) :: angular_exp_coeff_azi_der_d
 type(c_ptr) :: angular_exp_coeff_pol_der_d
 type(c_ptr), intent(inout) :: soap_cart_der_d
 type(c_ptr), intent(inout) :: soap_d
 type(c_ptr), intent(inout) :: nf_d
 type(c_ptr), intent(inout) :: rcut_hard_d
 type(c_ptr), intent(inout) :: rcut_soft_d
 type(c_ptr), intent(inout) :: global_scaling_d
 type(c_ptr), intent(inout) :: atom_sigma_r_d
 type(c_ptr), intent(inout) :: atom_sigma_r_scaling_d
 type(c_ptr), intent(inout) :: atom_sigma_t_d
 type(c_ptr), intent(inout) :: atom_sigma_t_scaling_d
 type(c_ptr), intent(inout) :: amplitude_scaling_d
 type(c_ptr), intent(inout) :: alpha_max_d
 type(c_ptr), intent(inout) :: central_weight_d
 type(c_ptr) :: k2_start_d
 type(c_ptr) :: A_operator_d
 integer(c_size_t) :: st_soap
 integer(c_size_t) :: st_soap_cart_der
 integer(c_size_t) :: st_soap_rap_der
 integer(c_size_t) :: st_n_atom_pairs_int
 integer(c_size_t) :: st_n_sites_int
 integer(c_size_t) :: st_skip_component
 integer(c_size_t) :: st_n_atom_pairs_double
 integer(c_size_t) :: st_n_sites_double
 integer(c_size_t) :: st_n_multiplicity_double
 integer(c_size_t) :: st_cnk
 integer(c_size_t) :: st_cnk_rap_der
 integer(c_size_t) :: st_rad_exp_coeff_der_double
 integer(c_size_t) :: st_ang_exp_coeff_rad_der
 integer(c_size_t) :: st_ang_rl
! Contract mode: no angular derivative is stored; ang_rl_d holds the per-pair
! factors gpu_soap_pair_contract forms them from.
 logical :: contract_ang
 type(c_ptr) :: ang_rl_d
 integer(c_size_t) :: st_mask_d
 integer(c_size_t) :: st_size_rcut_hard
 integer(c_size_t) :: st_size_atom_sigma_r
 integer(c_size_t) :: st_size_W
 integer(c_size_t) :: st_size_S
 integer(c_size_t) :: st_size_i_beg
 integer(c_size_t) :: st_size_global_scaling
 integer(c_size_t) :: st_size_i_end
 integer(c_size_t) :: st_size_angular_exp_coeff
 integer(c_size_t) :: st_size_atom_sigma_t
 integer(c_size_t) :: st_size_atom_sigma_t_scaling
 integer(c_size_t) :: st_size_species
 integer(c_size_t) :: st_size_species_multiplicity
 integer(c_size_t) :: st_size_central_weight
 integer(c_size_t) :: st_size_preflm
 integer(c_size_t) :: st_do_central_d
 integer(c_size_t) :: size_tmp_var
 integer(c_size_t), intent(inout) :: st_W_d
 integer(c_size_t), intent(inout) :: st_S_d
 integer(c_size_t), intent(inout) :: st_multiplicity_array_d
  
 integer(c_int) :: bintybint
 integer(c_int) :: size_central_weight

 logical :: W_S_initialized = .false.!! NOTE CHANGING FROM SAVE BEHAVIOUR
 type(c_ptr) :: W_d_work
 type(c_ptr) :: S_d_work
 type(c_ptr) :: species_multiplicity_d
 type(c_ptr) :: species_d
! type(c_ptr) :: central_weight_d, atom_sigma_r_d, atom_sigma_t_d, atom_sigma_t_scaling_d, mask_d, do_central_d
 type(c_ptr) :: mask_d
 type(c_ptr) :: do_central_d
 integer(c_int) :: size_1_species
 integer(c_int) :: size_2_species
 integer(c_int) :: size_species_multiplicity
 integer(c_int) :: size_i_beg
 integer(c_int) :: size_i_end
 integer(c_int) :: size_rcut_hard
 integer(c_int) :: size_atom_sigma_t
 integer(c_int) :: size_atom_sigma_r
 integer(c_int) :: size_2_W
 integer(c_int) :: size_2_S
 integer(c_int) :: size_1_W
 integer(c_int) :: size_1_S
 integer(c_int) :: size_atom_sigma_t_scaling
 integer(c_int) :: size_global_scaling
 integer(c_int) :: size_alphamax
 integer(c_int) :: tmp_cint_val
! type(c_ptr) :: global_scaling_d, amplitude_scaling_d, alpha_max_d, nf_d
! type(c_ptr) :: amplitude_scaling_d, alpha_max_d
! type(c_ptr) :: alpha_max_d
 logical(c_bool) :: c_do_derivatives
 integer :: kij
 integer :: ntemp
 integer :: ntemp_der
 integer :: mode
 integer(c_size_t) :: ntemp_d
 integer(c_size_t) :: ntemp_der_d
 integer, allocatable, target :: k_idx(:)
  !real(c_double),allocatable, target :: amplitude_save(:),  amplitude_der_save(:)
  !type(c_ptr) :: amplitude_save_d,  amplitude_der_save_d 
 type(c_ptr) :: all_exp_coeff_temp2_d
 type(c_ptr) :: all_exp_coeff_temp1_d
 integer(c_size_t) :: st_size_amplitudes
 integer(c_size_t) :: st_size_exp_coeff_temp
 integer(c_size_t) :: st_size_alphamax
!-------------------

  
  ttt(1)=MPI_Wtime() 

  if( basis == "poly3gauss" )then
     bintybint=1000
  else if( basis == "poly3" )then
     bintybint=2000
  else if( basis == "poly3operator" )then
     bintybint=3000
  end if

  c_do_derivatives=logical( .false., kind=c_bool ) 
  if(do_derivatives) then 
     c_do_derivatives=logical( .true., kind=c_bool )
  endif


  if( do_timing )then
#ifdef _MPIF90    
 time3 = MPI_wtime() 
#else
     call cpu_time(time3)
#endif          
  end if

!-------------------
! Constants
  pi = dacos(-1.d0)
!-------------------



  if( do_timing )then
#ifdef _MPIF90    
    time1 = MPI_wtime()
#else
    call cpu_time(time1)
#endif
  end if

! Check if we need to expand the central atom
  allocate( do_central(1:n_species) )
  do i = 1, n_species
    if( central_weight(i) /= 0.d0 )then
      do_central(i) = .true.
    else
      do_central(i) = .false.
    end if
  end do


  rcut_max = 0.d0
  do i = 1, n_species
    if( rcut_hard(i) > rcut_max )then
      rcut_max = rcut_hard(i)
    end if
  end do


! This assigns begin and end indices to the components of the radial basis
  allocate( i_beg(1:n_species) )
  allocate( i_end(1:n_species) ) !integer arrays
  i_beg(1) = 1
  i_end(1) = alpha_max(1)
  do i = 2, n_species
    i_beg(i) = i_end(i-1) + 1
    i_end(i) = i_beg(i) + alpha_max(i) - 1
  end do



! Do some array allocation for the SOAP expansion part
  k_max = 1 + l_max*(l_max+1)/2 + l_max
  allocate( preflm(1:k_max) )
  allocate( plm_array(1:k_max) ) 
  allocate( eimphi(1:k_max) )
  allocate( prefl(0:l_max) ) 
  allocate( prefm(0:l_max) )
  allocate( fact_array(1:l_max) ) !real(dp)

  call get_preflm(preflm, l_max)

  st_size_preflm=k_max*sizeof(preflm(1))

  call gpu_malloc_async(preflm_d,st_size_preflm, gpu_stream)
  call cpy_htod( c_loc(preflm), preflm_d, st_size_preflm, gpu_stream)

  if( do_derivatives )then
    allocate( prefl_rad_der(0:l_max) ) ! real(dp)
    allocate( eimphi_rad_der(1:k_max) ) ! complex(dp)
  end if

  if( do_timing )then
#ifdef _MPIF90    
    time2 = MPI_wtime()
#else
    call cpu_time(time2)
#endif
    memory_time = time2 - time1
    time1 = time2
  end if


! This is to build the radial basis
  n_max = 0
  do i = 1, n_species
    n_max = n_max + alpha_max(i)
  end do

  if( recompute_basis )then
    if( allocated(W) .or. allocated(S) )then
      deallocate(W, S)
    end if

    allocate( W(1:n_max, 1:n_max) )
    allocate( S(1:n_max, 1:n_max) )

    W = 0.d0
    S = 0.d0

    size_tmp_var = n_max*n_max*c_double
    st_W_d = n_max*n_max*c_double
    st_S_d = n_max*n_max*c_double

    call gpu_malloc_async(W_d,size_tmp_var, gpu_stream)
    call gpu_malloc_async(S_d,size_tmp_var, gpu_stream)

    tmp_cint_val = 0

    call gpu_memset_async(S_d,tmp_cint_val,size_tmp_var, gpu_stream)
    call gpu_memset_async(W_d,0,size_tmp_var, gpu_stream)
    size_tmp_var = maxval(alpha_max)*maxval(alpha_max)*c_double

    !   This is done per species. Each loop iteration modifies the slice of the W and S matrices that
    !   corresponds to the species in question. The radial basis functions for species A are always
    !   assumed orthogonal to the basis functions for species B. W and S are therefore block diagonal.

    do i = 1, n_species
       !     We pass these temp arrays with the right size because the Lapack/Blas routines internally fail
       !     if the memory is not contiguous
       allocate( S_temp(1:alpha_max(i), 1:alpha_max(i)) )
       allocate( W_temp(1:alpha_max(i), 1:alpha_max(i)) )

       S_temp = 0.d0
       W_temp = 0.d0
       if( basis == "poly3gauss" )then
          call get_orthonormalization_matrix_poly3gauss(alpha_max(i), atom_sigma_r(i), rcut_hard(i), S_temp, W_temp)

          ! call get_orthonormalization_matrix_poly3gauss_gpu(alpha_max(i), atom_sigma_r(i), rcut_hard(i), S_d_work, W_d_work, cublas_handle, gpu_stream)
       else if( basis == "poly3" )then
          call get_orthonormalization_matrix_poly3(alpha_max(i), S_temp, W_temp)
          ! call get_orthonormalization_matrix_poly3_gpu(alpha_max(i), c_loc(S_temp), c_loc(W_temp), cublas_handle, gpu_stream)
       else if( basis == "poly3operator" )then
          call get_orthonormalization_matrix_poly3_tabulated(alpha_max(i), S_temp, W_temp)
       end if

       S(i_beg(i):i_end(i), i_beg(i):i_end(i)) = S_temp
       W(i_beg(i):i_end(i), i_beg(i):i_end(i)) = W_temp
       deallocate( S_temp, W_temp )
    end do

    size_tmp_var = n_max*n_max*c_double
    call cpy_htod(c_loc(S),S_d,size_tmp_var,gpu_stream)
    call cpy_htod(c_loc(W),W_d,size_tmp_var,gpu_stream)

    deallocate(S, W)
  
 end if



  if( do_timing )then
#ifdef _MPIF90    
    time2 = MPI_wtime()
#else
    call cpu_time(time2)
#endif    
    basis_time = time2 - time1
  end if

  ! This is for the expansion coefficients and the soap vectors
! On this branch these three are DUMMIES. The device computes and holds the
! coefficients (radial_exp_coeff_d, angular_exp_coeff_d, cnk_d, allocated
! below); the host copies were read only by get_derivatives, which this branch
! does not call. At their real size they cost n_max*8 + k_max*16 bytes per pair
! plus k_max*n_max*16 bytes per site, and the three memsets that followed
! touched every page of that once per batch.
!
! The leading extents stay so the sizeof(x(1,1)) expressions that size the
! DEVICE buffers keep working; only the extent over pairs and sites goes.
  allocate( radial_exp_coeff(1:n_max, 1:1) )
  allocate( angular_exp_coeff(1:k_max, 1:1) )
  allocate( cnk( 1:k_max, 1:n_max, 1:1) )

  ! Handle SOAP compression here
  allocate( skip_soap_component(0:l_max, 1:n_max, 1:n_max) )

  skip_soap_component = .false.
  if( compress_soap )then
     if( do_timing )then
#ifdef _MPIF90       
        time1 = MPI_wtime()
#else        
        call cpu_time(time1)
#endif
     end if
     n_soap = size(compress_soap_indices)
!    Each kept index marked once, rather than searched for once per component
!    on every batch.
     allocate( keep_component(1:n_max*(n_max+1)/2*(l_max+1)) )
     keep_component = .false.
     do i = 1, n_soap
        if( compress_soap_indices(i) >= 1 .and. compress_soap_indices(i) <= size(keep_component) )then
           keep_component(compress_soap_indices(i)) = .true.
        end if
     end do
     counter = 0
     do n = 1, n_max
        do np = n, n_max
           do l = 0, l_max
              counter = counter + 1
              skip_soap_component(l, np, n) = .not. keep_component(counter)
           end do
        end do
     end do
     deallocate( keep_component )
     if( do_timing )then
#ifdef _MPIF90
time2 = MPI_wtime()
#else        
        call cpu_time(time2)
#endif
        compress_time = time2 - time1
     end if
  else
     n_soap = n_max*(n_max+1)/2 * (l_max+1)
  end if

  if( do_timing )then
#ifdef _MPIF90
 time1 = MPI_wtime()
#else
     call cpu_time(time1)
#endif
  end if

  allocate( sqrt_dot_p(1:n_sites) )

! soap_d is allocated by the caller as n_soap*n_sites doubles; st_soap must
! match that allocation or the memset below runs past the end of the buffer.
  st_soap=n_soap*n_sites*sizeof(soap(1,1))
  st_soap_rap_der=n_soap*n_atom_pairs*sizeof(soap_rad_der(1,1))
  st_n_atom_pairs_int=n_atom_pairs*sizeof(k3_index(1))
  st_n_sites_int=n_sites*sizeof(n_neigh(1))
  st_n_sites_double=n_sites*sizeof(sqrt_dot_p(1))
  st_n_atom_pairs_double=n_atom_pairs*sizeof(rjs(1))
  st_skip_component=sizeof(skip_soap_component)

  ! sqrt_dot_p = 0.d0
  if( do_derivatives )then
     allocate( radial_exp_coeff_der(1:n_max, 1:1) )
     ! Dummies, all of them, for the reason given at the coefficient allocation
     ! above: these are computed and consumed on the device, and the only host
     ! reader is get_derivatives, which this branch never calls. At full size
     ! they come to about 28 kB per atom pair -- the largest single host cost in
     ! the SOAP path, and one paid once per batch. The leading extents are kept
     ! for the sizeof(x(1,1)) that size the device buffers.
     !
     ! Restoring them is a one-line-each change, and the `if( .false. )` debug
     ! dump further down needs exactly that before it can be switched on.
    allocate( angular_exp_coeff_rad_der(1:k_max, 1:1) )
    allocate( angular_exp_coeff_azi_der(1:k_max, 1:1) )
    allocate( angular_exp_coeff_pol_der(1:k_max, 1:1) )
    allocate( cnk_rad_der( 1:k_max, 1:n_max, 1:1) )
    allocate( cnk_azi_der( 1:k_max, 1:n_max, 1:1) )
    allocate( cnk_pol_der( 1:k_max, 1:n_max, 1:1) )
    allocate( soap_rad_der(1:n_soap, 1:1) )
    allocate( soap_azi_der(1:n_soap, 1:1) )
    allocate( soap_pol_der(1:n_soap, 1:1) )
    ! radial_exp_coeff_der = 0.d0
    ! angular_exp_coeff_rad_der = 0.d0
    ! angular_exp_coeff_azi_der = 0.d0
    ! angular_exp_coeff_pol_der = 0.d0
    ! cnk_rad_der = 0.d0
    ! soap_rad_der = 0.d0
    ! cnk_azi_der = 0.d0
    ! soap_azi_der = 0.d0
    ! cnk_pol_der = 0.d0
    ! soap_pol_der = 0.d0
  else
!   We need this dummy variable defined here. Note the decreased range for the second index
    allocate( radial_exp_coeff_der(1:n_max, 1:1) )
  end if

  
  if( do_timing )then
#ifdef _MPIF90
 time2 = MPI_wtime()
#else
    call cpu_time(time2)
#endif
    memory_time = memory_time + time2 - time1
    time1 = time2
  end if
  
  ! 18.6
  !call cpu_time(ttt(1))


  allocate(k_idx(1:n_sites))
  k_idx(1) = 0

  do i = 2, n_sites
     k_idx(i) = k_idx(i-1) + n_neigh(i-1)
  end do
  
! Sent as Fortran logicals and made bool on the device, not converted here
! pair by pair.
  if( present(mask_dev) )then
     mask_d = mask_dev
  else
     st_mask_d = n_atom_pairs*n_species*sizeof(mask(1,1))
     call gpu_malloc_async(mask_int_d, st_mask_d, gpu_stream)
     call cpy_htod(c_loc(mask), mask_int_d, st_mask_d, gpu_stream)
     st_mask_d = n_atom_pairs*n_species*sizeof(mask_elem)
     call gpu_malloc_async(mask_d, st_mask_d, gpu_stream)
     call gpu_logical_to_bool(mask_int_d, mask_d, n_atom_pairs*n_species, gpu_stream)
     call gpu_free_async(mask_int_d, gpu_stream)
  end if

  st_do_central_d= n_species*sizeof(do_central(1))
  call gpu_malloc_async(do_central_d, st_do_central_d, gpu_stream)
  call cpy_htod(c_loc(do_central), do_central_d, st_do_central_d, gpu_stream)

  size_rcut_hard=size(rcut_hard,1)
  st_size_rcut_hard=size_rcut_hard*sizeof(rcut_hard(1))
  size_atom_sigma_r=size(atom_sigma_r,1)
  st_size_atom_sigma_r=size_atom_sigma_r*sizeof(atom_sigma_r(1))

  ntemp = maxval(alpha_max)
  ntemp_der = ntemp
  if (do_derivatives) ntemp = ntemp+2
  
  ntemp_d=ntemp*n_atom_pairs*sizeof(radial_exp_coeff_der(1,1))
  ntemp_der_d=ntemp_der*n_atom_pairs*sizeof(radial_exp_coeff_der(1,1))
  st_rad_exp_coeff_der_double=n_max*n_atom_pairs*sizeof(radial_exp_coeff_der(1,1))

  call gpu_malloc_async(radial_exp_coeff_d, st_rad_exp_coeff_der_double, gpu_stream)
  call gpu_memset_async(radial_exp_coeff_d,0, st_rad_exp_coeff_der_double, gpu_stream)
  call gpu_malloc_async(radial_exp_coeff_temp1_d, ntemp_d, gpu_stream)
  call gpu_malloc_async(radial_exp_coeff_temp2_d, ntemp_d, gpu_stream)

!  if (do_derivatives)then 
     call gpu_malloc_async(radial_exp_coeff_der_d, st_rad_exp_coeff_der_double, gpu_stream)
     call gpu_memset_async(radial_exp_coeff_der_d,0, st_rad_exp_coeff_der_double, gpu_stream)
     !call cpy_htod(c_loc(radial_exp_coeff_der),radial_exp_coeff_der_d, st_rad_exp_coeff_der_double, gpu_stream)
     call gpu_malloc_async(radial_exp_coeff_der_temp_d, ntemp_der_d , gpu_stream) 
!  end if
  
  size_i_beg=size(i_beg,1)
  st_size_i_beg=size_i_beg*sizeof(i_beg(1))
  call gpu_malloc_async(i_beg_d, st_size_i_beg, gpu_stream)
  call cpy_htod(c_loc(i_beg),i_beg_d,st_size_i_beg, gpu_stream)

  size_i_end=size(i_end,1)
  st_size_i_end=size_i_end*sizeof(i_end(1))
  call gpu_malloc_async(i_end_d, st_size_i_end, gpu_stream)
  call cpy_htod(c_loc(i_end),i_end_d,st_size_i_end, gpu_stream)

  if( present(rjs_dev) )then
     rjs_d = rjs_dev
  else
     call gpu_malloc_async(rjs_d,st_n_atom_pairs_double, gpu_stream)
     call cpy_htod(c_loc(rjs),rjs_d, st_n_atom_pairs_double,gpu_stream)
  end if

  call gpu_malloc_async(n_neigh_d,st_n_sites_int,gpu_stream)
  call cpy_htod(c_loc(n_neigh),n_neigh_d, st_n_sites_int,gpu_stream)

! The pair -> site map and the per-site pair offsets. Built here rather than
! after the radial call because poly3operator needs the offsets to recognise
! the central pair, which is the one carrying central_weight.
! The pair -> site map is filled on the device from the offsets.
  allocate(k2_start(1:n_sites))

  k2 = 0
  do i = 1, n_sites
    k2_start(i) = k2
    k2 = k2 + n_neigh(i)
  end do

  call gpu_malloc_async(k2_start_d,st_n_sites_int,gpu_stream)
  call cpy_htod(c_loc(k2_start), k2_start_d, st_n_sites_int, gpu_stream)

  call gpu_malloc_async(k2_i_site_d,st_n_atom_pairs_int,gpu_stream)
  call gpu_soap_pair_site(n_sites, k2_start_d, n_neigh_d, k2_i_site_d, gpu_stream)

  mode = 0
  if( scaling_mode == "polynomial" ) mode =1
  if( basis == "poly3gauss" )then
!   Applies the global scaling too; with interpolation_tables non-central
!   pairs come off a device table (gap_soap_radial.cu).
    call gpu_radial_poly3gauss(n_atom_pairs, n_species, mask_d, rjs_d, rcut_hard_d, k2_i_site_d, k2_start_d, n_max, ntemp,&
                               c_do_derivatives, radial_exp_coeff_d, radial_exp_coeff_der_d, rcut_soft_d, atom_sigma_r_d, &
                               radial_exp_coeff_temp1_d, radial_exp_coeff_temp2_d, radial_exp_coeff_der_temp_d, i_beg_d, &
                               i_end_d, atom_sigma_r_scaling_d, mode, radial_enhancement, amplitude_scaling_d, alpha_max_d, &
                               nf_d, ntemp_der, W_d, global_scaling_d, gpu_stream)
!     call get_radial_expansion_coefficients_poly3gauss(n_sites, n_neigh, rjs, alpha_max(i), rcut_soft(i), &
!                                                       rcut_hard(i), atom_sigma_r(i), atom_sigma_r_scaling(i), &
!                                                       amplitude_scaling(i), nf(i), W(i_beg(i):i_end(i),i_beg(i):i_end(i)), &
!                                                       scaling_mode, mask(:,i), radial_enhancement, do_derivatives, &
!                                                       radial_exp_coeff(i_beg(i):i_end(i), :), &
!                                                       radial_exp_coeff_der(i_beg(i):i_end(i), :), k_idx(1:n_sites))
  else if( basis == "poly3" )then
    call gpu_radial_poly3(n_atom_pairs, n_species, mask_d, rjs_d, rcut_hard_d, n_sites, n_neigh_d, n_max, ntemp,&
                          c_do_derivatives, radial_exp_coeff_d, radial_exp_coeff_der_d, rcut_soft_d, atom_sigma_r_d, &
                          radial_exp_coeff_temp1_d, radial_exp_coeff_temp2_d, radial_exp_coeff_der_temp_d, i_beg_d, &
                          i_end_d, atom_sigma_r_scaling_d, mode, radial_enhancement, amplitude_scaling_d, alpha_max_d, &
                          nf_d, ntemp_der, W_d, do_central_d, central_weight_d, gpu_stream) 
!     call get_radial_expansion_coefficients_poly3(n_sites, n_neigh, rjs, alpha_max(i), rcut_soft(i), &
!                                                  rcut_hard(i), atom_sigma_r(i), atom_sigma_r_scaling(i), &
!                                                  amplitude_scaling(i), nf(i), W(i_beg(i):i_end(i),i_beg(i):i_end(i)), &
!                                                  scaling_mode, mask(:,i), radial_enhancement, do_derivatives, &
!                                                  do_central(i), central_weight(i), &
!                                                  radial_exp_coeff(i_beg(i):i_end(i), :), &
!                                                  radial_exp_coeff_der(i_beg(i):i_end(i), :) )
  else if( basis == "poly3operator" )then
!   The atom-independent basis coefficients A, packed as (1:7, 1:n_max) so that
!   the seven coefficients of one radial function are contiguous on the device.
!   They depend only on alpha_max, so this costs nothing and is not cached.
    allocate( A_operator(1:7, 1:n_max) )
    A_operator = 0.d0
    do i = 1, n_species
      allocate( A_temp(1:alpha_max(i), 1:7) )
      call get_constant_poly_coeff(alpha_max(i), 1.d0, A_temp)
      do j = 1, alpha_max(i)
        A_operator(1:7, i_beg(i)+j-1) = A_temp(j, 1:7)
      end do
      deallocate( A_temp )
    end do
    size_tmp_var = 7*n_max*sizeof(A_operator(1,1))
    call gpu_malloc_async(A_operator_d, size_tmp_var, gpu_stream)
    call cpy_htod(c_loc(A_operator), A_operator_d, size_tmp_var, gpu_stream)
    max_alpha = maxval(alpha_max)

    call gpu_radial_poly3operator(n_atom_pairs, n_species, mask_d, rjs_d, rcut_hard_d, rcut_soft_d, &
                                  atom_sigma_r_d, atom_sigma_r_scaling_d, amplitude_scaling_d, central_weight_d, &
                                  alpha_max_d, i_beg_d, i_end_d, k2_start_d, k2_i_site_d, A_operator_d, W_d, &
                                  n_max, max_alpha, mode, radial_enhancement, c_do_derivatives, &
                                  radial_exp_coeff_d, radial_exp_coeff_der_d, gpu_stream)

    call gpu_free_async(A_operator_d, gpu_stream)
    deallocate( A_operator )
  end if


  if( do_timing )then
#ifdef _MPIF90
    time2 = MPI_wtime()
#else
    call cpu_time(time2)
#endif
    radial_time = time2 - time1
    time1 = time2
  end if

! The angles' sines and cosines, once for the expansion and the rotation back to
! Cartesian: from xyz_d when given, otherwise from thetas and phis.
  call gpu_malloc_async(trig_d, 4*st_n_atom_pairs_double, gpu_stream)
  if( present(xyz_d) )then
     call gpu_soap_pair_trig(n_atom_pairs, rjs_d, xyz_d, c_null_ptr, c_null_ptr, trig_d, gpu_stream)
  else
     call gpu_malloc_async(phis_d,st_n_atom_pairs_double, gpu_stream)
     call cpy_htod(c_loc(phis),phis_d, st_n_atom_pairs_double, gpu_stream)
     call gpu_malloc_async(thetas_d,st_n_atom_pairs_double, gpu_stream)
     call cpy_htod(c_loc(thetas),thetas_d, st_n_atom_pairs_double, gpu_stream)
     call gpu_soap_pair_trig(n_atom_pairs, rjs_d, c_null_ptr, thetas_d, phis_d, trig_d, gpu_stream)
     call gpu_free_async(thetas_d,gpu_stream)
     call gpu_free_async(phis_d,gpu_stream)
  end if

  st_size_angular_exp_coeff=k_max*n_atom_pairs*sizeof(angular_exp_coeff(1,1))
  call gpu_malloc_async(angular_exp_coeff_d,st_size_angular_exp_coeff,gpu_stream) 

  keep = .false.
  if( present(keep_expansion) ) keep = keep_expansion .and. do_derivatives
! Not with the cnk dump, which reads the stored derivatives, nor above l_max 60,
! where the contraction's factorial ratios leave double range.
  contract_ang = keep .and. .not. dump_cnk_on() .and. l_max <= 60
  ang_rl_d = c_null_ptr
  angular_exp_coeff_rad_der_d = c_null_ptr
  angular_exp_coeff_azi_der_d = c_null_ptr
  angular_exp_coeff_pol_der_d = c_null_ptr
  if( contract_ang )then
!    (2*l_max+6) x n_atom_pairs doubles, then n_atom_pairs+2 ints
     st_ang_rl=(2*l_max+6)*n_atom_pairs*sizeof(rcut_max) + (n_atom_pairs+2)*sizeof(n_atom_pairs)
     call gpu_malloc_async(ang_rl_d,st_ang_rl,gpu_stream)
  else if (do_derivatives) then
     st_ang_exp_coeff_rad_der=k_max*n_atom_pairs*sizeof(angular_exp_coeff_rad_der(1,1))
     call gpu_malloc_async(angular_exp_coeff_rad_der_d,st_ang_exp_coeff_rad_der,gpu_stream)
     call gpu_malloc_async(angular_exp_coeff_azi_der_d,st_ang_exp_coeff_rad_der,gpu_stream)
     call gpu_malloc_async(angular_exp_coeff_pol_der_d,st_ang_exp_coeff_rad_der,gpu_stream)
  end if
  

! gpu_radial_poly3gauss did this for poly3gauss.
  if( basis /= "poly3gauss" )then
    call gpu_get_radial_exp_coeff_poly3gauss(radial_exp_coeff_d, radial_exp_coeff_der_d, &
                                  i_beg_d, i_end_d, &
                                  global_scaling_d, &
                                  n_max, n_atom_pairs, n_species, &
                                  c_do_derivatives, bintybint, &
                                  rcut_hard_d, &
                                  k2_i_site_d, k2_start_d, &
                                  gpu_stream)
  end if

! Debug: dump the radial expansion coefficients and their derivatives at full
! precision, for a direct comparison against the CPU build. Enabled by setting
! TURBOGAP_DUMP_RADIAL; off by default. The layout is (n_max, n_atom_pairs) on
! both sides, so the two files are diffable line for line.
  if( dump_radial_on() )then
    allocate( rad_exp_dump(1:n_max, 1:n_atom_pairs) )
    allocate( rad_exp_der_dump(1:n_max, 1:n_atom_pairs) )
    call cpy_dtoh(radial_exp_coeff_d, c_loc(rad_exp_dump), st_rad_exp_coeff_der_double, gpu_stream)
    call cpy_dtoh(radial_exp_coeff_der_d, c_loc(rad_exp_der_dump), st_rad_exp_coeff_der_double, gpu_stream)
    call gpu_stream_sync( gpu_stream )
    open(unit=78, file="radial_exp_coeff_dump.dat", status="unknown", position="append")
    write(78,'(A,2I8)') "# n_atom_pairs n_max ", n_atom_pairs, n_max
    do k2 = 1, n_atom_pairs
      do n = 1, n_max
        write(78,'(2I8,1X,ES26.16,1X,ES26.16,1X,ES26.16)') k2, n, rjs(k2), &
          rad_exp_dump(n,k2), rad_exp_der_dump(n,k2)
      end do
    end do
    close(78)
    deallocate( rad_exp_dump, rad_exp_der_dump )
  end if

  ! For the angular expansion the masking works differently, since we do not have a species-augmented basis as in the
  ! radial expansion part.
  ! call get_angular_expansion_coefficients(n_sites, n_neigh, thetas, phis, rjs, atom_sigma_t, atom_sigma_t_scaling, &

  ! call get_angular_expansion_coefficients(n_sites, n_neigh, thetas, phis, rjs, &
  !                                         rcut_max, l_max, eimphi, preflm, plm_array, prefl, prefm, &
  !                                         fact_array, mask, n_species, eimphi_rad_der, &
  !                                         do_derivatives, prefl_rad_der, angular_exp_coeff, angular_exp_coeff_rad_der, &
  !                                         angular_exp_coeff_azi_der, angular_exp_coeff_pol_der, &
  !                                         angular_exp_coeff_d, angular_exp_coeff_rad_der_d, &
  !                                         angular_exp_coeff_azi_der_d, angular_exp_coeff_pol_der_d, n_atom_pairs, &
  !                                         thetas_d, preflm_d, rjs_d, phis_d, mask_d,  &
  !                                         atom_sigma_t_d, atom_sigma_t_scaling_d,gpu_stream)


  if( contract_ang )then
  call get_angular_expansion_coefficients(&
         l_max,                 &
         n_atom_pairs,         &
         n_species,            &
         do_derivatives,       &
         rcut_max,                 &
         atom_sigma_t_d,      &
         atom_sigma_t_scaling_d, &
         angular_exp_coeff_azi_der_d,  &
         angular_exp_coeff_d,          &
         angular_exp_coeff_pol_der_d,  &
         angular_exp_coeff_rad_der_d,  &
         mask_d,               &
         trig_d,               &
         preflm_d,             &
         rjs_d,                &
         gpu_stream,           &
         ang_rl_d)
  else
  call get_angular_expansion_coefficients(&
         l_max,                 &  
         n_atom_pairs,         &
         n_species,            &
         do_derivatives,       &
         rcut_max,                 &
         atom_sigma_t_d,      &
         atom_sigma_t_scaling_d, &
         angular_exp_coeff_azi_der_d,  &
         angular_exp_coeff_d,          &
         angular_exp_coeff_pol_der_d,  &
         angular_exp_coeff_rad_der_d,  &
         mask_d,               &
         trig_d,               &
         preflm_d,             &
         rjs_d,                &
         gpu_stream)
  end if

  if( do_timing )then
#ifdef _MPIF90
    time2 = MPI_wtime() 
#else
    call cpu_time(time2)
#endif
    angular_time = time2 - time1
  end if


  if( do_timing )then
#ifdef _MPIF90
time1 = MPI_wtime() 
#else
    call cpu_time(time1)
#endif
  end if
 
  
  st_cnk=k_max*n_max*n_sites*sizeof(cnk(1,1,1))

  call gpu_malloc_async(cnk_d,st_cnk,gpu_stream) 
   
  
  size_1_species=size(species,1)
  size_2_species=size(species,2)
  st_size_species=size_1_species*size_2_species*sizeof(species(1,1))

  call gpu_malloc_async(species_d, st_size_species,gpu_stream)
  call cpy_htod(c_loc(species),species_d,st_size_species, gpu_stream)

  size_species_multiplicity=size(species_multiplicity,1)
  st_size_species_multiplicity=size_species_multiplicity*sizeof(species_multiplicity(1))

  call gpu_malloc_async(species_multiplicity_d,st_size_species_multiplicity,gpu_stream)
  call cpy_htod(c_loc(species_multiplicity), species_multiplicity_d, &
                                     st_size_species_multiplicity,gpu_stream)
  
  call gpu_get_cnk(radial_exp_coeff_d, angular_exp_coeff_d, &
                             cnk_d, &
                             n_neigh_d, k2_start_d, &
                             n_sites,  n_atom_pairs,n_soap, k_max, n_max, l_max, &
                             bintybint, & 
                             atom_sigma_r_d, atom_sigma_t_d, rcut_hard_d, &
                             central_weight_d, species_d, i_beg_d, i_end_d, &
                             radial_enhancement, species_multiplicity_d, &
                             W_d, S_d, size_1_species, gpu_stream)



  call gpu_memset_async(soap_d, 0, st_soap, gpu_stream)


  
! Do derivatives
  if( do_derivatives )then

     pi = dacos(-1.d0)

!    Debug: dump cnk_rad_der so it can be diffed against the CPU reference.
!    Enabled by setting TURBOGAP_DUMP_CNK; off by default. gpu_get_soap_der
!    builds cnk_*_der as it goes, so only this dump materialises them.
!    The device buffer is laid out as (n_atom_pairs, k_max, n_max), i.e. the
!    transpose of the host cnk_rad_der(k_max, n_max, n_atom_pairs), so it is
!    received into a matching temporary and written in (k2, n, k) order.
     if( dump_cnk_on() )then
       st_cnk_rap_der=k_max*n_max*n_atom_pairs*sizeof(cnk_rad_der(1,1,1))
       call gpu_malloc_async(cnk_rad_der_d,st_cnk_rap_der,gpu_stream)
       call gpu_malloc_async(cnk_azi_der_d,st_cnk_rap_der,gpu_stream)
       call gpu_malloc_async(cnk_pol_der_d,st_cnk_rap_der,gpu_stream)
       call gpu_get_derivatives(radial_exp_coeff_d, angular_exp_coeff_d, radial_exp_coeff_der_d, &
            angular_exp_coeff_rad_der_d, angular_exp_coeff_azi_der_d, angular_exp_coeff_pol_der_d, &
            cnk_rad_der_d, cnk_azi_der_d, cnk_pol_der_d, &
            rjs_d, &
            rcut_max, &
            n_atom_pairs, n_sites,  n_soap, k_max, n_max, l_max, gpu_stream)
       allocate( cnk_rad_der_dump(1:n_atom_pairs, 1:k_max, 1:n_max) )
       call cpy_dtoh(cnk_rad_der_d, c_loc(cnk_rad_der_dump), st_cnk_rap_der, gpu_stream)
       call gpu_stream_sync( gpu_stream )
       open(unit=77, file="cnk_rad_der_gpu.dat", status="unknown")
       write(77,'(A,3I8)') "# n_atom_pairs k_max n_max ", n_atom_pairs, k_max, n_max
       do k2 = 1, min(20, n_atom_pairs)
         do n = 1, n_max
           do k = 1, k_max
             write(77,'(3I6,1X,ES14.6,2ES26.16)') k2, n, k, rjs(k2), &
               dble(cnk_rad_der_dump(k2,k,n)), dimag(cnk_rad_der_dump(k2,k,n))
           end do
         end do
       end do
       close(77)
       deallocate( cnk_rad_der_dump )

!      The two inputs cnk_rad_der is built from. radial_exp_coeff_der_d has
!      the same (n_max, n_atom_pairs) layout as the host array, whereas
!      angular_exp_coeff_rad_der_d is stored transposed as
!      (n_atom_pairs, k_max), so each is received into a matching temporary.
       allocate( rad_exp_der_dump(1:n_max, 1:n_atom_pairs) )
       call cpy_dtoh(radial_exp_coeff_der_d, c_loc(rad_exp_der_dump), &
                     st_rad_exp_coeff_der_double, gpu_stream)
       allocate( ang_rad_der_dump(1:n_atom_pairs, 1:k_max) )
       call cpy_dtoh(angular_exp_coeff_rad_der_d, c_loc(ang_rad_der_dump), &
                     st_ang_exp_coeff_rad_der, gpu_stream)
       call gpu_stream_sync( gpu_stream )

       open(unit=77, file="radial_exp_coeff_der_gpu.dat", status="unknown")
       write(77,'(A,3I8)') "# n_atom_pairs n_max ", n_atom_pairs, n_max
       do k2 = 1, min(20, n_atom_pairs)
         do n = 1, n_max
           write(77,'(2I6,1X,ES14.6,ES26.16)') k2, n, rjs(k2), rad_exp_der_dump(n,k2)
         end do
       end do
       close(77)

       open(unit=77, file="angular_exp_coeff_rad_der_gpu.dat", status="unknown")
       write(77,'(A,3I8)') "# n_atom_pairs k_max ", n_atom_pairs, k_max
       do k2 = 1, min(20, n_atom_pairs)
         do k = 1, k_max
           write(77,'(2I6,1X,ES14.6,2ES26.16)') k2, k, rjs(k2), &
             dble(ang_rad_der_dump(k2,k)), dimag(ang_rad_der_dump(k2,k))
         end do
       end do
       close(77)

       deallocate( rad_exp_der_dump, ang_rad_der_dump )
       call gpu_free_async(cnk_rad_der_d,gpu_stream)
       call gpu_free_async(cnk_azi_der_d,gpu_stream)
       call gpu_free_async(cnk_pol_der_d,gpu_stream)
     end if

  end if

  if( do_timing )then
#ifdef _MPIF90
time2 = MPI_wtime() 
#else
    call cpu_time(time2)
#endif
    coeff_time = time2 - time1
  end if

  
  if( do_timing )then
#ifdef _MPIF90
time1 = MPI_wtime() 
#else
    call cpu_time(time1)
#endif
  end if

! Create the multiplicity array
  if( recompute_basis )then
    counter2 = 0
    do n = 1, n_max
      do np = n, n_max
        do l = 0, l_max
          if( skip_soap_component(l, np, n) )cycle
          do m = 0, l
            counter2 = counter2 + 1
          end do
        end do
      end do
    end do
    if( allocated(multiplicity_array) )then
      deallocate(multiplicity_array)
    end if
    allocate( multiplicity_array(1:counter2) )

    counter2 = 0
    do n = 1, n_max
      do np = n, n_max
        do l = 0, l_max
          if( skip_soap_component(l, np, n) )cycle
          do m = 0, l
            counter2 = counter2 + 1
            multiplicity = 1.d0
            if( n /= np )then
              multiplicity = multiplicity * dsqrt(2.d0)
            end if
            if( m > 0 )then
              multiplicity = multiplicity * 2.d0
            end if
            multiplicity_array(counter2) = multiplicity
          end do
        end do
      end do
   end do

   n_multiplicity=size(multiplicity_array,1)
   st_n_multiplicity_double=n_multiplicity*sizeof(multiplicity_array(1))
   st_multiplicity_array_d = st_n_multiplicity_double

   call gpu_malloc_async(multiplicity_array_d, st_n_multiplicity_double,gpu_stream)
   call cpy_htod(c_loc( multiplicity_array), multiplicity_array_d, st_n_multiplicity_double, gpu_stream)
     
  end if
  recompute_basis = .false.

  
  call gpu_malloc_async(sqrt_dot_p_d, st_n_sites_double,gpu_stream)
  call gpu_malloc_async(skip_soap_component_d, st_skip_component,gpu_stream)
  call cpy_htod(c_loc(skip_soap_component), skip_soap_component_d, st_skip_component,gpu_stream)

  

  call gpu_get_sqrt_dot_p(sqrt_dot_p_d, soap_d, multiplicity_array_d, &
                                    cnk_d, skip_soap_component_d,  &
                                    n_sites, n_soap, n_max,l_max, gpu_stream)


  if( keep )then
     call gpu_soap_keep_expansion(soap_d, sqrt_dot_p_d, cnk_d, radial_exp_coeff_d, radial_exp_coeff_der_d, &
          angular_exp_coeff_d, angular_exp_coeff_rad_der_d, angular_exp_coeff_azi_der_d, angular_exp_coeff_pol_der_d, &
          ang_rl_d, preflm_d, &
          rjs_d, trig_d, k2_i_site_d, k2_start_d, n_neigh_d, multiplicity_array_d, skip_soap_component_d, &
          rcut_max, n_sites, n_atom_pairs, n_soap, k_max, n_max, l_max, gpu_stream)
  else if( do_derivatives )then
     !   Derivatives of the SOAP descriptor in spherical coordinates
     !****************************
     ! Uncomment for detailed timing check

     ! call cpu_time(time1)
     !****************************

     allocate(k3_index(1:n_atom_pairs))
     allocate(i_k2_start(1:n_sites))
     
     k2 = 0
     maxneigh=0
     do i = 1, n_sites
        if(n_neigh(i)>maxneigh) maxneigh=n_neigh(i)
        do j = 1, n_neigh(i)
           k2 = k2 + 1
           !       Transform to Cartesian
           if( j == 1 )then
              k3_index(k2) = k2
              i_k2_start(i)=k2
           else
              k3_index(k2)=k3_index(k2-1)
           end if
        end do
     end do



     call gpu_malloc_async(i_k2_start_d,st_n_sites_int,gpu_stream)
     call cpy_htod(c_loc(i_k2_start),i_k2_start_d,st_n_sites_int, gpu_stream)

     call gpu_malloc_async(k3_index_d,st_n_atom_pairs_int,gpu_stream)
     call cpy_htod(c_loc(k3_index),k3_index_d, st_n_atom_pairs_int, gpu_stream)
     !call cpy_htod(c_loc(soap_cart_der),soap_cart_der_d, st_soap_cart_der)
     call gpu_malloc_async(soap_rad_der_d, st_soap_rap_der,gpu_stream)
     call gpu_malloc_async(soap_azi_der_d, st_soap_rap_der,gpu_stream)
     call gpu_malloc_async(soap_pol_der_d, st_soap_rap_der,gpu_stream)


     call gpu_get_soap_der(soap_d, sqrt_dot_p_d, soap_cart_der_d, &
          soap_rad_der_d, soap_azi_der_d, soap_pol_der_d, &
          trig_d,rjs_d, &
          multiplicity_array_d, &
          cnk_d, radial_exp_coeff_d, radial_exp_coeff_der_d, angular_exp_coeff_d, &
          angular_exp_coeff_rad_der_d, angular_exp_coeff_azi_der_d, angular_exp_coeff_pol_der_d, rcut_max, &
          n_neigh_d, i_k2_start_d, k2_i_site_d, k3_index_d, skip_soap_component_d, &
          n_sites, n_atom_pairs, n_soap, k_max, n_max, l_max, maxneigh, gpu_stream) 


     !call cpy_dtoh(soap_cart_der_d,c_loc(soap_cart_der), st_soap_cart_der)

  end if
! Now we normalize the soap vectors:
  call gpu_soap_normalize(soap_d, sqrt_dot_p_d, n_soap, n_sites, gpu_stream)


! This is for debugging
 if( .false. )then
    
    call cpy_dtoh(soap_rad_der_d, c_loc(soap_rad_der),st_soap_rap_der, gpu_stream)
    call cpy_dtoh(soap_azi_der_d, c_loc(soap_azi_der),st_soap_rap_der, gpu_stream)
    call cpy_dtoh(soap_pol_der_d, c_loc(soap_pol_der),st_soap_rap_der, gpu_stream)
    call cpy_dtoh(sqrt_dot_p_d, c_loc(sqrt_dot_p), st_n_sites_double, gpu_stream) ! blocking or asynchronous?

   open(unit=10, file="gpu_soap_desc.dat", status="unknown")

   do i = 1, 23 
    write(10, *) soap(1:n_soap, i)
   enddo
   open(unit=10, file="gpu_soap_rad_der.dat", status="unknown", position="append")
   do i = 1, 23 
   write(10, *) soap_rad_der(1:n_soap, i)
   enddo
   close(10)
   open(unit=10, file="gpu_soap_azi_der.dat", status="unknown", position="append")
   do i = 1, 23 
   write(10, *) soap_azi_der(1:n_soap, i)
   enddo
   close(10)
   open(unit=10, file="gpu_soap_pol_der.dat", status="unknown", position="append")
   do i = 1, 23 
   write(10, *) soap_pol_der(1:n_soap, i)
   enddo
   close(10)
   open(unit=10, file="gpu_soap_cart_der.dat", status="unknown")
   do i = 1, 23  !431+1, 431+23
     write(10, *) soap_cart_der(1, 1:n_soap, i)
     write(10, *) soap_cart_der(2, 1:n_soap, i)
     write(10, *) soap_cart_der(3, 1:n_soap, i)
     write(10, *)
   end do
   close(10)
   open(unit=10, file="gpu_norm.dat", status="unknown", position="append")
   write(10, *) sqrt_dot_p(317)
   close(10)
  stop

  end if

  deallocate( eimphi, & 
       preflm, & ! deallocate
       plm_array, & ! deallocate
       prefl, & ! deallocate
       prefm, & ! deallocate
       fact_array, & ! deallocate
       radial_exp_coeff, & ! deallocate
       angular_exp_coeff, & ! deallocate
       cnk, & ! deallocate &
       i_beg, & ! deallocate
       i_end, & ! deallocate
       do_central, & ! deallocate
       sqrt_dot_p, & ! deallocate
       skip_soap_component, & ! deallocate
       k_idx, & ! deallocate
       k2_start)


  
  if( do_derivatives )then
     deallocate( radial_exp_coeff_der, & ! deallocate
          angular_exp_coeff_rad_der, & ! deallocate
          soap_rad_der, & ! deallocate
          soap_azi_der, & ! deallocate
          soap_pol_der, & ! deallocate
          cnk_rad_der, & ! deallocate
          cnk_azi_der, & ! deallocate
          cnk_pol_der, & ! deallocate
          eimphi_rad_der, & ! deallocate
          angular_exp_coeff_azi_der, & ! deallocate
          prefl_rad_der, & ! deallocate
          angular_exp_coeff_pol_der)

     if( .not. keep )then
     deallocate( k3_index, i_k2_start )

     call gpu_free_async(i_k2_start_d,gpu_stream)
     call gpu_free_async(k3_index_d,gpu_stream)

     call gpu_free_async(soap_rad_der_d,gpu_stream)
     call gpu_free_async(soap_azi_der_d,gpu_stream)
     call gpu_free_async(soap_pol_der_d,gpu_stream)

     call gpu_free_async(angular_exp_coeff_rad_der_d,gpu_stream)
     call gpu_free_async(angular_exp_coeff_azi_der_d,gpu_stream)
     call gpu_free_async(angular_exp_coeff_pol_der_d,gpu_stream)
     end if


  else
     deallocate( radial_exp_coeff_der )
  end if

  if( do_timing )then
#ifdef _MPIF90
time2 = MPI_wtime() 
#else
    call cpu_time(time2)
#endif
    soap_time = time2-time1
    total_time = time2 - time3
    write(*,*)'                                       |'
    write(*,*)'SOAP timings:                          |'
    write(*,*)'                                       |'
    write(*,'(A, F8.3, A)') '  *) Radial expansion: ', radial_time, ' seconds |'
    write(*,'(A, F6.3, A)') '  *) Radial basis build: ', basis_time, ' seconds |'
    write(*,'(A, F7.3, A)') '  *) Angular expansion: ', angular_time, ' seconds |'
    write(*,'(A, F7.3, A)') '  *) Expansion coeffs.: ', coeff_time, ' seconds |'
    write(*,'(A, F7.3, A)') '  *) SOAP vector build: ', soap_time, ' seconds |'
    if( compress_soap )then
      write(*,'(A, F8.3, A)') '  *) SOAP compression: ', compress_time, ' seconds |'
    end if
    write(*,'(A, F7.3, A)') '  *) Memory allocation: ', memory_time, ' seconds |'
    write(*,'(A, F19.3, A)') '  *) Total: ', total_time, ' seconds |'
    write(*,*)'                                       |'
    write(*,*)'.......................................|'
 end if

 call gpu_free_async(do_central_d, gpu_stream)

 call gpu_free_async(radial_exp_coeff_temp1_d, gpu_stream)
 call gpu_free_async(radial_exp_coeff_temp2_d, gpu_stream)
 call gpu_free_async(radial_exp_coeff_der_temp_d,gpu_stream)

! Kept ones are gpu_soap_expansion_release's to free.
 if( .not. keep )then
  call gpu_free_async(radial_exp_coeff_d, gpu_stream)
  call gpu_free_async(radial_exp_coeff_der_d,gpu_stream)
  call gpu_free_async(angular_exp_coeff_d,gpu_stream)
  call gpu_free_async(trig_d,gpu_stream)
  call gpu_free_async(rjs_d,gpu_stream)
  call gpu_free_async(k2_start_d,gpu_stream)
  call gpu_free_async(n_neigh_d,gpu_stream)
  call gpu_free_async(k2_i_site_d,gpu_stream)
  call gpu_free_async(sqrt_dot_p_d,gpu_stream)
  call gpu_free_async(cnk_d, gpu_stream)
 end if
  call gpu_free_async(mask_d,gpu_stream)
  call gpu_free_async(species_d,gpu_stream)
  call gpu_free_async(species_multiplicity_d,gpu_stream)
  call gpu_free_async(preflm_d,gpu_stream)
  call gpu_free_async(i_beg_d,gpu_stream)
  call gpu_free_async(i_end_d,gpu_stream)
  call gpu_free_async(skip_soap_component_d,gpu_stream)

  ttt(2)=MPI_Wtime()
  time_get_soap=time_get_soap+ttt(2)-ttt(1)

  end subroutine get_soap
!**************************************************************************











!**************************************************************************
  subroutine get_derivatives(radial_exp_coeff, angular_exp_coeff, radial_exp_coeff_der, &
                             angular_exp_coeff_rad_der, angular_exp_coeff_azi_der, angular_exp_coeff_pol_der, &
                             n_sites, n_max, l_max, n_neigh, rjs, cutoff, cnk_rad_der, cnk_azi_der, cnk_pol_der )

    implicit none

 real(dp), intent(in) :: radial_exp_coeff(:,:)
 real(dp), intent(in) :: radial_exp_coeff_der(:,:)
 real(dp), intent(in) :: rjs(:)
 real(dp), intent(in) :: cutoff
 complex(dp), intent(in) :: angular_exp_coeff(:,:)
 complex(dp) :: angular_exp_coeff_rad_der(:,:)
 complex(dp) :: angular_exp_coeff_azi_der(:,:)
 complex(dp) :: angular_exp_coeff_pol_der(:,:)
 complex(dp), intent(out) :: cnk_rad_der(:,:,:)
 complex(dp), intent(out) :: cnk_azi_der(:,:,:)
 complex(dp), intent(out) :: cnk_pol_der(:,:,:)
 integer, intent(in) :: n_sites
 integer, intent(in) :: n_max
 integer, intent(in) :: l_max
 integer, intent(in) :: n_neigh(:)
 integer :: k2
 integer :: i
 integer :: j
 integer :: n
 integer :: m
 integer :: k
 integer :: l
 real(dp) :: pi

    pi = dacos(-1.d0)


    k2 = 0
    do i = 1, n_sites
!     We could skip j = 1, which is the central atom
      do j = 1, n_neigh(i)
        k2 = k2 + 1
        if( rjs(k2) < cutoff )then
          do n = 1, n_max
            do l = 0, l_max
              do m = 0, l
                k = 1 + l*(l+1)/2 + m
!               Radial derivatives:
                cnk_rad_der(k, n, k2) = 4.d0*pi * ( angular_exp_coeff(k, k2) * radial_exp_coeff_der(n, k2) + &
                                         angular_exp_coeff_rad_der(k, k2) * radial_exp_coeff(n, k2) )
!               Azimuthal angle derivatives:
                cnk_azi_der(k, n, k2) = 4.d0*pi * angular_exp_coeff_azi_der(k, k2) * radial_exp_coeff(n, k2)
!               Polar angle derivatives:
                cnk_pol_der(k, n, k2) = 4.d0*pi * angular_exp_coeff_pol_der(k, k2) * radial_exp_coeff(n, k2)
              end do
            end do
          end do
        end if
      end do
    end do

    return
  end subroutine
!**************************************************************************







!**************************************************************************
  subroutine assign_species_multiplicity(max_species_multiplicity, species_types_soap, xyz_species, &
                                         xyz_species_supercell, n_species_soap, all_atoms, which_atom, &
                                         indices, n_neigh, n_atom_pairs, neighbors_list, mask_species, &
                                         species, species_multiplicity, species_multiplicity_supercell )
!                                         species, species_multiplicity )

    implicit none

!   Input variables
 integer, intent(in) :: max_species_multiplicity
 integer, intent(in) :: n_species_soap
 integer, intent(in) :: which_atom
 integer, intent(in) :: indices(1:3)
 integer, intent(in) :: n_neigh(:)
 integer, intent(in) :: n_atom_pairs
 integer, intent(in) :: neighbors_list(:)
 character*8, intent(in) :: species_types_soap(:)
 character*8, intent(in) :: xyz_species(:)
 character*8, intent(in) :: xyz_species_supercell(:)
 logical, intent(in) :: all_atoms

!   Output variables
 integer, allocatable, intent(out) :: species(:,:)
 integer, allocatable, intent(out) :: species_multiplicity(:)
 integer, allocatable, intent(out) :: species_multiplicity_supercell(:)
!    integer, allocatable :: species_multiplicity_supercell(:)
 logical, allocatable, intent(out) :: mask_species(:,:)

!   Internal variables
 integer, allocatable :: species_supercell(:,:)
 integer :: n_sites
 integer :: n_sites_supercell
 integer :: i
 integer :: j
 integer :: k
 integer :: i2
 integer :: j2
 integer :: k2
 integer :: ijunk
 integer :: counter


    n_sites = size(xyz_species)
    n_sites_supercell = size(xyz_species_supercell)

    allocate( species(1:max_species_multiplicity, 1:n_sites) )
    allocate( species_multiplicity(1:n_sites) )
    species = 0
    species_multiplicity = 0

    do i = 1, n_sites
      do j = 1, n_species_soap
        if( xyz_species(i) == species_types_soap(j) )then
          species_multiplicity(i) = species_multiplicity(i) + 1
          species(species_multiplicity(i), i) = j
        end if
      end do
    end do

    if( n_sites_supercell > n_sites )then
      allocate( species_supercell(1:max_species_multiplicity, 1:n_sites_supercell) )
      allocate( species_multiplicity_supercell(1:n_sites_supercell) )
      species_supercell = 0
      species_multiplicity_supercell = 0
!      counter = 0
!      do i2 = 1, indices(1)
!        do j2 = 1, indices(2)
!          do k2 = 1, indices(3)
!            do i = 1, n_sites
!              counter = counter + 1
!              species_supercell(:, counter) = species(:, i)
!            end do
!          end do
!        end do
!      end do
      do i = 1, n_sites_supercell
        do j = 1, n_species_soap
          if( xyz_species_supercell(i) == species_types_soap(j) )then
            species_multiplicity_supercell(i) = species_multiplicity_supercell(i) + 1
            species_supercell(species_multiplicity_supercell(i), i) = j
          end if
        end do
      end do
    else
      allocate( species_supercell(1:max_species_multiplicity, 1:n_sites_supercell) )
      allocate( species_multiplicity_supercell(1:n_sites_supercell) )
      species_supercell = species
      species_multiplicity_supercell = species_multiplicity
    end if

!   This is perhaps not the most efficient way to select only one atom, fix in the future <----- FIX THIS
    if( .not. all_atoms )then
      n_sites = 1
      deallocate( species )
      allocate( species(1:max_species_multiplicity, 1:n_sites) )
      species(1:max_species_multiplicity, 1) = species_supercell(1:max_species_multiplicity, which_atom)
      species_supercell(1:max_species_multiplicity, which_atom) = species_supercell(1:max_species_multiplicity, 1)
      species_supercell(1:max_species_multiplicity, 1) = species(1:max_species_multiplicity, 1)

      ijunk = species_multiplicity(which_atom)
      deallocate( species_multiplicity )
      allocate( species_multiplicity(1:n_sites) )
      species_multiplicity(1) = ijunk
    end if

    allocate( mask_species(1:n_atom_pairs, 1:n_species_soap) )
    mask_species = .false.

    k2 = 0
    do i = 1, n_sites
      do k = 1, n_neigh(i)
        k2 = k2 + 1
        j = neighbors_list(k2)
!        if( k == 1 )then
!          do i2 = 1, species_multiplicity_supercell(i)
!            mask_species(k2, species_supercell(i2, j)) = .true.
!          end do
!        else
!          do i2 = 1, species_multiplicity_supercell(i)
!            mask_species(k2, species_supercell(i2, j)) = .true.
!          end do
!        end if
          do i2 = 1, species_multiplicity_supercell(i)
            if( species_supercell(i2, j) > 0 )then
              mask_species(k2, species_supercell(i2, j)) = .true.
            end if
          end do
      end do
    end do

!    deallocate( species_supercell, species_multiplicity_supercell )
    deallocate( species_supercell )


  end subroutine
!**************************************************************************



!**************************************************************************
!
! The supercell half of assign_species_multiplicity. It depends on the
! structure only, so a caller splitting the sites into batches computes it
! once and passes it to assign_species_multiplicity_batch for each batch.
!
  subroutine get_species_supercell(species_types_soap, xyz_species_supercell, n_species_soap, &
                                   species_supercell, species_multiplicity_supercell)

    implicit none

    integer, intent(in) :: n_species_soap
    character*8, intent(in) :: species_types_soap(:)
    character*8, intent(in) :: xyz_species_supercell(:)
    integer, allocatable, intent(out) :: species_supercell(:,:)
    integer, allocatable, intent(out) :: species_multiplicity_supercell(:)

    integer :: max_species_multiplicity
    integer :: n_sites_supercell
    integer :: i
    integer :: j
    integer :: k

    max_species_multiplicity = 0
    do i = 1, n_species_soap
      k = 1
      do j = i + 1, n_species_soap
        if( species_types_soap(i) == species_types_soap(j) )then
          k = k + 1
        end if
      end do
      max_species_multiplicity = max(max_species_multiplicity, k)
    end do

    n_sites_supercell = size(xyz_species_supercell)
    allocate( species_supercell(1:max_species_multiplicity, 1:n_sites_supercell) )
    allocate( species_multiplicity_supercell(1:n_sites_supercell) )
    species_supercell = 0
    species_multiplicity_supercell = 0
    do i = 1, n_sites_supercell
      do j = 1, n_species_soap
        if( xyz_species_supercell(i) == species_types_soap(j) )then
          species_multiplicity_supercell(i) = species_multiplicity_supercell(i) + 1
          species_supercell(species_multiplicity_supercell(i), i) = j
        end if
      end do
    end do

  end subroutine
!**************************************************************************



!**************************************************************************
!
! assign_species_multiplicity for one batch of an all_atoms run, given what
! get_species_supercell returned for the whole structure.
!
  subroutine assign_species_multiplicity_batch(max_species_multiplicity, species_types_soap, xyz_species, &
                                               n_species_soap, n_neigh, n_atom_pairs, neighbors_list, &
                                               species_supercell, species_multiplicity_supercell, &
                                               mask_species, species, species_multiplicity)

    implicit none

    integer, intent(in) :: max_species_multiplicity
    integer, intent(in) :: n_species_soap
    integer, intent(in) :: n_neigh(:)
    integer, intent(in) :: n_atom_pairs
    integer, intent(in) :: neighbors_list(:)
    character*8, intent(in) :: species_types_soap(:)
    character*8, intent(in) :: xyz_species(:)
    integer, intent(in) :: species_supercell(:,:)
    integer, intent(in) :: species_multiplicity_supercell(:)
    logical, allocatable, intent(out) :: mask_species(:,:)
    integer, allocatable, intent(out) :: species(:,:)
    integer, allocatable, intent(out) :: species_multiplicity(:)

    integer :: n_sites
    integer :: i
    integer :: j
    integer :: k
    integer :: i2
    integer :: k2

    n_sites = size(xyz_species)
    allocate( species(1:max_species_multiplicity, 1:n_sites) )
    allocate( species_multiplicity(1:n_sites) )
    species = 0
    species_multiplicity = 0
    do i = 1, n_sites
      do j = 1, n_species_soap
        if( xyz_species(i) == species_types_soap(j) )then
          species_multiplicity(i) = species_multiplicity(i) + 1
          species(species_multiplicity(i), i) = j
        end if
      end do
    end do

    allocate( mask_species(1:n_atom_pairs, 1:n_species_soap) )
    mask_species = .false.
    k2 = 0
    do i = 1, n_sites
      do k = 1, n_neigh(i)
        k2 = k2 + 1
        j = neighbors_list(k2)
        do i2 = 1, species_multiplicity_supercell(i)
          if( species_supercell(i2, j) > 0 )then
            mask_species(k2, species_supercell(i2, j)) = .true.
          end if
        end do
      end do
    end do

  end subroutine
!**************************************************************************


end module soap_turbo_desc
