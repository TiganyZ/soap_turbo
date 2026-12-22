! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! HND X
! HND X   soap_turbo
! HND X
! HND X   soap_turbo is copyright (c) 2019-2023, Miguel A. Caro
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

module soap_turbo_angular

! Kind parameters, declared locally on purpose: soap_turbo is a submodule with
! its own upstream and must not depend on the parent tree's kinds module.
  use, intrinsic :: iso_fortran_env, only: real32, real64, int32, int64



! private so a module that uses another does not inherit a second copy
  integer, parameter, private :: sp  = real32
  integer, parameter, private :: dp  = real64
  integer, parameter, private :: i32 = int32
  integer, parameter, private :: i64 = int64
  private :: real32, real64, int32, int64

! ---------------------------------------------------------------------------
! Coefficients of the Plm recursions. They are functions of (l,m) alone, and
! the original recomputed them -- including one division per element -- for
! every neighbour pair. Built once per lmax and reused.
! ---------------------------------------------------------------------------
  real(dp), allocatable, save, private :: plm_a(:), plm_b(:)      ! Plm recursion on l
  real(dp), allocatable, save, private :: der_a(:), div_a(:)      ! the two derivative recursions
  integer, save, private :: plm_lmax = -1, der_lmax = -1

  contains

!**************************************************************************
! Fills the (l,m)-only coefficients of the Plm recursion in get_plm_array,
! for every lmax up to the one asked for.
  subroutine build_plm_tables(lmax)
    implicit none
    integer, intent(in) :: lmax
    integer :: l, m, k, kmx
    if( lmax <= plm_lmax ) return
    kmx = 1 + lmax*(lmax+1)/2 + lmax
    if( allocated(plm_a) ) deallocate(plm_a, plm_b)
    allocate( plm_a(1:kmx), plm_b(1:kmx) )
    plm_a = 0.d0
    plm_b = 0.d0
    do l = 3, lmax
      do m = 0, l-2
        k = 1 + l*(l+1)/2 + m
        plm_a(k) = dfloat(2*l-1) / dfloat(l-m)
        plm_b(k) = dfloat(l-1+m) / dfloat(l-m)
      end do
    end do
    plm_lmax = lmax
  return
  end subroutine
!**************************************************************************

!**************************************************************************
! Fills the (l,m)-only coefficients of the two derivative recursions in
! get_plm_array_der.
  subroutine build_plm_der_tables(lmax)
    implicit none
    integer, intent(in) :: lmax
    integer :: l, m, k, kmx
    if( lmax <= der_lmax ) return
    kmx = 1 + lmax*(lmax+1)/2 + lmax
    if( allocated(der_a) ) deallocate(der_a, div_a)
    allocate( der_a(1:kmx), div_a(1:kmx) )
    der_a = 0.d0
    div_a = 0.d0
    do l = 0, lmax
      do m = 1, l
        k = 1 + l*(l+1)/2 + m
        der_a(k) = 0.5d0 * dfloat(l+m) * dfloat(l-m+1)
        div_a(k) = 0.5d0 * dfloat(l-m+1) * dfloat(l-m+2)
      end do
    end do
    der_lmax = lmax
  return
  end subroutine
!**************************************************************************

!**************************************************************************
! Returns an array with the Associated Legendre polynomials Plm(x), where
! Pll(x) is the highest order in the series, together with, all the lower
! order ones. l is > 0, m can take values from 0 to l and x is within the
! [-1, 1] domain plm_array is a 1D array with modified index lm -> k, where
! k = 1 + l*(l+1)/2 + m
  subroutine get_plm_array(plm_array, lmax, x)

    implicit none
    integer :: l, m, lmax, k
    real(dp) :: plm_array(:), x, sq, x2
    if(lmax < 0 .or. dabs(x) > 1.d0)then
        write(*,*) "Bad arguments for associated Legendre polynomial"
    end if
    call build_plm_tables(lmax)
    x2 = x*x
    sq = dsqrt(1.d0 - x2)
!   We need these 6 polynomials to initialize the recursion series
!   P_00(x), k = 1
    plm_array(1) = 1.d0
    if( lmax > 0 )then
!     P_10(x), k = 2
      plm_array(2) = x
!     P_11(x), k = 3
      plm_array(3) = - sq
      if( lmax > 1 )then
!       P_20(x), k = 4
        plm_array(4) = 1.5d0*x2 - 0.5d0
!       P_21(x), k = 5
        plm_array(5) = -3.d0 * x * sq
!       P_22(x), k = 6
        plm_array(6) = 3.d0 - 3.d0*x2
      else
        return
      end if
    else
      return
    end if
    if( lmax == 2 )then
      return
    else
      do l = 3, lmax
!       First we need to obtain Pl0, Pl1, up to m=l-2 with the recursion formula on l:
!       Plm(x) = ( (2l-1)*x*Pl-1m(x) - (l-1+m)*Pl-2m(x) ) / (l-m)
        do m = 0, l-2
          k = 1 + l*(l+1)/2 + m
          plm_array(k) = plm_a(k)*x*plm_array(k-l) - plm_b(k)*plm_array(k-2*l+1)
        end do
!       Now we get Pll-1 and Pll with the recursion formulas
!       Pll-1(x) = x*(2l-1)*Pl-1l-1(x)
!       Pll(x) = -(2l-1)*sqrt(1-x^2)*Pl-1l-1(x)
        k = k + 1
        plm_array(k) = x * dfloat(2*l-1) * plm_array(k-l)
        k = k + 1
        plm_array(k) = - dfloat(2*l-1) * sq * plm_array(k-l-1)
      end do
    end if
  return
  end subroutine
!**************************************************************************






!**************************************************************************
! This subroutine computes arrays of associated Legendre polynomials of the
! first kind which have been suitably modified to avoid the singularity at
! the poles (theta = 0, pi). For the derivative wrt the azimuthal angle phi
! we return -m * Plm(cos(t)) / sin(t). For m = 0, the coefficients are
! zero.
! For the derivative wrt the azimuthal angle theta, we return:
! sin(t) * d(Plm(cos(t)))/d(cos(t)).
! These tricks remove all the singularities in the gradient in spherical
! coordinates except for that at r = 0.
!
! The subroutine takes as input the Plm, which have been computed up to
! lmax+1, since that is needed in one of the recursions 
  subroutine get_plm_array_der(plm_array, lmax, x, plm_array_div_sin, plm_array_der_mul_sin)

    implicit none
    integer :: l, m, lmax, k, k_lp1_mp1, k_lp1_mm1, k_l_mp1, k_l_mm1, k_temp
    real(dp), intent(in) :: plm_array(:), x
    real(dp), intent(out) :: plm_array_div_sin(:), plm_array_der_mul_sin(:)
    real(dp) :: part1, part2

    if(lmax < 0 .or. dabs(x) > 1.d0)then
        write(*,*) "Bad arguments for associated Legendre polynomial"
    end if
    call build_plm_der_tables(lmax)

!   This is for
!   sin(t) * d(Plm(cos(t)))/d(cos(t)) = 1/2 * [ (l+m)*(l-m+1)*P_l^{m-1}(cost(t))
!                                               - P_l^{m+1}(cost(t)) ]
!   every k in 1..kmax is assigned below, so no pre-zeroing is needed here
    do l = 0, lmax
      do m = 0, l
        k = 1 + l*(l+1)/2 + m
        k_l_mp1 = k + 1
        k_l_mm1 = k - 1
!       If m = 0 then we are asking for P_l^{-1}, which is not defined. We need
!       to rewrite in terms of P_l^1:
        if( m == 0 )then
!         P_0^1 = 0
          if( l == 0 )then
            part1 = 0.d0
!         P_l^{-1} = - (l-1)!/(l+1)! * P_l^1
          else
            k_temp = 1 + l*(l+1)/2 + 1
            part1 = -0.5d0 * plm_array(k_temp)
          end if
        else
          part1 = der_a(k) * plm_array(k_l_mm1)
        end if
        if( m == l )then
          part2 = 0.d0
        else
          part2 = -0.5d0 * plm_array(k_l_mp1)
        end if
        plm_array_der_mul_sin(k) = part1 + part2
      end do
    end do

!   This is for
!   -m * Plm(cos(t))/sin(t) = 1/2 * [ (l-m+1)*(l-m+2)*P_{l+1}^{m-1}(cost(t))
!                                      - P_{l+1}^{m+1}(cost(t)) ]
!   the m = 0 entries are the only ones the loop below does not reach
    do l = 0, lmax
      plm_array_div_sin(1 + l*(l+1)/2) = 0.d0
    end do
    do l = 0, lmax
!     Note m starts at 1 here
      do m = 1, l
        k = 1 + l*(l+1)/2 + m
        k_lp1_mp1 = 1 + (l+1)*(l+2)/2 + m + 1
        k_lp1_mm1 = 1 + (l+1)*(l+2)/2 + m - 1
!       If m = 0 then we are asking for P_{l+1}^{-1}, which is not defined. We would need
!       to rewrite in terms of P_{l+1}^1, except that for m = 0 these coefficients are
!       zero anyway.
        part1 = div_a(k) * plm_array(k_lp1_mm1)
        part2 = 0.5d0 * plm_array(k_lp1_mp1)
        plm_array_div_sin(k) = part1 + part2
      end do
    end do
  return
  end subroutine
!**************************************************************************






!**************************************************************************
! get_plm_array(plm, lmax+1, x) and get_plm_array_der(plm, lmax, x, div_sin,
! der_mul_sin) in one, with the same element expressions. The tables pa, pb
! (lmax+1) and da, dva (lmax) are built by the caller, outside the parallel region.
  subroutine plm_with_der(lmax, kmax1, kmax, x, pa, pb, da, dva, plm, div_sin, der_mul_sin)

    implicit none
    integer, intent(in) :: lmax, kmax1, kmax
    real(dp), intent(in) :: x, pa(kmax1), pb(kmax1), da(kmax), dva(kmax)
    real(dp), intent(out) :: plm(kmax1), div_sin(kmax), der_mul_sin(kmax)
    real(dp) :: sq, x2
    integer :: l, m, k0, k1

    x2 = x*x
    sq = dsqrt(1.d0 - x2)
!   Plm up to lmax+1, seeds as in get_plm_array
    plm(1) = 1.d0
    plm(2) = x
    plm(3) = - sq
    if( lmax > 0 )then
      plm(4) = 1.5d0*x2 - 0.5d0
      plm(5) = -3.d0 * x * sq
      plm(6) = 3.d0 - 3.d0*x2
    end if
    do l = 3, lmax+1
      k0 = 1 + l*(l+1)/2
!$omp simd
      do m = 0, l-2
        plm(k0+m) = pa(k0+m)*x*plm(k0+m-l) - pb(k0+m)*plm(k0+m-2*l+1)
      end do
      plm(k0+l-1) = x * dfloat(2*l-1) * plm(k0-1)
      plm(k0+l) = - dfloat(2*l-1) * sq * plm(k0-1)
    end do

!   sin(t) * d(Plm(cos(t)))/d(cos(t)), see get_plm_array_der
    der_mul_sin(1) = 0.d0
    do l = 1, lmax
      k0 = 1 + l*(l+1)/2
      der_mul_sin(k0) = -0.5d0 * plm(k0+1) + (-0.5d0 * plm(k0+1))
!$omp simd
      do m = 1, l-1
        der_mul_sin(k0+m) = da(k0+m) * plm(k0+m-1) + (-0.5d0 * plm(k0+m+1))
      end do
      der_mul_sin(k0+l) = da(k0+l) * plm(k0+l-1)
    end do

!   -m * Plm(cos(t))/sin(t), see get_plm_array_der
    do l = 0, lmax
      k0 = 1 + l*(l+1)/2
      k1 = 1 + (l+1)*(l+2)/2
      div_sin(k0) = 0.d0
!$omp simd
      do m = 1, l
        div_sin(k0+m) = dva(k0+m) * plm(k1+m-1) + 0.5d0 * plm(k1+m+1)
      end do
    end do
  return
  end subroutine
!**************************************************************************



!**************************************************************************
! The Plm part of plm_with_der, to lmax only, the same values.
  subroutine plm_no_der(lmax, kmax, x, pa, pb, plm)

    implicit none
    integer, intent(in) :: lmax, kmax
    real(dp), intent(in) :: x, pa(kmax), pb(kmax)
    real(dp), intent(out) :: plm(kmax)
    real(dp) :: sq, x2
    integer :: l, m, k0

    x2 = x*x
    sq = dsqrt(1.d0 - x2)
    plm(1) = 1.d0
    if( lmax > 0 )then
      plm(2) = x
      plm(3) = - sq
    end if
    if( lmax > 1 )then
      plm(4) = 1.5d0*x2 - 0.5d0
      plm(5) = -3.d0 * x * sq
      plm(6) = 3.d0 - 3.d0*x2
    end if
    do l = 3, lmax
      k0 = 1 + l*(l+1)/2
!$omp simd
      do m = 0, l-2
        plm(k0+m) = pa(k0+m)*x*plm(k0+m-l) - pb(k0+m)*plm(k0+m-2*l+1)
      end do
      plm(k0+l-1) = x * dfloat(2*l-1) * plm(k0-1)
      plm(k0+l) = - dfloat(2*l-1) * sq * plm(k0-1)
    end do
  return
  end subroutine
!**************************************************************************






!**************************************************************************
!
! This subroutine returns the complex conjugate of all the e^{imphi}.
! It also calls the ilexp function and multiplies its result times the
! complex exponential, returning the final prefactors which depend on l
! and m. It also lets you retrieve the product of the complex exponential
! times the radial derivative of the ilexp function.
!
! eimphi_azi_der is retained only for callers that still ask for it; the
! azimuthal derivative is i*eimphi, so get_angular_expansion_coefficients folds
! it into its own loop and does not pass this argument.
  subroutine get_eimphi_conjg(eimphi, prefl, prefm, fact_array, lmax, phi, rj, atom_sigma, &
                              scaling, do_derivatives, prefl_rad_der, eimphi_rad_der, eimphi_azi_der, &
                              factors_only, cosphi, sinphi )
    implicit none
    logical, intent(in), optional :: factors_only
!   cos(phi) and sin(phi), when the caller already has them; phi is then not read
    real(dp), intent(in), optional :: cosphi, sinphi
    real(dp), intent(in) :: rj, atom_sigma, scaling
    complex(dp) :: eimphi(:), eimphi_rad_der(:)
    complex(dp), optional :: eimphi_azi_der(:)
    real(dp) :: phi, rjbysigma, pref, cosm2, sinm2, cosm1, sinm1, cos0, sin0, cosphi2
    integer :: lmax, l, m, k
    real(dp) :: prefl(0:), fact_array(:), prefl_rad_der(0:), pref_rad_der
    complex(dp) :: prefm(0:)
    logical, intent(in) :: do_derivatives

    rjbysigma = rj/atom_sigma

!   This is fast
    call get_ilexp(prefl, fact_array, lmax, rjbysigma)
!   Complex exponential using Euler's formula and Chebyshev recursion
    if( present(cosphi) .and. present(sinphi) )then
      cosm2 = cosphi
      sinm2 = -sinphi
    else
      cosm2 = dcos(phi)
      sinm2 = -dsin(phi)
    end if
    cosphi2 = 2.d0 * cosm2
    cosm1 = 1.d0
    sinm1 = 0.d0
    prefm(0) = (1.d0, 0.d0)
    do l = 1, lmax
      cos0 = cosphi2 * cosm1 - cosm2
      sin0 = cosphi2 * sinm1 - sinm2
      cosm2 = cosm1
      sinm2 = sinm1
      cosm1 = cos0
      sinm1 = sin0
      prefm(l) = cos0*(1.d0, 0.d0) - sin0*(0.d0, 1.d0)
    end do
    if( present(factors_only) )then
      if( factors_only )then
        if( do_derivatives ) call get_ilexp_der(prefl, lmax, rj, atom_sigma, scaling, prefl_rad_der)
        return
      end if
    end if
    k = 1
    do l = 0, lmax
      pref = prefl(l)
      do m = 0, l
!       This is somewhat slow but not critical
        eimphi(k) = pref * prefm(m)
        k = k + 1
      end do
    end do
    if( do_derivatives )then
!     Get ilexp derivatives
      call get_ilexp_der(prefl, lmax, rj, atom_sigma, scaling, prefl_rad_der)
      k = 1
      do l = 0, lmax
        pref_rad_der = prefl_rad_der(l)
        do m = 0, l
!         This is somewhat slow but not critical
!         Radial derivative:
          eimphi_rad_der(k) = pref_rad_der * prefm(m)
          k = k + 1
        end do
      end do
!     Azimuthal angle derivative:
!     In the expression for the derivatives, there is a -i*m term multiplying the rest,
!     which we omit here, only retaining i, since we include -m as part of the Plm_array
      if( present(eimphi_azi_der) )then
        eimphi_azi_der = eimphi * dcmplx(0.d0, 1.d0)
      end if
    end if
    return
  end subroutine
!**************************************************************************






!**************************************************************************
!
! For a description see definition of the function ilexp in functions.f90
!
! The semifactorials (2i+1)!! that the recursion below needs are a function of
! lmax alone. get_angular_expansion_coefficients fills fact_array once per call
! with get_semifactorial_array; this routine only reads it.
  subroutine get_semifactorial_array(fact_array, lmax)
    implicit none
    real(dp) :: fact_array(:), fact
    integer :: i, lmax
    if( lmax > 0 )then
      fact = 1.d0
      do i = 1, lmax
        fact = fact * (2.d0*dfloat(i) + 1.d0)
        fact_array(i) = fact
      end do
    end if
  return
  end subroutine
!**************************************************************************



  subroutine get_ilexp(ilexp_array, fact_array, lmax, x)
    implicit none

    real(dp) :: ilexp_array(0:), x, x2, x4, fl, flm1, flm2, xcut = 1.d-7
    real(dp) :: inv_x2, x2pow, ratio
    integer :: l, lmax
    real(dp) :: fact_array(:)

    if( lmax < 0 )then
      write(*,*) "Bad argument (l<0) for function ilexp_double!"
      return
    end if
    x2 = x*x
    x4 = x2*x2
    if( x2 > 0.d0 )then
      inv_x2 = 1.d0/x2
    else
      inv_x2 = 0.d0
    end if
    x2pow = x2*x2                     ! x2**l, carried up with l

!   Full calculation. This is numerically unstable for small x, that's why
!   we have cases below

    if( x > 0.0d0 ) then
       flm2 = dabs( (1.d0 - dexp(-2.d0 * x2)) / 2.d0 / x2 )
       flm1 = dabs( (x2 - 1.d0 + dexp(-2.d0 * x2)*(x2+1.d0)) / 2.d0 / x4 )
    else
       flm2 = 1.0d0
       flm1 = 0.0d0
    endif

    do l = 0, lmax
      if( l == 0 )then
        if( x < xcut )then
          ilexp_array(0) = 1.d0 - x2
        else
          ilexp_array(0) = flm2
        end if
      else if( l == 1 )then
        if( x2/1000.d0 < xcut )then
          ilexp_array(1) = (x2 - x4)/ fact_array(1)
        else
          ilexp_array(1) = flm1
        end if
      else
!       x2pow is x2**l, carried up one power per step instead of being raised
!       from scratch, and the 1/x2 is formed once above
        ratio = x2pow / fact_array(l)
        if( ratio * dfloat(l) < xcut )then
          fl = ratio
        else
          fl = dabs( flm2 - (2.d0*dfloat(l) - 1.d0)*inv_x2 * flm1 )
        end if
        x2pow = x2pow * x2
        flm2 = flm1
        flm1 = fl
        ilexp_array(l) = fl
      end if
    end do
  return
  end subroutine
!**************************************************************************






!**************************************************************************
!
! This subroutine returns the radial derivatives of ilexp(rj/srj; l=0,lmax)
! If rj = 0. then the derivative is zero. The atom_sigma here is the angular
! scaled atom sigma and the scaling is the angular atom sigma scaling
!
  subroutine get_ilexp_der(ilexp_array, lmax, rj, atom_sigma, scaling, ilexp_array_der)
    implicit none

    real(dp), intent(in) :: ilexp_array(0:), rj, atom_sigma, scaling
    integer, intent(in) :: lmax
    real(dp), intent(inout) :: ilexp_array_der(0:)
    integer :: l
    real(dp) :: coeff1, coeff2

    coeff1 = 2.d0*rj/atom_sigma**2
    coeff2 = 1.d0 - scaling*rj/atom_sigma

    ilexp_array_der = 0.d0

!   Set derivative to zero if rj is (approximately) zero
    if( rj < 1.d-5 )then
      return
    end if

    ilexp_array_der(0) = coeff1 * (ilexp_array(1) - ilexp_array(0))
    do l = 1, lmax
      ilexp_array_der(l) = (-coeff1 - dfloat(2*l+2)/rj) * ilexp_array(l) + coeff1*ilexp_array(l-1)
    end do

    ilexp_array_der = ilexp_array_der * coeff2

  return
  end subroutine
!**************************************************************************
!
! This subroutine gets the angular expansion coefficients.
!
! Three things changed relative to the original scalar version, none of them
! to the mathematics:
!
!   * When derivatives are on, the Plm are computed once, to lmax+1, instead
!     of twice. The index k = 1 + l*(l+1)/2 + m does not depend on lmax, so
!     the first kmax entries of the lmax+1 array *are* the lmax array.
!
!   * The four output expressions are fused into one loop over k. They share
!     preflm*plm and the same eimphi, and the radial derivative is the value
!     again up to one factor, so the original's four whole-array expressions
!     (each with its own temporary) collapse to a handful of operations per k.
!     eimphi_azi_der is not needed at all: it is i*eimphi.
!
!   * Only the columns that are skipped get zeroed. The original zeroed all
!     four arrays up front and then overwrote nearly every column of them,
!     which for l_max = 8 is a wasted 460 MB of stores per 160k pairs.
!
! rad_ratio, when present, replaces exp_coeff_rad_der: rad_ratio(l+1, k) =
! prefl_rad_der(l)/prefl(l) - sig_fac, and er(k) = rad_ratio(l+1)*e(k).
!
! With rad_ratio, ea and ep are left to soap_contract away from the z axis
! (x = cos(t), rho(l) = prefl(l)/prefl(l-1)):
!   ea(l,m) = -i m e(l,m)/sin(t)
!   ep(l,m) = [(l+m) preflm(l,m)/preflm(l-1,m) rho(l) e(l-1,m) - l x e(l,m)]/sin(t)
! rad_ratio rows: 1..lmax+1 the factors above, lmax+2..2*lmax+2 rho(0..lmax),
! 2*lmax+3 a flag, 0 derived, 1 stored. ep cancels near the axis: pairs with
! x^2 > polar_x2 keep the stored columns.
!
  subroutine get_angular_expansion_coefficients(n_sites, n_neigh, thetas, phis, rjs, atom_sigma_in, &
                                                atom_sigma_scaling, rcut, lmax, &
                                                eimphi, preflm, plm_array, prefl, prefm, fact_array, &
                                                mask, n_species, eimphi_rad_der, do_derivatives, &
                                                prefl_rad_der, exp_coeff, exp_coeff_rad_der, &
                                                exp_coeff_azi_der, exp_coeff_pol_der, rad_ratio, &
                                                cos_thetas, cos_phis, sin_phis )

    implicit none
!   cos(theta), cos(phi) and sin(phi) of every pair, when the caller already
!   has them; thetas and phis are then not read
    real(dp), intent(in), optional :: cos_thetas(:), cos_phis(:), sin_phis(:)
    logical :: have_trig

    integer, intent(in) :: n_species
    integer :: lmax, kmax, n_neigh(:), n_sites, i, j, k, kk, kmax_der, i_sp
!   contiguous, so that a column passes to ang_fill_pair without a copy.
    complex(dp), intent(out), contiguous :: exp_coeff(:,:), exp_coeff_rad_der(:,:), exp_coeff_azi_der(:,:), &
                                            exp_coeff_pol_der(:,:)
    real(dp), intent(out), contiguous, optional :: rad_ratio(:,:)
    real(dp) :: thetas(:), phis(:), atom_sigma_in(:), atom_sigma, atom_sigma_scaling(:), rjs(:), x, theta, phi, rj
    real(dp), intent(in) :: rcut
    real(dp) :: amplitude, rcut2, sig_fac
!   I should probably allocate and save these variables internally to minimize the number of variables that
!   need to be passed to this subroutine
    complex(dp) :: eimphi(:), eimphi_rad_der(:)
    real(dp), contiguous :: preflm(:)
    real(dp) :: plm_array(:)
    real(dp) :: prefl(0:), fact_array(:), prefl_rad_der(0:)
    complex(dp) :: prefm(0:)
    logical, intent(in) :: mask(:,:), do_derivatives
    real(dp), allocatable :: plm_array_der(:), plm_array_div_sin(:), plm_array_der_mul_sin(:), t_wk(:,:)
    complex(dp), allocatable :: t_eimphi(:), t_prefm(:), t_eimphi_rad_der(:)
    real(dp), allocatable :: t_plm_array(:), t_prefl(:), t_prefl_rad_der(:)
    logical :: do_this, do_ratio
    integer :: n_pairs, l
!   cos^2(t) above which a pair keeps the stored derivative columns.
    real(dp), parameter :: polar_x2 = 0.9d0

    kmax = 1 + lmax*(lmax+1)/2 + lmax
    rcut2 = rcut*rcut

!   The semifactorials the ilexp recursion needs are a function of lmax alone.
!   The original rebuilt them inside get_ilexp, once per neighbour pair.
    call get_semifactorial_array(fact_array, lmax)

!   Pairs are independent. The Plm tables are module state built lazily, so
!   they are built here, before the threads, and only read inside. Each thread
!   gets its own copy of every scratch array the caller passed in.
    call build_plm_tables(lmax+1)
    call build_plm_der_tables(lmax)
    kmax_der = 1 + (lmax+1)*(lmax+2)/2 + lmax+1
    n_pairs = sum(n_neigh(1:n_sites))
    do_ratio = present(rad_ratio) .and. do_derivatives
    have_trig = present(cos_thetas) .and. present(cos_phis) .and. present(sin_phis)

!$omp parallel default(none) &
!$omp shared(have_trig, cos_thetas, cos_phis, sin_phis, n_pairs, rjs, rcut, n_species, mask, kmax, kmax_der, &
!$omp        lmax, do_derivatives, phis, thetas, &
!$omp        atom_sigma_in, atom_sigma_scaling, rcut2, fact_array, preflm, exp_coeff, &
!$omp        exp_coeff_rad_der, exp_coeff_azi_der, exp_coeff_pol_der, eimphi, prefl, prefm, &
!$omp        plm_array, eimphi_rad_der, prefl_rad_der, plm_a, plm_b, der_a, div_a, do_ratio, rad_ratio) &
!$omp private(k, kk, l, i_sp, rj, do_this, phi, theta, x, atom_sigma, amplitude, sig_fac, &
!$omp         plm_array_der, plm_array_div_sin, plm_array_der_mul_sin, t_wk, t_eimphi, t_prefm, &
!$omp         t_eimphi_rad_der, t_plm_array, t_prefl, t_prefl_rad_der)
    allocate( t_eimphi(1:size(eimphi)), t_prefm(0:size(prefm)-1), t_plm_array(1:size(plm_array)) )
    allocate( t_prefl(0:size(prefl)-1) )
    if( do_derivatives )then
      allocate( plm_array_der(1:kmax_der) )
      allocate( plm_array_div_sin(1:kmax) )
      allocate( plm_array_der_mul_sin(1:kmax) )
      allocate( t_wk(1:kmax, 1:8) )
      allocate( t_eimphi_rad_der(1:size(eimphi_rad_der)), t_prefl_rad_der(0:size(prefl_rad_der)-1) )
    else
      allocate( t_eimphi_rad_der(1:1), t_prefl_rad_der(0:0) )
    end if

!$omp do schedule(dynamic, 64)
    do k = 1, n_pairs
        rj = rjs(k)
        do_this = .false.
        if( rj < rcut )then
          do i_sp = 1, n_species
            if( mask(k, i_sp) )then
              do_this = .true.
              exit
            end if
          end do
        end if
        if( .not. do_this )then
!         Nothing is written for this pair, so this is the only column that
!         has to be cleared
          do kk = 1, kmax
            exp_coeff(kk, k) = (0.d0, 0.d0)
          end do
          if( do_derivatives )then
            do kk = 1, kmax
              exp_coeff_azi_der(kk, k) = (0.d0, 0.d0)
              exp_coeff_pol_der(kk, k) = (0.d0, 0.d0)
            end do
            if( do_ratio )then
              do l = 0, lmax
                rad_ratio(l+1, k) = 0.d0
                rad_ratio(lmax+2+l, k) = 0.d0
              end do
!             the three columns are zeroed above, so read them as stored
              rad_ratio(2*lmax+3, k) = 1.d0
            else
              do kk = 1, kmax
                exp_coeff_rad_der(kk, k) = (0.d0, 0.d0)
              end do
            end if
          end if
          cycle
        end if

        atom_sigma = atom_sigma_in(i_sp) + atom_sigma_scaling(i_sp)*rj
        amplitude = rcut2 / atom_sigma**2
        if( have_trig )then
          x = cos_thetas(k)
          phi = 0.d0
          call get_eimphi_conjg( t_eimphi, t_prefl, t_prefm, fact_array, lmax, phi, rj, atom_sigma, &
                                 atom_sigma_scaling(i_sp), do_derivatives, t_prefl_rad_der, t_eimphi_rad_der, &
                                 factors_only = do_derivatives, cosphi = cos_phis(k), sinphi = sin_phis(k) )
        else
          phi = phis(k)
          theta = thetas(k)
          x = dcos(theta)
          call get_eimphi_conjg( t_eimphi, t_prefl, t_prefm, fact_array, lmax, phi, rj, atom_sigma, &
                                 atom_sigma_scaling(i_sp), do_derivatives, t_prefl_rad_der, t_eimphi_rad_der, &
                                 factors_only = do_derivatives )
        end if

        if( do_ratio .and. x*x <= polar_x2 )then
!         ea and ep are left to soap_contract; e as below, the same bits.
          if( dabs(x) > 1.d0 ) write(*,*) "Bad arguments for associated Legendre polynomial"
          call plm_no_der(lmax, kmax, x, plm_a, plm_b, plm_array_der)
          sig_fac = 2.d0 * atom_sigma_scaling(i_sp) / atom_sigma
          do l = 0, lmax
            if( t_prefl(l) /= 0.d0 )then
              rad_ratio(l+1, k) = t_prefl_rad_der(l) / t_prefl(l) - sig_fac
            else
              rad_ratio(l+1, k) = -sig_fac
            end if
          end do
!         rho(0) multiplies a zero; where prefl(l-1) underflows so does
!         e(l-1,m), and rho(l) = 0 gives the same product.
          rad_ratio(lmax+2, k) = 0.d0
          do l = 1, lmax
            if( t_prefl(l-1) /= 0.d0 )then
              rad_ratio(lmax+2+l, k) = t_prefl(l) / t_prefl(l-1)
            else
              rad_ratio(lmax+2+l, k) = 0.d0
            end if
          end do
          rad_ratio(2*lmax+3, k) = 0.d0
          call ang_fill_pair_e(kmax, lmax, amplitude, preflm(1:kmax), plm_array_der(1:kmax), &
                               t_prefl, t_prefm, exp_coeff(:, k), t_wk(:, 1), t_wk(:, 2))
        else if( do_derivatives )then
!         Plm up to lmax+1; its first kmax entries are the lmax array, which is
!         why plm_array itself is not filled again here
          if( dabs(x) > 1.d0 ) write(*,*) "Bad arguments for associated Legendre polynomial"
          call plm_with_der(lmax, kmax_der, kmax, x, plm_a, plm_b, der_a, div_a, plm_array_der, &
                            plm_array_div_sin, plm_array_der_mul_sin)
          sig_fac = 2.d0 * atom_sigma_scaling(i_sp) / atom_sigma
          if( do_ratio )then
!           er(k) = v*(pld(l) - sig_fac*pl(l))*pm(m) = (pld(l)/pl(l) - sig_fac)*e(k).
!           pl(l) = 0 makes e(k) and pld(l) zero (get_ilexp_der below rj 1e-5):
!           the first term is then 0.
            do l = 0, lmax
              if( t_prefl(l) /= 0.d0 )then
                rad_ratio(l+1, k) = t_prefl_rad_der(l) / t_prefl(l) - sig_fac
              else
                rad_ratio(l+1, k) = -sig_fac
              end if
              rad_ratio(lmax+2+l, k) = 0.d0
            end do
            rad_ratio(2*lmax+3, k) = 1.d0
            call ang_fill_pair_noer(kmax, lmax, amplitude, preflm(1:kmax), plm_array_der(1:kmax), &
                                    plm_array_div_sin, plm_array_der_mul_sin, t_prefl, t_prefm, &
                                    exp_coeff(:, k), exp_coeff_azi_der(:, k), exp_coeff_pol_der(:, k), &
                                    t_wk(:, 1), t_wk(:, 2))
          else
            call ang_fill_pair(kmax, lmax, amplitude, sig_fac, preflm(1:kmax), plm_array_der(1:kmax), &
                               plm_array_div_sin, plm_array_der_mul_sin, t_prefl, t_prefl_rad_der, t_prefm, &
                               exp_coeff(:, k), exp_coeff_rad_der(:, k), exp_coeff_azi_der(:, k), &
                               exp_coeff_pol_der(:, k), t_wk(:, 1), t_wk(:, 2), t_wk(:, 3), t_wk(:, 4), &
                               t_wk(:, 5), t_wk(:, 6), t_wk(:, 7), t_wk(:, 8))
          end if
        else
          call get_plm_array(t_plm_array, lmax, x)
          do kk = 1, kmax
            exp_coeff(kk, k) = amplitude * preflm(kk) * t_plm_array(kk) * t_eimphi(kk)
          end do
        end if
    end do
!$omp end do

    if( do_derivatives )then
      deallocate( plm_array_der, plm_array_div_sin, plm_array_der_mul_sin, t_wk )
    end if
    deallocate( t_eimphi, t_prefm, t_plm_array, t_prefl, t_eimphi_rad_der, t_prefl_rad_der )
!$omp end parallel

  return
  end subroutine get_angular_expansion_coefficients
!**************************************************************************



!**************************************************************************
!
! One pair's four outputs, k = 1 + l*(l+1)/2 + m, te = prefl(l)*prefm(m),
! ted = prefl_rad_der(l)*prefm(m), u = amplitude*preflm(k), v = u*plm(k):
!   e = v*te,  er = v*ted - sig_fac*e,  ea = i*(u*pdiv)*te,  ep = (u*pmul)*te.
! Real arithmetic: gfortran forms real*complex as a full complex product. er's
! two products are subtracted in a loop of their own so they are not one FMA.
! tr to a2i are the caller's per-thread scratch.
!
  subroutine ang_fill_pair(kmax, lmax, amplitude, sig_fac, preflm, plm, pdiv, pmul, pl, pld, pm, &
                           e, er, ea, ep, tr, ti, tdr, tdi, a1r, a1i, a2r, a2i)

    implicit none

    integer, intent(in) :: kmax, lmax
    real(dp), intent(in) :: amplitude, sig_fac, preflm(kmax), plm(kmax), pdiv(kmax), pmul(kmax)
    real(dp), intent(in) :: pl(0:lmax), pld(0:lmax)
    complex(dp), intent(in) :: pm(0:lmax)
    complex(dp), intent(out) :: e(kmax), er(kmax), ea(kmax), ep(kmax)
    real(dp), intent(out) :: tr(kmax), ti(kmax), tdr(kmax), tdi(kmax), a1r(kmax), a1i(kmax), a2r(kmax), a2i(kmax)
    real(dp) :: u, v, w, ecr, eci
    integer :: l, m, k

    k = 0
    do l = 0, lmax
      do m = 0, l
        k = k + 1
        tr(k)  = pl(l)  * dble(pm(m))
        ti(k)  = pl(l)  * aimag(pm(m))
        tdr(k) = pld(l) * dble(pm(m))
        tdi(k) = pld(l) * aimag(pm(m))
      end do
    end do

    do k = 1, kmax
      u = amplitude * preflm(k)
      v = u * plm(k)
      ecr = v * tr(k)
      eci = v * ti(k)
      e(k) = cmplx(ecr, eci, dp)
      a1r(k) = v * tdr(k)
      a1i(k) = v * tdi(k)
      a2r(k) = sig_fac * ecr
      a2i(k) = sig_fac * eci
!     multiplying by i is a swap and a sign
      w = u * pdiv(k)
      ea(k) = cmplx(-(w * ti(k)), w * tr(k), dp)
      w = u * pmul(k)
      ep(k) = cmplx(w * tr(k), w * ti(k), dp)
    end do
    do k = 1, kmax
      er(k) = cmplx(a1r(k) - a2r(k), a1i(k) - a2i(k), dp)
    end do

  end subroutine ang_fill_pair
!**************************************************************************



!**************************************************************************
!
! ang_fill_pair without er, for rad_ratio callers: e, ea and ep the same bits.
!
  subroutine ang_fill_pair_noer(kmax, lmax, amplitude, preflm, plm, pdiv, pmul, pl, pm, &
                                e, ea, ep, tr, ti)

    implicit none

    integer, intent(in) :: kmax, lmax
    real(dp), intent(in) :: amplitude, preflm(kmax), plm(kmax), pdiv(kmax), pmul(kmax)
    real(dp), intent(in) :: pl(0:lmax)
    complex(dp), intent(in) :: pm(0:lmax)
    complex(dp), intent(out) :: e(kmax), ea(kmax), ep(kmax)
    real(dp), intent(out) :: tr(kmax), ti(kmax)
    real(dp) :: u, v, w
    integer :: l, m, k

    k = 0
    do l = 0, lmax
      do m = 0, l
        k = k + 1
        tr(k)  = pl(l)  * dble(pm(m))
        ti(k)  = pl(l)  * aimag(pm(m))
      end do
    end do

    do k = 1, kmax
      u = amplitude * preflm(k)
      v = u * plm(k)
      e(k) = cmplx(v * tr(k), v * ti(k), dp)
!     multiplying by i is a swap and a sign
      w = u * pdiv(k)
      ea(k) = cmplx(-(w * ti(k)), w * tr(k), dp)
      w = u * pmul(k)
      ep(k) = cmplx(w * tr(k), w * ti(k), dp)
    end do

  end subroutine ang_fill_pair_noer
!**************************************************************************



!**************************************************************************
!
! The e part of ang_fill_pair_noer alone, the same bits.
!
  subroutine ang_fill_pair_e(kmax, lmax, amplitude, preflm, plm, pl, pm, e, tr, ti)

    implicit none

    integer, intent(in) :: kmax, lmax
    real(dp), intent(in) :: amplitude, preflm(kmax), plm(kmax)
    real(dp), intent(in) :: pl(0:lmax)
    complex(dp), intent(in) :: pm(0:lmax)
    complex(dp), intent(out) :: e(kmax)
    real(dp), intent(out) :: tr(kmax), ti(kmax)
    real(dp) :: u, v
    integer :: l, m, k

    k = 0
    do l = 0, lmax
      do m = 0, l
        k = k + 1
        tr(k)  = pl(l)  * dble(pm(m))
        ti(k)  = pl(l)  * aimag(pm(m))
      end do
    end do

    do k = 1, kmax
      u = amplitude * preflm(k)
      v = u * plm(k)
      e(k) = cmplx(v * tr(k), v * ti(k), dp)
    end do

  end subroutine ang_fill_pair_e
!**************************************************************************




end module soap_turbo_angular
