!> @file complexify.f90
!> @brief Legacy scalar overloads for complex-step differentiation.
!> @details Provides branch-local scalar operators used to carry derivative
!> perturbations through selected nonanalytic real operations. Retains the
!> original complexify provenance and existing arithmetic conventions.

!******************************************************************************
!       Written for 'complexify.py 1.3'
!       J.R.R.A.Martins 1999
!       21-Apr-00  Fixed tan, sinh, cosh
!                  sign now returns complex
!                  added log10 and nint
!                  changed ==, /= and >= -- see comments below
!       20-May-00  added cosd, sind, and epsilon
!       11-Jul-00  took away cosd, sind (they are reserved, but not
!                  intrinsic functions in F90)
!       21-Jul-00  converted all trig functions to the value/derivative
!                  formulas -- not general complex number formulas
!       15-Aug-00  Fixed bug in atan2 formula and added the rest of the
!                  _ci and _ic cominations to the relational operators.
!                  P. Sturdza
!
!******************************************************************************
!
! Historical implementation assumed a double-precision compiler default.
! This version declares floating-point values with the configured kind wp.
!

!TODO:
!     more typ combinations: cc, cr, rc, ic ?
!     check all fcns
!
!> \brief Complex-step-compatible scalar operators.
!>
!> @details Real parts carry physical values and imaginary parts carry derivative perturbations. Overloaded
!> ordering ignores imaginary parts; these helpers are not general-purpose complex analysis.
!> Smooth special functions propagate first-order perturbations, while branch
!> selectors retain the selected operand or discard its imaginary part by design.
!> No unique derivative is implied at a discontinuity or branch tie.

module complexify

    USE parameters_2d, ONLY : wp

    implicit none

! ABS
    interface abs
        module procedure abs_c
    end interface

! COSD
!  interface cosd
!     module procedure cosd_c
!  end interface

! ACOS
    interface acos
        module procedure acos_c
    end interface

! SIND
!  interface sind
!     module procedure sind_c
!  end interface

! ASIN
    interface asin
        module procedure asin_c
    end interface

! ATAN
    interface atan
        module procedure atan_c
    end interface

! ATAN2
    interface atan2
        module procedure atan2_cc
    end interface

! COSH
    interface cosh
        module procedure cosh_c
    end interface

! MAX (limited to 2-4 complex args, 2 mixed args)
    interface max
        module procedure max_cc
        module procedure max_cr
        module procedure max_rc
        module procedure max_ccc     ! added because of DFLUX.f
        module procedure max_cccc     ! added because of DFLUX.f
    end interface

! MIN (limited to 2-4 complex args, 2 mixed args)
    interface min
        module procedure min_cc
        module procedure min_cr
        module procedure min_rc
        module procedure min_ccc
        module procedure min_cccc
    end interface

! SIGN
    interface sign
        module procedure sign_cc
        module procedure sign_cr
        module procedure sign_rc
    end interface

! DIM
    interface dim
        module procedure dim_cc
        module procedure dim_cr
        module procedure dim_rc
    end interface

! SINH
    interface sinh
        module procedure sinh_c
    end interface

! TAN
    interface tan
        module procedure tan_c
    end interface

! TANH
    interface tanh
        module procedure tanh_c
    end interface

! LOG10
    interface log10
        module procedure log10_c
    end interface

! NINT
    interface nint
        module procedure nint_c
    end interface

! EPSILON
    interface epsilon
        module procedure epsilon_c
    end interface

! <
    interface operator (<)
        module procedure lt_cc
        module procedure lt_cr
        module procedure lt_rc
        module procedure lt_ci
        module procedure lt_ic
    end interface

! <=
    interface operator (<=)
        module procedure le_cc
        module procedure le_cr
        module procedure le_rc
        module procedure le_ci
        module procedure le_ic
    end interface

! >
    interface operator (>)
        module procedure gt_cc
        module procedure gt_cr
        module procedure gt_rc
        module procedure gt_ci
        module procedure gt_ic
    end interface

!! MIPSpro Compilers: Version 7.30 won't take .ge. and .eq..
!! But pgf90 on Linux doesn't complain, go figure.
!! It looks like a strict interpretation of FORTRAN should
!! not allow overloading of .eq. and .ne. since they already
!! have a definition for type complex, so define new operators
!! called .ceq., .cne. and, for MIPS, .cge.
!!
!! comment out (and uncomment) the appropriate versions for
!! your compiler
!!
! >=
    interface operator (>=)
        module procedure ge_cc
        module procedure ge_cr
        module procedure ge_rc
        module procedure ge_ci
        module procedure ge_ic
    end interface
! interface operator (.cge.)
!    module procedure ge_cc
!    module procedure ge_rr
!    module procedure ge_ii
!    module procedure ge_aa
!    module procedure ge_cr
!    module procedure ge_rc
!    module procedure ge_ci
!    module procedure ge_ic
!    module procedure ge_ir
!    module procedure ge_ri
! end interface

! ==
!  interface operator (==)
!     module procedure eq_cc
!     module procedure eq_cr
!     module procedure eq_rc
!     module procedure eq_ci
!     module procedure eq_ic
!  end interface
    interface operator (.ceq.)
        module procedure eq_cc
        module procedure eq_rr
        module procedure eq_ii
        module procedure eq_aa
        module procedure eq_cr
        module procedure eq_rc
        module procedure eq_ci
        module procedure eq_ic
        module procedure eq_ir
        module procedure eq_ri
    end interface

! /=
!  interface operator (/=)
!     module procedure ne_cc
!     module procedure ne_cr
!     module procedure ne_rc
!     module procedure ne_ci
!     module procedure ne_ic
!  end interface
    interface operator (.cne.)
        module procedure ne_cc
        module procedure ne_rr
        module procedure ne_ii
        module procedure ne_aa
        module procedure ne_cr
        module procedure ne_rc
        module procedure ne_ci
        module procedure ne_ic
        module procedure ne_ir
        module procedure ne_ri
    end interface

contains

!******************************************************************************
!
!   Function definitions
!
!******************************************************************************

! ABS, intrinsic
    !> \brief Evaluate absolute value with real-part branch selection for complex-step use.
    !> @details Negate both components only when the real part is negative. At zero,
    !> retain the input perturbation according to this branch convention.
    !>
    !> \param[in] val Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return val or -val according to the sign of its real part; not the complex magnitude.

    complex(wp) function abs_c(val)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val
        abs_c = val
        if (real(val) < 0) abs_c = cmplx(-real(val),-aimag(val),wp)
        return
    end function abs_c

! ACOS
    !> \brief Evaluate acos at the real value and propagate its first-order perturbation.
    !> @details Evaluate acos on the real component and multiply the perturbation by
    !> -1/sqrt(1-x*x). The real argument must be in the differentiable domain.
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Real function value plus i times the perturbation multiplied by the real derivative.

    complex(wp) function acos_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
!   not general complex valued formula:
        acos_c = cmplx(acos(real(z)),-aimag(z)/sqrt(1.-real(z)**2),wp)
        return
    end function acos_c

! ASIN
    !> \brief Evaluate asin at the real value and propagate its first-order perturbation.
    !> @details Evaluate asin on the real component and multiply the perturbation by
    !> 1/sqrt(1-x*x). The real argument must be in the differentiable domain.
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Real function value plus i times the perturbation multiplied by the real derivative.

    complex(wp) function asin_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
!   not general complex valued formula:
        asin_c = cmplx(asin(real(z)),aimag(z)/sqrt(1.-real(z)**2),wp)
        return
    end function asin_c

! ATAN
    !> \brief Evaluate atan at the real value and propagate its first-order perturbation.
    !> @details Use the real arctangent and its derivative 1/(1+x*x). This is a
    !> first-order continuation, not a general complex arctangent.
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Real function value plus i times the perturbation multiplied by the real derivative.

    complex(wp) function atan_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
!   not general complex valued formula:
        atan_c = cmplx(atan(real(z)),aimag(z)/(1.+real(z)**2),wp)
        return
    end function atan_c

! ATAN2
    !> \brief Evaluate the real two-argument angle and propagate its first-order perturbation.
    !> @details Use atan2(y,x) and its directional derivative (x*dy-y*dx)/(x*x+y*y).
    !> The real component pair must not be simultaneously zero.
    !>
    !> \param[in] csn Sine-like (y) component and its derivative perturbation.
    !> \param[in] ccs Cosine-like (x) component and its derivative perturbation.
    !> \return Real atan2 angle with the directional derivative in the imaginary part.

    complex(wp) function atan2_cc(csn, ccs)

        !> Sine-like (y) component and its derivative perturbation.
        complex(wp), intent(in) :: csn

        !> Cosine-like (x) component and its derivative perturbation.
        complex(wp), intent(in) :: ccs
!   not general complex valued formula:
        real(wp) a,b,c,d
        a=real(csn)
        b=aimag(csn)
        c=real(ccs)
        d=aimag(ccs)
        atan2_cc=cmplx(atan2(a,c),(c*b-a*d)/(a**2+c**2),wp)
        return
    end function atan2_cc

! COSH
    !> \brief Evaluate cosh at the real value and propagate its first-order perturbation.
    !> @details Evaluate the real hyperbolic cosine and multiply the perturbation by sinh(x).
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Real function value plus i times the perturbation multiplied by the real derivative.

    complex(wp) function cosh_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
!   not general complex valued formula:
        cosh_c=cmplx(cosh(real(z)),aimag(z)*sinh(real(z)),wp)
        return
    end function cosh_c

! SINH
    !> \brief Evaluate sinh at the real value and propagate its first-order perturbation.
    !> @details Evaluate the real hyperbolic sine and multiply the perturbation by cosh(x).
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Real function value plus i times the perturbation multiplied by the real derivative.

    complex(wp) function sinh_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
!   not general complex valued formula:
        sinh_c=cmplx(sinh(real(z)),aimag(z)*cosh(real(z)),wp)
        return
    end function sinh_c

! TAN
    !> \brief Evaluate tan at the real value and propagate its first-order perturbation.
    !> @details Use the real tangent and derivative 1/cos(x)**2 away from tangent poles.
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Real function value plus i times the perturbation multiplied by the real derivative.

    complex(wp) function tan_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
!   not general complex valued formula:
        tan_c=cmplx(tan(real(z)),aimag(z)/cos(real(z))**2,wp)
        return
    end function tan_c

! TANH
    !> \brief Evaluate tanh at the real value and propagate its first-order perturbation.
    !> @details Use the real hyperbolic tangent and derivative 1/cosh(x)**2.
    !>
    !> \param[in] a Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Real function value plus i times the perturbation multiplied by the real derivative.

    complex(wp) function tanh_c(a)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: a
!   not general complex valued formula:
        tanh_c=cmplx(tanh(real(a)),aimag(a)/cosh(real(a))**2,wp)
        return
    end function tanh_c

! MAX, intrinsic
    !> \brief Select the maximum operand by its real value.
    !> @details Select the maximum using strict real-part comparisons; retain the complete
    !> selected operand. A tie selects the second operand.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    complex(wp) function max_cc(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        if (real(val1) > real(val2)) then
        max_cc = val1
        else
        max_cc = val2

        endif

        return
    end function max_cc

    !> \brief Select the maximum operand by its real value.
    !> @details Select the maximum using strict real-part comparisons; retain the complete
    !> selected operand. A tie selects the second operand.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    complex(wp) function max_cr(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        real(wp), intent(in) :: val2

        if (real(val1) > val2) then
        max_cr = val1
        else
        max_cr = cmplx(val2, 0.0_wp,wp)

        endif

        return
    end function max_cr

    !> \brief Select the maximum operand by its real value.
    !> @details Select the maximum using strict real-part comparisons; retain the complete
    !> selected operand. A tie selects the second operand.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    complex(wp) function max_rc(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        real(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        if (val1 > real(val2)) then
        max_rc = cmplx(val1, 0.0_wp,wp)
        else
        max_rc = val2

        endif

        return
    end function max_rc

    !> \brief Select the maximum operand by its real value.
    !> @details Select the maximum using strict real-part comparisons; retain the complete
    !> selected operand. The first pair selects its second operand on a tie; the third must improve it.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val3 Operand 3; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    complex(wp) function max_ccc(val1, val2, val3)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        !> Operand 3; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val3

        if (real(val1) > real(val2)) then
        max_ccc = val1
        else
        max_ccc = val2

        endif

        if (real(val3) > real(max_ccc)) then
        max_ccc = val3

        endif

        return
    end function max_ccc

    !> \brief Select the maximum operand by its real value.
    !> @details Select the maximum using strict real-part comparisons; retain the complete
    !> selected operand. Ties select the second operand of each pair, then the first pair's winner.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val3 Operand 3; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val4 Operand 4; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    function max_cccc(val1, val2, val3, val4)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        !> Operand 3; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val3

        !> Operand 4; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val4
        complex(wp) max_cccc
        complex(wp) max_cccc2

        if (real(val1) > real(val2)) then
        max_cccc = val1
        else
        max_cccc = val2

        endif

        if (real(val3) > real(val4)) then
        max_cccc2 = val3
        else
        max_cccc2 = val4

        endif

        if (real(max_cccc2) > real(max_cccc)) then
        max_cccc = max_cccc2

        endif

        return
    end function max_cccc

! MIN, intrinsic
    !> \brief Select the minimum operand by its real value.
    !> @details Select the minimum using strict real-part comparisons; retain the complete
    !> selected operand. A tie selects the second operand.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    complex(wp) function min_cc(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        if (real(val1) < real(val2)) then
        min_cc = val1
        else
        min_cc = val2

        endif

        return
    end function min_cc

    !> \brief Select the minimum operand by its real value.
    !> @details Select the minimum using strict real-part comparisons; retain the complete
    !> selected operand. A tie selects the second operand.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    complex(wp) function min_cr(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        real(wp), intent(in) :: val2

        if (real(val1) < val2) then
        min_cr = val1
        else
        min_cr = cmplx(val2, 0.0_wp,wp)

        endif

        return
    end function min_cr

    !> \brief Select the minimum operand by its real value.
    !> @details Select the minimum using strict real-part comparisons; retain the complete
    !> selected operand. A tie selects the second operand.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    complex(wp) function min_rc(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        real(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        if (val1 < real(val2)) then
        min_rc = cmplx(val1, 0.0_wp,wp)
        else
        min_rc = val2

        endif

        return
    end function min_rc

    !> \brief Select the minimum operand by its real value.
    !> @details Select the minimum using strict real-part comparisons; retain the complete
    !> selected operand. The first pair selects its second operand on a tie; the third must improve it.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val3 Operand 3; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    complex(wp) function min_ccc(val1, val2, val3)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        !> Operand 3; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val3

        if (real(val1) < real(val2)) then
        min_ccc = val1
        else
        min_ccc = val2

        endif

        if (real(val3) < real(min_ccc)) then
        min_ccc = val3

        endif

        return
    end function min_ccc

    !> \brief Select the minimum operand by its real value.
    !> @details Select the minimum using strict real-part comparisons; retain the complete
    !> selected operand. Ties select the second operand of each pair, then the first pair's winner.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val3 Operand 3; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val4 Operand 4; the imaginary part carries a derivative perturbation when complex.
    !> \return Selected operand including its derivative perturbation; a selected real value has
    !> zero
    !>         imaginary part.

    function min_cccc(val1, val2, val3, val4)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        !> Operand 3; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val3

        !> Operand 4; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val4
        complex(wp) min_cccc
        complex(wp) min_cccc2

        if (real(val1) < real(val2)) then
        min_cccc = val1
        else
        min_cccc = val2

        endif

        if (real(val3) < real(val4)) then
        min_cccc2 = val3
        else
        min_cccc2 = val4

        endif

        if (real(min_cccc2) < real(min_cccc)) then
        min_cccc = min_cccc2

        endif

        return
    end function min_cccc


! SIGN, intrinsic, assume that val1 is always a complex(wp)
!                  in reality could be int
    !> \brief Multiply the first operand by the sign of the real value of the second.
    !> @details Choose -1 only for a negative real sign selector, otherwise +1, and
    !> multiply the first operand by that factor. No absolute value is taken.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Sign selector; only its real part is inspected.
    !> \return First operand times +1 or -1; this legacy overload does not take ABS(val1).

    complex(wp) function sign_cc(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Sign selector; only its real part is inspected.
        complex(wp), intent(in) :: val2
        real(wp)  sign

        if (real(val2) < 0.0_wp) then
        sign = -1.
        else
        sign = 1.

        endif

        sign_cc = sign * val1
        return
    end function sign_cc

    !> \brief Multiply the first operand by the sign of the real value of the second.
    !> @details Choose -1 only for a negative real sign selector, otherwise +1, and
    !> multiply the first operand by that factor. No absolute value is taken.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Sign selector; only its real part is inspected.
    !> \return First operand times +1 or -1; this legacy overload does not take ABS(val1).

    complex(wp) function sign_cr(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Sign selector; only its real part is inspected.
        real(wp), intent(in) :: val2
        real(wp) sign

        if (real(val2) < 0.0_wp) then
        sign = -1.
        else
        sign = 1.

        endif

        sign_cr = sign * val1
        return
    end function sign_cr

    !> \brief Multiply the first operand by the sign of the real value of the second.
    !> @details Choose -1 only for a negative real sign selector, otherwise +1, and
    !> multiply the first operand by that factor. No absolute value is taken.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Sign selector; only its real part is inspected.
    !> \return First operand times +1 or -1; this legacy overload does not take ABS(val1).

    complex(wp) function sign_rc(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        real(wp), intent(in) :: val1

        !> Sign selector; only its real part is inspected.
        complex(wp), intent(in) :: val2
        real(wp) sign

        if (real(val2) < 0.0_wp) then
        sign = -1.
        else
        sign = 1.

        endif

        sign_rc = sign * val1
        return
    end function sign_rc

! DIM, intrinsic
    !> \brief Evaluate the positive difference using real-part branch selection.
    !> @details Subtract the two operands only when the first real value is larger;
    !> otherwise return complex zero, including at the equality boundary.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return val1-val2 when the first real value is larger, otherwise complex zero.

    complex(wp) function dim_cc(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        if (val1 > val2) then
        dim_cc = val1 - val2
        else
        dim_cc = cmplx(0.0_wp, 0.0_wp,wp)

        endif

        return
    end function dim_cc

    !> \brief Evaluate the positive difference using real-part branch selection.
    !> @details Subtract the two operands only when the first real value is larger;
    !> otherwise return complex zero, including at the equality boundary.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return val1-val2 when the first real value is larger, otherwise complex zero.

    complex(wp) function dim_cr(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        real(wp), intent(in) :: val2

        if (val1 > val2) then
        dim_cr = val1 - cmplx(val2, 0.0_wp,wp)
        else
        dim_cr = cmplx(0.0_wp, 0.0_wp,wp)

        endif

        return
    end function dim_cr

    !> \brief Evaluate the positive difference using real-part branch selection.
    !> @details Subtract the two operands only when the first real value is larger;
    !> otherwise return complex zero, including at the equality boundary.
    !>
    !> \param[in] val1 Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \param[in] val2 Operand 2; the imaginary part carries a derivative perturbation when complex.
    !> \return val1-val2 when the first real value is larger, otherwise complex zero.

    complex(wp) function dim_rc(val1, val2)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        real(wp), intent(in) :: val1

        !> Operand 2; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: val2

        if (val1 > val2) then
        dim_rc = cmplx(val1, 0.0_wp,wp) - val2
        else
        dim_rc = cmplx(0.0_wp, 0.0_wp,wp)

        endif

        return
    end function dim_rc

! LOG10
    !> \brief Evaluate a complex base-ten logarithm.
    !> @details Use the intrinsic complex logarithm divided by the complex natural logarithm
    !> of ten. The logarithm retains its intrinsic branch and domain restrictions.
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Complex logarithm divided by log(10).

    complex(wp) function log10_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
        log10_c = log(z) / log(CMPLX(10.0_wp,0.0_wp,wp))
    end function log10_c

! NINT
    !> \brief Round the real part to the nearest integer, ignoring its perturbation.
    !> @details Discard the imaginary component before applying the intrinsic integer rounding.
    !> The result is a discrete branch selector, not a derivative.
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Nearest integer to the real value.

    integer function nint_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
        nint_c=nint(real(z))
    end function nint_c

! EPSILON !! bad news ulness compiled with -r8
    !> \brief Return machine precision for the real component kind.
    !> @details Return the intrinsic epsilon of the kind of REAL(z), promoted to a complex
    !> value. The perturbation and numerical value of z do not affect this result.
    !>
    !> \param[in] z Operand 1; the imaginary part carries a derivative perturbation when complex.
    !> \return Real-kind epsilon represented as a complex value with zero imaginary part.

    complex(wp) function epsilon_c(z)

        !> Operand 1; the imaginary part carries a derivative perturbation when complex.
        complex(wp), intent(in) :: z
        epsilon_c=epsilon(real(z))
    end function epsilon_c

! <, .lt.
    !> \brief Compare operands as less than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function lt_cc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        lt_cc = real(lhs) < real(rhs)
    end function lt_cc

    !> \brief Compare operands as less than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function lt_cr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        lt_cr = real(lhs) < rhs
    end function lt_cr

    !> \brief Compare operands as less than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function lt_rc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        lt_rc = lhs < real(rhs)
    end function lt_rc

    !> \brief Compare operands as less than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function lt_ci(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        lt_ci = real(lhs) < rhs
    end function lt_ci

    !> \brief Compare operands as less than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function lt_ic(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        lt_ic = lhs < real(rhs)
    end function lt_ic

! <=, .le.
    !> \brief Compare operands as less than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function le_cc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        le_cc = real(lhs) <= real(rhs)
    end function le_cc

    !> \brief Compare operands as less than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function le_cr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        le_cr = real(lhs) <= rhs
    end function le_cr

    !> \brief Compare operands as less than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function le_rc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        le_rc = lhs <= real(rhs)
    end function le_rc

    !> \brief Compare operands as less than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function le_ci(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        le_ci = real(lhs) <= rhs
    end function le_ci

    !> \brief Compare operands as less than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function le_ic(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        le_ic = lhs <= real(rhs)
    end function le_ic

! >, .gt.
    !> \brief Compare operands as greater than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function gt_cc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        gt_cc = real(lhs) > real(rhs)
    end function gt_cc

    !> \brief Compare operands as greater than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function gt_cr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        gt_cr = real(lhs) > rhs
    end function gt_cr

    !> \brief Compare operands as greater than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function gt_rc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        gt_rc = lhs > real(rhs)
    end function gt_rc

    !> \brief Compare operands as greater than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function gt_ci(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        gt_ci = real(lhs) > rhs
    end function gt_ci

    !> \brief Compare operands as greater than, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function gt_ic(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        gt_ic = lhs > real(rhs)
    end function gt_ic

!! here are the redefined ones:
! >=, .ge.
    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_cc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        ge_cc = real(lhs) >= real(rhs)
    end function ge_cc

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_rr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        ge_rr = lhs >= rhs
    end function ge_rr

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_ii(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        ge_ii = lhs >= rhs
    end function ge_ii

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_aa(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        character(len=*), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        character(len=*), intent(in) :: rhs
        ge_aa = lhs >= rhs
    end function ge_aa

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_cr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        ge_cr = real(lhs) >= rhs
    end function ge_cr

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_rc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        ge_rc = lhs >= real(rhs)
    end function ge_rc

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_ci(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        ge_ci = real(lhs) >= rhs
    end function ge_ci

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_ic(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        ge_ic = lhs >= real(rhs)
    end function ge_ic

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_ir(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        ge_ir = lhs >= rhs
    end function ge_ir

    !> \brief Compare operands as greater than or equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ge_ri(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        ge_ri = lhs >= rhs
    end function ge_ri

! ==, .eq.
    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_cc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        eq_cc = real(lhs) == real(rhs)
    end function eq_cc

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_rr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        eq_rr = lhs == rhs
    end function eq_rr

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_ii(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        eq_ii = lhs == rhs
    end function eq_ii

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_aa(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        character(len=*), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        character(len=*), intent(in) :: rhs
        eq_aa = lhs == rhs
    end function eq_aa

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_cr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        eq_cr = real(lhs) == rhs
    end function eq_cr

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_rc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        eq_rc = lhs == real(rhs)
    end function eq_rc

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_ci(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        eq_ci = real(lhs) == rhs
    end function eq_ci

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_ic(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        eq_ic = lhs == real(rhs)
    end function eq_ic

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_ir(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        eq_ir = lhs == rhs
    end function eq_ir

    !> \brief Compare operands as equal to, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function eq_ri(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        eq_ri = lhs == rhs
    end function eq_ri

! /=, .ne.
    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_cc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        ne_cc = real(lhs) /= real(rhs)
    end function ne_cc

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_rr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        ne_rr = lhs /= rhs
    end function ne_rr

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_ii(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        ne_ii = lhs /= rhs
    end function ne_ii

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_aa(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        character(len=*), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        character(len=*), intent(in) :: rhs
        ne_aa = lhs /= rhs
    end function ne_aa

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_cr(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        ne_cr = real(lhs) /= rhs
    end function ne_cr

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_rc(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        ne_rc = lhs /= real(rhs)
    end function ne_rc

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_ci(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        complex(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        ne_ci = real(lhs) /= rhs
    end function ne_ci

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Compare the physical real components only. The imaginary derivative
    !> perturbation does not affect the Boolean result.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_ic(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        complex(wp), intent(in) :: rhs
        ne_ic = lhs /= real(rhs)
    end function ne_ic

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_ir(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        integer, intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        real(wp), intent(in) :: rhs
        ne_ir = lhs /= rhs
    end function ne_ir

    !> \brief Compare operands as different from, ignoring complex perturbations.
    !> @details Apply the native comparison to the declared noncomplex operands;
    !> this overload does not perform complex-step arithmetic.
    !>
    !> \param[in] lhs Left operand; complex values are compared through their real part.
    !> \param[in] rhs Right operand; complex values are compared through their real part.
    !> \return Logical comparison of the real parts (or native real/integer/character operands).

    logical function ne_ri(lhs, rhs)

        !> Left operand; complex values are compared through their real part.
        real(wp), intent(in) :: lhs

        !> Right operand; complex values are compared through their real part.
        integer, intent(in) :: rhs
        ne_ri = lhs /= rhs
    end function ne_ri

end module complexify
