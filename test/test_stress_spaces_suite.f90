module mod_test_stress_spaces_suite
   !! Moved from element-driver (test_ed_prebuilt_steps_suite) with mod_stress_spaces.
   use mod_csm_kinds,         only: wp
   use mod_stress_invariants, only: calc_p_inv
   use mod_strain_invariants, only: calc_eps_vol_inv
   use mod_stress_spaces,     only: ROSCOE_SIG, ROSCOE_EPS, ISOMORPHIC_SIG, ISOMORPHIC_EPS, &
                                    RENDULIC_SIG, RENDULIC_EPS, calc_q_triax, calc_eps_q_triax
   use stdlib_linalg,         only: eye
   use testdrive,             only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_stress_spaces_suite

   real(wp), parameter :: TOL = 1.0e-10_wp

contains

   subroutine collect_stress_spaces_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
         new_unittest("stress spaces are work conjugate", test_conjugate), &
         new_unittest("Roscoe invariants",                test_invariants) &
      ]
   end subroutine collect_stress_spaces_suite

   subroutine test_conjugate(error)
      !! M_sig M_eps^T = I, so sig_bar . eps_bar = sig . eps.
      type(error_type), allocatable, intent(out) :: error

      call check(error, maxval(abs(matmul(ROSCOE_SIG, transpose(ROSCOE_EPS)) - eye(6, mold=0.0_wp))) < TOL, &
                 more="Roscoe not conjugate")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(ISOMORPHIC_SIG, transpose(ISOMORPHIC_EPS)) - eye(6, mold=0.0_wp))) < TOL, &
                 more="isomorphic not conjugate")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(RENDULIC_SIG, transpose(RENDULIC_EPS)) - eye(6, mold=0.0_wp))) < TOL, &
                 more="Rendulic not conjugate")
   end subroutine test_conjugate

   subroutine test_invariants(error)
      !! Triaxial compression sig = (-300, -100, -100): p = -500/3, q = -200.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: SIG(6) = [-300.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      real(wp), parameter :: EPS(6) = [-0.01_wp, 0.0025_wp, 0.0025_wp, 0.0_wp, 0.0_wp, 0.0_wp]

      call check(error, abs(calc_p_inv(SIG) + 500.0_wp/3.0_wp) < TOL .and. abs(calc_q_triax(SIG) + 200.0_wp) < TOL, &
                 more="p or q wrong")
      if (allocated(error)) return
      ! eps_v = -0.01 + 0.005 = -0.005; eps_q = 2/3 (-0.01 - 0.0025) = -0.008333...
      call check(error, abs(calc_eps_vol_inv(EPS) + 0.005_wp) < TOL .and. &
                        abs(calc_eps_q_triax(EPS) + 0.0125_wp*2.0_wp/3.0_wp) < TOL, more="eps_v or eps_q wrong")
   end subroutine test_invariants

end module mod_test_stress_spaces_suite
