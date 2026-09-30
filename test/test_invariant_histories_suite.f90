module mod_test_invariant_histories_suite
   !! The history versions must equal the single-state versions column by column.
   use mod_csm_kinds,           only: wp
   use mod_stress_invariants,   only: calc_p_inv, calc_sig_inv
   use mod_strain_invariants,   only: calc_eps_vol_inv, calc_eps_inv
   use mod_stress_spaces,       only: calc_q_triax, calc_eps_q_triax
   use mod_invariant_histories, only: calc_p_history, calc_q_history, calc_lode_history, &
                                      calc_eps_vol_history, calc_eps_q_history, &
                                      calc_q_triax_history, calc_eps_q_triax_history
   use testdrive,               only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_invariant_histories_suite

   real(wp), parameter :: TOL = 1.0e-12_wp

   ! Three states: triaxial compression, a general state with shear, and triaxial extension.
   real(wp), parameter :: SIG(6,3) = reshape([ &
      -300.0_wp, -100.0_wp, -100.0_wp,  0.0_wp,  0.0_wp,  0.0_wp, &
      -120.0_wp,  -80.0_wp,  -60.0_wp, 15.0_wp, -5.0_wp, 10.0_wp, &
       -50.0_wp, -150.0_wp, -150.0_wp,  0.0_wp,  0.0_wp,  0.0_wp], [6, 3])
   real(wp), parameter :: EPS(6,3) = reshape([ &
      -0.010_wp,  0.0025_wp,  0.0025_wp, 0.0_wp,    0.0_wp,   0.0_wp, &
      -0.004_wp, -0.001_wp,   0.002_wp,  0.003_wp, -0.001_wp, 0.0005_wp, &
       0.005_wp, -0.004_wp,  -0.004_wp,  0.0_wp,    0.0_wp,   0.0_wp], [6, 3])

contains

   subroutine collect_invariant_histories_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
         new_unittest("stress histories match single states", test_stress), &
         new_unittest("strain histories match single states", test_strain), &
         new_unittest("empty history",                        test_empty) &
      ]
   end subroutine collect_invariant_histories_suite

   subroutine test_stress(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: p(3), q(3), lode(3), q_triax(3)
      integer :: i

      do i = 1, 3
         call calc_sig_inv(SIG(:, i), p(i), q(i), lode(i))
         q_triax(i) = calc_q_triax(SIG(:, i))
      end do
      call check(error, maxval(abs(calc_p_history(SIG) - p)) < TOL, more="p")
      if (allocated(error)) return
      call check(error, maxval(abs(calc_p_history(SIG) - [(calc_p_inv(SIG(:, i)), i = 1, 3)])) < TOL, &
                 more="p against calc_p_inv")
      if (allocated(error)) return
      call check(error, maxval(abs(calc_q_history(SIG) - q)) < TOL, more="q")
      if (allocated(error)) return
      call check(error, maxval(abs(calc_lode_history(SIG) - lode)) < TOL, more="Lode angle")
      if (allocated(error)) return
      call check(error, maxval(abs(calc_q_triax_history(SIG) - q_triax)) < TOL, more="q_triax")
      if (allocated(error)) return
      ! In triaxial conditions |q_triax| = q.
      call check(error, abs(abs(q_triax(1)) - q(1)) < 1.0e-9_wp .and. abs(abs(q_triax(3)) - q(3)) < 1.0e-9_wp, &
                 more="|q_triax| /= q in triaxial states")
   end subroutine test_stress

   subroutine test_strain(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: eps_v(3), eps_q(3), eps_q_triax(3)
      integer :: i

      do i = 1, 3
         call calc_eps_inv(EPS(:, i), eps_v(i), eps_q(i))
         eps_q_triax(i) = calc_eps_q_triax(EPS(:, i))
      end do
      call check(error, maxval(abs(calc_eps_vol_history(EPS) - eps_v)) < TOL, more="eps_v")
      if (allocated(error)) return
      call check(error, maxval(abs(calc_eps_vol_history(EPS) - [(calc_eps_vol_inv(EPS(:, i)), i = 1, 3)])) < TOL, &
                 more="eps_v against calc_eps_vol_inv")
      if (allocated(error)) return
      call check(error, maxval(abs(calc_eps_q_history(EPS) - eps_q)) < TOL, more="eps_q")
      if (allocated(error)) return
      call check(error, maxval(abs(calc_eps_q_triax_history(EPS) - eps_q_triax)) < TOL, more="eps_q_triax")
   end subroutine test_strain

   subroutine test_empty(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: none(6, 0)

      call check(error, size(calc_p_history(none)) == 0 .and. size(calc_eps_q_history(none)) == 0, &
                 more="empty history should give empty result")
   end subroutine test_empty

end module mod_test_invariant_histories_suite
