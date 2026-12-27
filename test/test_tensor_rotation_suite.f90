! Tests for stress in the plane (mod_stress_plane) and for turning a stress (mod_tensor_rotation).
module mod_test_tensor_rotation_suite
   use mod_csm_kinds, only: wp
   use mod_stress_invariants, only: calc_sig_inv
   use mod_stress_plane, only: calc_mean_stress_2d, calc_half_diff_stress_2d, calc_max_shear_2d
   use mod_tensor_rotation, only: calc_rotation_matrix, calc_rotated_stress, calc_rotated_stress_2d
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_tensor_rotation_suite

   real(wp), parameter :: PI  = acos(-1.0_wp)
   real(wp), parameter :: TOL = 1.0e-11_wp

contains

   subroutine collect_tensor_rotation_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
         new_unittest("plane_mean_diff_max_shear", test_plane), &
         new_unittest("rotate_90_deg_2d"         , test_quarter_turn), &
         new_unittest("rotate_120_deg_3d"        , test_third_turn), &
         new_unittest("rotation_matrix"          , test_matrix), &
         new_unittest("rotate_2d_is_3d"          , test_2d_is_3d), &
         new_unittest("rotate_keeps_invariants"  , test_invariants), &
         new_unittest("rotate_small_is_jaumann"  , test_jaumann)  &
         ]
   end subroutine collect_tensor_rotation_suite

   subroutine test_plane(error)
      !! sig_11 = -10, sig_22 = -20, sig_12 = 12: centre -15, half difference 5, radius 13. sig_33 must not matter.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: sig(6) = [-10.0_wp, -20.0_wp, 77.0_wp, 12.0_wp, 3.0_wp, 4.0_wp]

      call check(error, abs(calc_mean_stress_2d(sig) + 15.0_wp) < TOL, "wrong mean in the plane")
      if (allocated(error)) return
      call check(error, abs(calc_half_diff_stress_2d(sig) - 5.0_wp) < TOL, "wrong half difference")
      if (allocated(error)) return
      call check(error, abs(calc_max_shear_2d(sig) - 13.0_wp) < TOL, "wrong largest shear")
   end subroutine test_plane

   subroutine test_quarter_turn(error)
      !! By 90 degrees the normal stresses swap and the shear changes sign. By 45, all of the difference becomes shear.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: sig(6)

      sig = calc_rotated_stress_2d([-10.0_wp, -20.0_wp, -5.0_wp, 3.0_wp, 0.0_wp, 0.0_wp], 0.5_wp*PI)
      call check(error, all(abs(sig - [-20.0_wp, -10.0_wp, -5.0_wp, -3.0_wp, 0.0_wp, 0.0_wp]) < TOL), "wrong after 90 degrees")
      if (allocated(error)) return

      sig = calc_rotated_stress_2d([-10.0_wp, -20.0_wp, -5.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], 0.25_wp*PI)
      call check(error, all(abs(sig - [-15.0_wp, -15.0_wp, -5.0_wp, 5.0_wp, 0.0_wp, 0.0_wp]) < TOL), "wrong after 45 degrees")
   end subroutine test_quarter_turn

   subroutine test_third_turn(error)
      !! 120 degrees about the diagonal takes axis 1 to 2, 2 to 3 and 3 to 1. So the old 11 is the new 22, the old 12 the
      !! new 23, and so on.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: sig(6) = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, 5.0_wp, 6.0_wp]
      real(wp) :: sig_rot(6), domega(3)

      domega  = 2.0_wp*PI/3.0_wp/sqrt(3.0_wp)
      sig_rot = calc_rotated_stress(sig, calc_rotation_matrix(domega))
      call check(error, all(abs(sig_rot - [3.0_wp, 1.0_wp, 2.0_wp, 5.0_wp, 6.0_wp, 4.0_wp]) < TOL), "wrong after 120 degrees")
   end subroutine test_third_turn

   subroutine test_matrix(error)
      !! No rotation gives the identity. For angles from tiny to large, R^T R = I and the axis stays where it is.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: rot(3,3), identity(3,3), domega(3)
      integer  :: i, k

      identity = 0.0_wp
      do i = 1, 3
         identity(i,i) = 1.0_wp
      end do
      rot = calc_rotation_matrix([0.0_wp, 0.0_wp, 0.0_wp])
      call check(error, all(abs(rot - identity) <= 0.0_wp), "no rotation must give the identity")
      if (allocated(error)) return

      do k = -12, 1
         call random_number(domega)
         domega = (2*domega - 1)*10.0_wp**k
         rot    = calc_rotation_matrix(domega)
         call check(error, all(abs(matmul(transpose(rot), rot) - identity) < TOL), "R^T R must be the identity")
         if (allocated(error)) return
         call check(error, all(abs(matmul(rot, domega) - domega) < TOL*10.0_wp**k), "the axis must not move")
         if (allocated(error)) return
      end do
   end subroutine test_matrix

   subroutine test_2d_is_3d(error)
      !! The short version for the plane gives the same as the matrices, for any stress and any angle about axis 3.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: sig(6), angle, sig_2d(6), sig_3d(6)
      integer  :: k

      do k = 1, 100
         call random_number(sig)
         call random_number(angle)
         sig    = 200*sig - 100
         angle  = 2*PI*(2*angle - 1)
         sig_2d = calc_rotated_stress_2d(sig, angle)
         sig_3d = calc_rotated_stress(sig, calc_rotation_matrix([0.0_wp, 0.0_wp, angle]))
         call check(error, all(abs(sig_2d - sig_3d) < 100*TOL), "2D and 3D differ")
         if (allocated(error)) return
      end do
   end subroutine test_2d_is_3d

   subroutine test_invariants(error)
      !! p and q do not change when the stress turns. In the plane, nor do the mean and the largest shear.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: sig(6), sig_rot(6), domega(3), p, q, lode_angle, p_rot, q_rot, lode_rot
      integer  :: k

      do k = 1, 100
         call random_number(sig)
         call random_number(domega)
         sig     = 200*sig - 100
         domega  = 4*domega - 2
         sig_rot = calc_rotated_stress(sig, calc_rotation_matrix(domega))
         call calc_sig_inv(sig, p, q, lode_angle)
         call calc_sig_inv(sig_rot, p_rot, q_rot, lode_rot)
         call check(error, abs(p - p_rot) < 100*TOL .and. abs(q - q_rot) < 100*TOL, "p or q changed")
         if (allocated(error)) return

         sig_rot = calc_rotated_stress_2d(sig, domega(3))
         call check(error, abs(calc_mean_stress_2d(sig) - calc_mean_stress_2d(sig_rot)) < 100*TOL .and. &
                    abs(calc_max_shear_2d(sig) - calc_max_shear_2d(sig_rot)) < 100*TOL, "the circle changed")
         if (allocated(error)) return
      end do
   end subroutine test_invariants

   subroutine test_jaumann(error)
      !! For a small angle, against the Jaumann rate worked out by hand. What is left is of the order of the angle squared.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: sig(6) = [-10.0_wp, -20.0_wp, -5.0_wp, 3.0_wp, 0.0_wp, 0.0_wp]
      real(wp), parameter :: domega = 1.0e-4_wp
      real(wp) :: expected(6)

      expected    = sig
      expected(1) = sig(1) - 2*domega*sig(4)
      expected(2) = sig(2) + 2*domega*sig(4)
      expected(4) = sig(4) + domega*(sig(1) - sig(2))
      call check(error, all(abs(calc_rotated_stress_2d(sig, domega) - expected) < 20*domega**2), "2D is not the Jaumann rate")
      if (allocated(error)) return
      call check(error, all(abs(calc_rotated_stress(sig, calc_rotation_matrix([0.0_wp, 0.0_wp, domega])) - expected) &
                            < 20*domega**2), "3D is not the Jaumann rate")
   end subroutine test_jaumann

end module mod_test_tensor_rotation_suite
