! Turning a stress with the material: sig = R sig R^T.
!
!   3D:  rot = calc_rotation_matrix(domega)          ! domega(3): angles about axes 1, 2 and 3
!        sig = calc_rotated_stress(sig, rot)
!   2D:  sig = calc_rotated_stress_2d(sig, domega)   ! domega: angle in the 1-2 plane. The same as 3D with [0, 0, domega]
!
! In a time step, domega is the spin of the material times dt, half the curl of the velocity:
!   domega(1) = dt/2 (dv3/dx2 - dv2/dx3),  domega(2) = dt/2 (dv1/dx3 - dv3/dx1),  domega(3) = dt/2 (dv2/dx1 - dv1/dx2)
!
! For small angles this is the Jaumann rate. In the plane:
!   sig_11 = sig_11 - 2 domega sig_12,   sig_22 = sig_22 + 2 domega sig_12,   sig_12 = sig_12 + domega (sig_11 - sig_22)
! Used as it stands, that makes the stress a little larger every step. The rotations here are exact for any angle, so the
! invariants of the stress do not change.
!
! These are for stress. Halve the shear components of a strain before, and double them after.
module mod_tensor_rotation
   use mod_csm_kinds, only: wp
   use mod_voigt_utils, only: calc_voigt_to_matrix, calc_matrix_to_voigt
   use mod_stress_plane, only: calc_mean_stress_2d, calc_half_diff_stress_2d
   implicit none
   private
   public :: calc_rotation_matrix, calc_rotated_stress, calc_rotated_stress_2d

contains

   pure function calc_rotation_matrix(domega) result(rot)
      !! Rotation about the direction of domega, by its length in radians, anticlockwise seen from its tip.
      !! Rodrigues: R = I + sin(a)/a W + (1 - cos(a))/a**2 W W, with W the matrix for which W x = domega cross x.
      real(wp), intent(in) :: domega(3)   !! rotation vector [rad]
      real(wp) :: rot(3,3)

      real(wp) :: angle, half_sinc, W(3,3)

      angle = norm2(domega)

      rot = 0.0_wp
      rot(1,1) = 1.0_wp
      rot(2,2) = 1.0_wp
      rot(3,3) = 1.0_wp
      if (angle <= 0.0_wp) return

      W = 0.0_wp
      W(1,2) = -domega(3)
      W(2,1) =  domega(3)
      W(1,3) =  domega(2)
      W(3,1) = -domega(2)
      W(2,3) = -domega(1)
      W(3,2) =  domega(1)

      ! (1 - cos(a))/a**2 = (sin(a/2)/(a/2))**2/2, which does not lose digits when the angle is small
      half_sinc = sin(0.5_wp * angle) / (0.5_wp * angle)
      rot = rot + sin(angle) / angle * W + 0.5_wp * half_sinc**2 * matmul(W, W)
   end function calc_rotation_matrix

   pure function calc_rotated_stress(sig, rot) result(sig_rot)
      !! Stress turned by a rotation matrix: R sig R^T.
      real(wp), intent(in) :: sig(6)     !! stress [11, 22, 33, 12, 13, 23]
      real(wp), intent(in) :: rot(3,3)   !! rotation matrix, e.g. from calc_rotation_matrix
      real(wp) :: sig_rot(6)

      sig_rot = calc_matrix_to_voigt(matmul(rot, matmul(calc_voigt_to_matrix(sig), transpose(rot))))
   end function calc_rotated_stress

   pure function calc_rotated_stress_2d(sig, domega) result(sig_rot)
      !! Stress turned in the 1-2 plane, about axis 3. Without matrices, so cheaper than calc_rotated_stress.
      real(wp), intent(in) :: sig(6)   !! stress [11, 22, 33, 12, 13, 23]
      real(wp), intent(in) :: domega   !! angle [rad], from axis 1 towards axis 2
      real(wp) :: sig_rot(6)

      real(wp) :: mean, half_diff
      real(wp) :: c, s     ! cos and sin of the angle
      real(wp) :: c2, s2   ! and of twice the angle

      mean      = calc_mean_stress_2d(sig)
      half_diff = calc_half_diff_stress_2d(sig)
      c  = cos(domega)
      s  = sin(domega)
      c2 = c**2 - s**2
      s2 = 2.0_wp * s * c

      sig_rot(1) = mean + half_diff * c2 - sig(4) * s2
      sig_rot(2) = mean - half_diff * c2 + sig(4) * s2
      sig_rot(3) = sig(3)
      sig_rot(4) = sig(4) * c2 + half_diff * s2

      ! Zero in plane strain, but then this holds for any stress
      sig_rot(5) = c * sig(5) - s * sig(6)
      sig_rot(6) = s * sig(5) + c * sig(6)
   end function calc_rotated_stress_2d

end module mod_tensor_rotation
