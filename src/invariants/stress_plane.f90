! Stress in the 1-2 plane: centre and radius of Mohr's circle for sig_11, sig_22 and sig_12.
!
! For plane problems. sig_33 is left out, so the mean here is not the mean stress p: that is calc_p_inv in
! mod_stress_invariants, which stays the right one in plane strain too.
!
!   sig(6)
!     -> mean      = calc_mean_stress_2d(sig)        ! (sig_11 + sig_22)/2, centre of the circle
!     -> half_diff = calc_half_diff_stress_2d(sig)   ! (sig_11 - sig_22)/2
!     -> shear_max = calc_max_shear_2d(sig)          ! radius of the circle
!
! The principal stresses in the plane are mean + shear_max and mean - shear_max.
module mod_stress_plane
   use mod_csm_kinds, only: wp
   implicit none
   private
   public :: calc_mean_stress_2d, calc_half_diff_stress_2d, calc_max_shear_2d

contains

   pure function calc_mean_stress_2d(sig) result(mean)
      !! Mean of the normal stresses in the plane: (sig_11 + sig_22)/2. Does not change when the axes turn in the plane.
      real(wp), intent(in) :: sig(6)   !! stress [11, 22, 33, 12, 13, 23], tension positive
      real(wp) :: mean

      mean = 0.5_wp * (sig(1) + sig(2))
   end function calc_mean_stress_2d

   pure function calc_half_diff_stress_2d(sig) result(half_diff)
      !! Half the difference of the normal stresses in the plane: (sig_11 - sig_22)/2.
      real(wp), intent(in) :: sig(6)   !! stress [11, 22, 33, 12, 13, 23], tension positive
      real(wp) :: half_diff

      half_diff = 0.5_wp * (sig(1) - sig(2))
   end function calc_half_diff_stress_2d

   pure function calc_max_shear_2d(sig) result(shear_max)
      !! Largest shear stress in the plane: sqrt(((sig_11 - sig_22)/2)**2 + sig_12**2). Does not change when the axes turn.
      real(wp), intent(in) :: sig(6)   !! stress [11, 22, 33, 12, 13, 23], tension positive
      real(wp) :: shear_max

      shear_max = hypot(calc_half_diff_stress_2d(sig), sig(4))
   end function calc_max_shear_2d

end module mod_stress_plane
