! Invariants over a whole history: one column per state, sig(6, n) -> p(n).
!
! Each function applies the single-state version to every column, so the definitions and
! signs are those of mod_stress_invariants, mod_strain_invariants, and mod_stress_spaces
! (tension positive).

module mod_invariant_histories
   use mod_csm_kinds,         only: wp
   use mod_stress_invariants, only: calc_p_inv, calc_sig_inv
   use mod_strain_invariants, only: calc_eps_vol_inv, calc_eps_inv
   use mod_stress_spaces,     only: calc_q_triax, calc_eps_q_triax
   implicit none
   private
   public :: calc_p_history, calc_q_history, calc_lode_history
   public :: calc_eps_vol_history, calc_eps_q_history
   public :: calc_q_triax_history, calc_eps_q_triax_history

contains

   pure function calc_p_history(sig) result(p)
      !! Mean stress p of every state in sig(6, n).
      real(wp), intent(in) :: sig(:,:)
      real(wp) :: p(size(sig, 2))
      integer :: i

      do i = 1, size(sig, 2)
         p(i) = calc_p_inv(sig(:, i))
      end do
   end function calc_p_history

   pure function calc_q_history(sig) result(q)
      !! Deviatoric stress invariant q = sqrt(3 J2) >= 0 of every state in sig(6, n).
      real(wp), intent(in) :: sig(:,:)
      real(wp) :: q(size(sig, 2))
      real(wp) :: p, lode_angle
      integer :: i

      do i = 1, size(sig, 2)
         call calc_sig_inv(sig(:, i), p, q(i), lode_angle)
      end do
   end function calc_q_history

   pure function calc_lode_history(sig) result(lode_angle)
      !! Lode angle of every state in sig(6, n), as returned by calc_lode_inv.
      real(wp), intent(in) :: sig(:,:)
      real(wp) :: lode_angle(size(sig, 2))
      real(wp) :: p, q
      integer :: i

      do i = 1, size(sig, 2)
         call calc_sig_inv(sig(:, i), p, q, lode_angle(i))
      end do
   end function calc_lode_history

   pure function calc_eps_vol_history(eps) result(eps_v)
      !! Volumetric strain eps_v of every state in eps(6, n).
      real(wp), intent(in) :: eps(:,:)
      real(wp) :: eps_v(size(eps, 2))
      integer :: i

      do i = 1, size(eps, 2)
         eps_v(i) = calc_eps_vol_inv(eps(:, i))
      end do
   end function calc_eps_vol_history

   pure function calc_eps_q_history(eps) result(eps_q)
      !! Deviatoric strain invariant eps_q >= 0 of every state in eps(6, n).
      real(wp), intent(in) :: eps(:,:)
      real(wp) :: eps_q(size(eps, 2))
      real(wp) :: eps_v
      integer :: i

      do i = 1, size(eps, 2)
         call calc_eps_inv(eps(:, i), eps_v, eps_q(i))
      end do
   end function calc_eps_q_history

   pure function calc_q_triax_history(sig) result(q)
      !! Signed triaxial deviator stress q = s1 - (s2 + s3)/2 of every state in sig(6, n).
      real(wp), intent(in) :: sig(:,:)
      real(wp) :: q(size(sig, 2))
      integer :: i

      do i = 1, size(sig, 2)
         q(i) = calc_q_triax(sig(:, i))
      end do
   end function calc_q_triax_history

   pure function calc_eps_q_triax_history(eps) result(eps_q)
      !! Signed triaxial deviator strain eps_q = 2/3 (e1 - (e2 + e3)/2) of every state in eps(6, n).
      real(wp), intent(in) :: eps(:,:)
      real(wp) :: eps_q(size(eps, 2))
      integer :: i

      do i = 1, size(eps, 2)
         eps_q(i) = calc_eps_q_triax(eps(:, i))
      end do
   end function calc_eps_q_triax_history

end module mod_invariant_histories
