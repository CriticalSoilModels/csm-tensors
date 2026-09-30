! Stress spaces: constant linear maps from Cartesian stress and strain to soil-mechanics
! variables. Moved from element-driver (mod_ed_stress_spaces), where the rows are used as
! constraint rows of a load step.
!
! Each space is a constant 6x6 matrix M mapping Cartesian stress to the space's stress
! variables, sig_bar = M sig, and M_conj = M^(-T) mapping Cartesian strain to the
! work-conjugate strain variables, eps_bar = M_conj eps. Row i of M is the a_sig row
! that prescribes variable i; row i of M_conj is the a_eps row for its conjugate strain.
! Only the normal 3x3 block differs from the identity; shear rows are unchanged.
!
! Signs: tension positive for every quantity, compression negative, as in the rest of
! csm-tensors. In triaxial compression p, q, eps_v, and eps_q are all negative.
!
! p and eps_v are the invariants of mod_stress_invariants and mod_strain_invariants.
! The signed triaxial q and eps_q here are not the invariants q = sqrt(3 J2) >= 0 and
! eps_q >= 0; they agree in size in triaxial conditions.
!
!   Roscoe:    p = (s1 + s2 + s3)/3          eps_v = e1 + e2 + e3
!              q = s1 - (s2 + s3)/2          eps_q = 2/3 (e1 - (e2 + e3)/2)
!              z = s2 - s3                   eps_z = (e2 - e3)/2
!   Isomorphic (orthogonal, M_conj = M):
!              P = (s1 + s2 + s3)/sqrt(3)
!              Q = sqrt(2/3) (s1 - (s2 + s3)/2)
!              Z = (s2 - s3)/sqrt(2)
!   Rendulic (orthogonal, M_conj = M):
!              s1,  (s2 + s3)/sqrt(2),  (s2 - s3)/sqrt(2)

module mod_stress_spaces
   use mod_csm_kinds, only: wp
   implicit none
   private
   public :: ROSCOE_SIG, ROSCOE_EPS, ISOMORPHIC_SIG, ISOMORPHIC_EPS, RENDULIC_SIG, RENDULIC_EPS
   public :: calc_q_triax, calc_eps_q_triax

   real(wp), parameter :: R3 = sqrt(3.0_wp), R2 = sqrt(2.0_wp), R23 = sqrt(2.0_wp/3.0_wp)

   ! Written row by row, hence the transpose.
   real(wp), parameter :: ROSCOE_SIG(6,6) = transpose(reshape([ &
      1.0_wp/3.0_wp,  1.0_wp/3.0_wp,  1.0_wp/3.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &   ! p
      1.0_wp,        -0.5_wp,        -0.5_wp,        0.0_wp, 0.0_wp, 0.0_wp, &   ! q
      0.0_wp,         1.0_wp,        -1.0_wp,        0.0_wp, 0.0_wp, 0.0_wp, &   ! z
      0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], [6, 6]))

   real(wp), parameter :: ROSCOE_EPS(6,6) = transpose(reshape([ &
      1.0_wp,          1.0_wp,          1.0_wp,         0.0_wp, 0.0_wp, 0.0_wp, &   ! eps_v
      2.0_wp/3.0_wp,  -1.0_wp/3.0_wp,  -1.0_wp/3.0_wp,  0.0_wp, 0.0_wp, 0.0_wp, &   ! eps_q
      0.0_wp,          0.5_wp,         -0.5_wp,         0.0_wp, 0.0_wp, 0.0_wp, &   ! eps_z
      0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], [6, 6]))

   real(wp), parameter :: ISOMORPHIC_SIG(6,6) = transpose(reshape([ &
      1.0_wp/R3,   1.0_wp/R3,        1.0_wp/R3,        0.0_wp, 0.0_wp, 0.0_wp, &   ! P
      R23,        -0.5_wp*R23,      -0.5_wp*R23,       0.0_wp, 0.0_wp, 0.0_wp, &   ! Q
      0.0_wp,      1.0_wp/R2,       -1.0_wp/R2,        0.0_wp, 0.0_wp, 0.0_wp, &   ! Z
      0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], [6, 6]))
   real(wp), parameter :: ISOMORPHIC_EPS(6,6) = ISOMORPHIC_SIG

   real(wp), parameter :: RENDULIC_SIG(6,6) = transpose(reshape([ &
      1.0_wp,  0.0_wp,      0.0_wp,     0.0_wp, 0.0_wp, 0.0_wp, &
      0.0_wp,  1.0_wp/R2,   1.0_wp/R2,  0.0_wp, 0.0_wp, 0.0_wp, &
      0.0_wp,  1.0_wp/R2,  -1.0_wp/R2,  0.0_wp, 0.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
      0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], [6, 6]))
   real(wp), parameter :: RENDULIC_EPS(6,6) = RENDULIC_SIG

contains

   pure real(wp) function calc_q_triax(sig)
      !! Signed triaxial deviator stress (Roscoe): q = s1 - (s2 + s3)/2 (= s1 - s3 in triaxial
      !! conditions), negative in triaxial compression. Not the same as calc_q_inv in
      !! mod_stress_invariants, which is the magnitude sqrt(3 J2) >= 0; the two agree in size
      !! in triaxial conditions.
      real(wp), intent(in) :: sig(6)
      calc_q_triax = dot_product(ROSCOE_SIG(2,:), sig)
   end function calc_q_triax

   pure real(wp) function calc_eps_q_triax(eps)
      !! Signed triaxial deviator strain (Roscoe): eps_q = 2/3 (e1 - (e2 + e3)/2), work
      !! conjugate to calc_q_triax. calc_eps_q_inv in mod_strain_invariants is a magnitude (>= 0).
      real(wp), intent(in) :: eps(6)
      calc_eps_q_triax = dot_product(ROSCOE_EPS(2,:), eps)
   end function calc_eps_q_triax

end module mod_stress_spaces
