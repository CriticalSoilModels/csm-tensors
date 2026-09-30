#import "template.typ": *
#import "tags.typ": *

= Purpose <sec-purpose>

`csm-tensors` holds the stress and strain tensor functions that the CriticalSoilModels libraries
share, so that each quantity is defined, tested, and fixed in one place. Its consumers are
`critical-soil-models` (models and integrators), `element-driver` (load-step constraint rows, exit
conditions), and `fumat` (post-processing and plots). Before this library existed,
`element-driver` carried its own copies of $p$ and $epsilon_v$ (`fumat` decision F10).

It depends only on `stdlib`. Everything in it is pure continuum mechanics (T1).

= Conventions <sec-conventions>

- *Voigt order* $(11, 22, 33, 12, 13, 23)$ for stress and strain, the Abaqus order. Solver orders
  are translated only at the solver boundary (`mod_voigt_conventions`).
- *Engineering shear strain*: `eps(4:6)` holds $gamma_(i j) = 2 epsilon_(i j)$. So $bold(sigma) dot bold(epsilon)$ is
  the work per unit volume, and strain norms halve the squared shear terms
  (`calc_two_norm_tensor_strain`).
- *Signs*: tension positive, compression negative, for every stress and strain quantity (D16).
  In triaxial compression $p$, $epsilon_v$, and the signed triaxial $q$ and $epsilon_q$ are negative. The
  invariant $q = sqrt(3 J_2)$ and $epsilon_q$ are magnitudes, $>= 0$.
- *Precision*: `wp` from `mod_csm_kinds` (double). `element-driver` re-exports it and `fumat` will use
  it, so all the libraries change precision together.

= Contents and formulas <sec-contents>

#table(
  columns: (auto, 1fr),
  table.header([*Module*], [*Contents*]),
  [`mod_stress_invariants`], [
    $p = tr(bold(sigma))\/3$, $bold(s) = bold(sigma) - p bold(I)$ (`calc_dev_stress`),
    $J_2 = 1/2 bold(s) : bold(s)$, $q = sqrt(3 J_2)$, $J = q\/sqrt(3) = sqrt(J_2)$, $J_3 = det bold(s)$,
    Lode angle $theta = -1/3 arcsin((3 sqrt(3))/2 J_3 / J_2^(3\/2)) in [-pi\/6, pi\/6]$, as in Abbo and
    Sloan (1995): $theta = +pi\/6$ in triaxial compression, $-pi\/6$ in triaxial extension (tension positive).
    `calc_sig_inv(sig, p, q, lode_angle)` gives all three.],
  [`mod_stress_invar_deriv`], [$partial p\/partial bold(sigma)$, $partial q\/partial bold(sigma)$, $partial J_2\/partial bold(sigma)$,
    $partial J\/partial bold(sigma)$, $partial J_3\/partial bold(sigma)$, $partial theta\/partial bold(sigma)$. Tested
    against reference implementations in `test/mod_stress_invar_refs.f90`.],
  [`mod_strain_invariants`], [$epsilon_v = tr(bold(epsilon))$, $bold(e) = bold(epsilon) - epsilon_v/3 bold(I)$,
    $epsilon_q = sqrt(2\/3) norm(bold(e))$ (shear terms halved in the norm). `calc_eps_inv(eps, eps_v, eps_q)`.],
  [`mod_strain_invar_deriv`], [$partial epsilon_q\/partial bold(epsilon)$.],
  [`mod_stress_spaces`], [Constant $6 times 6$ maps from Cartesian stress to the Roscoe, isomorphic, and
    Rendulic variables, $overline(bold(sigma)) = bold(M) bold(sigma)$, and to the work-conjugate strains,
    $overline(bold(epsilon)) = bold(M)^(-T) bold(epsilon)$. Signed triaxial
    $q = sigma_1 - (sigma_2 + sigma_3)\/2$ (`calc_q_triax`) and
    $epsilon_q = 2/3 (epsilon_1 - (epsilon_2 + epsilon_3)\/2)$ (`calc_eps_q_triax`).],
  [`mod_invariant_histories`], [The above for a whole history, one column per state:
    `calc_p_history(sig)` for `sig(6, n)` returns `p(n)`; likewise `calc_q_history`,
    `calc_lode_history`, `calc_eps_vol_history`, `calc_eps_q_history`, `calc_q_triax_history`,
    `calc_eps_q_triax_history` (T5).],
  [`mod_voigt_utils`], [Deviator, tensor norms (stress and engineering-strain forms), Voigt--matrix
    conversion, $bold(s) dot bold(s)$ as a Voigt vector (`calc_voigt_square`), inner product.],
  [`mod_voigt_conventions`], [Solver orders (e.g. Anura3D swaps 13 and 23), problem types (3D, plane
    strain, axisymmetric, plane stress) with `inflate`/`deflate` between solver and 6-component vectors,
    and reordering of stiffness matrices.],
  [`mod_elastic_utils`], [$K(G, nu)$, $G(E, nu)$, $nu(G, K)$, and the isotropic elastic stiffness
    `calc_stiffness_GK(G, K)` (T1).],
  [`mod_csm_kinds`], [`wp` (double) and `sp`.],
)

= Decisions <sec-decisions>

Discussed 2026-09-30.

#table(
  columns: (auto, 1fr, auto),
  table.header([*\#*], [*Decision*], [*Status*]),
  [T1], [*Scope.* Pure tensor and continuum mechanics: invariants, their derivatives, Voigt helpers and
    conventions, stress spaces, and isotropic elastic conversions with the constant elastic stiffness.
    Nothing model specific: yield functions, plastic potentials, hardening laws, and non-linear or
    anisotropic elasticity stay in `critical-soil-models`. Elastic conversions are here so that `fumat`
    can use them without depending on `critical-soil-models` (F1).], [#resolved],
  [T2], [*Module names unchanged* from `critical-soil-models` (`mod_stress_invariants`,
    `mod_voigt_utils`, ...), so no `use` statement there changed in the move. The names are generic and
    could clash with another library's in the same build. A prefix can be added later if that happens.],
    [#resolved],
  [T3], [*Conventions* as in @sec-conventions, the same as `critical-soil-models` and `element-driver`
    (D16; `fumat` F3, F5).], [#resolved],
  [T4], [*Dependencies point inwards.* `csm-tensors` depends only on `stdlib`; `critical-soil-models`,
    `element-driver`, and `fumat` depend on it. It never uses any of them.], [#resolved],
  [T5], [*History versions are separate names*, not generic interfaces on the single-state functions.
    The single-state functions follow a computation chain (`calc_q_inv` takes $J_2$, not
    $bold(sigma)$), so a rank-2 overload with the same name would take different arguments.],
    [#resolved],
  [T6], [*Toolchain* as in the other repositories: fpm, gfortran only (D13), `stdlib` from the
    `stdlib-fpm` branch (a root project's `stdlib` overrides it), `test-drive`, and notes in Typst with
    the compile hook.], [#resolved],
)

= Known issues <sec-issues>

#table(
  columns: (auto, 1fr, auto),
  table.header([*\#*], [*Issue*], [*Tag*]),
  [K1], [*Lode angle sign in the docstring.* `calc_lode_inv` said $theta = -pi\/6$ is triaxial compression,
    the Potts and Zdravković statement for compression-positive data. With tension-positive data (T3) the
    code gives $theta = +pi\/6$ for $bold(sigma) = (-300, -100, -100)$ (triaxial compression) and $-pi\/6$
    for $(-100, -300, -300)$ (extension). The formula is right: it is Abbo and Sloan's (1995), which is
    tension positive with triaxial compression at $+30 degree$. With it, the MCSS $K(theta)$ in
    `critical-soil-models` reproduces exact Mohr--Coulomb in compression, extension, and a general state,
    and the MCSR `Get_M` gives $M = M_"tc"$ at $theta = +pi\/6$. Fixed the docstring and
    `test_lode_angle`, which used compression-positive data under swapped labels (2026-09-30).],
    [#resolved],
  [K2], [`calc_eps_q_inv` carried "TODO: verify invariant definition against reference". The
    definition $sqrt(2\/3) norm(bold(e))$ is correct and is already checked
    against a value and an independent formula in `test_strain_invariants_suite`. TODO removed
    (2026-09-30).], [#resolved],
  [K3], [`calc_lode_inv` returns $theta = pi\/6$ for a hydrostatic state ($J_2 = 0$), where $theta$ is
    undefined. A choice, but undocumented.], [#open-tag],
  [K4], [Not on GitHub yet. `critical-soil-models` and `element-driver` use it as a path dependency
    (`../csm-tensors`), so a fresh clone of either will not build until
    `CriticalSoilModels/csm-tensors` exists and they point to it.], [#blocker],
  [K5], [`mod_voigt_conventions` and `mod_elastic_utils` have no tests. The conventions functions are
    not `pure`.], [#debt],
  [K6], [The test helpers `tensor_value_check.f90` and `tensor_NaN_check.f90` are copied in both
    `critical-soil-models/test` and `test/` here.], [#debt],
)

= Origin <sec-origin>

Created 2026-09-30 as `fumat` milestone 0 (F10). Git history was not carried over; the earlier history
is in `critical-soil-models` before this change and `element-driver` commit `0cbb300`.

#table(
  columns: (auto, 1fr),
  table.header([*From*], [*Moved here*]),
  [`critical-soil-models` (commit `09420eb`)], [`src/csm_kinds.f90`, `src/invariants/` (4 files),
    `src/utils/voigt_utils.f90`, `src/utils/elastic_utils.f90`, `src/conventions/voigt_conventions.f90`;
    13 tests with `mod_stress_invar_refs`, `mod_strain_invar_refs`, and the two value-check helpers.],
  [`element-driver` (commit `0cbb300`)], [`src/core/ed_stress_spaces.f90` as `mod_stress_spaces`, without
    its duplicates of `calc_p_inv` and `calc_eps_vol_inv`; 2 tests.],
  [new], [`mod_invariant_histories` with 3 tests.],
)

After the move: 18 tests here, 34 in `critical-soil-models` (was 47), and 34 in `element-driver` (was
36), all passing. The `element-driver` example plots are byte-identical to those from before.

= Change log <sec-log>

/ 2026-09-30: Repository created from `critical-soil-models` and `element-driver` (@sec-origin);
  `mod_invariant_histories` added. 18 tests pass. Notes started with decisions T1--T6 and known
  issues K1--K6.
/ 2026-09-30: K1 resolved. The Lode angle formula is kept (Abbo and Sloan, tension positive);
  the `calc_lode_inv` docstring and `test_lode_angle` now use the tension-positive signs. K2 resolved:
  the $epsilon_q$ definition is correct; its TODO is removed.
