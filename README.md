# csm-tensors

Stress and strain tensor functions in Voigt notation, shared by the CriticalSoilModels
libraries ([critical-soil-models](https://github.com/CriticalSoilModels/critical-soil-models),
element-driver, fumat), so that each quantity is defined once.

Contents:
- `mod_csm_kinds`: working precision `wp` for all the libraries.
- `mod_stress_invariants`, `mod_strain_invariants`: p, J2, q = sqrt(3 J2), J3, Lode angle,
  eps_v, eps_q, and their derivatives (`mod_stress_invar_deriv`, `mod_strain_invar_deriv`).
- `mod_stress_plane`: mean, half difference and largest shear in the 1-2 plane (Mohr's circle).
- `mod_tensor_rotation`: turning a stress with the material, in 3D and in the plane.
- `mod_invariant_histories`: the same quantities for a whole history, `sig(6, n)` -> `p(n)`.
- `mod_stress_spaces`: Roscoe, isomorphic, and Rendulic spaces, and the signed triaxial q and eps_q.
- `mod_voigt_utils`, `mod_voigt_conventions`: Voigt helpers and solver component orders.
- `mod_elastic_utils`: conversions between elastic constants and the isotropic elastic stiffness.

Conventions (as in critical-soil-models):
- Voigt order `[11, 22, 33, 12, 13, 23]`, engineering shear strain (gamma = 2 eps).
- Tension positive, compression negative, for stress and strain.

The code was moved here from critical-soil-models and element-driver on 2026-09-30; see their
histories for earlier changes.

## Building

```
pixi run test             # LFortran, a development build: see scripts/activate.sh
pixi run test-gfortran
```

[pixi](https://pixi.sh) installs the tools.

Tested with gfortran and LFortran. LFortran needs `--realloc-lhs-arrays` when this library is built on its own.
