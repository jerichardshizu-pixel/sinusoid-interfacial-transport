# Interfacial transport model of the fenestrated liver sinusoid

Source code for "A validated interfacial transport model of the fenestrated liver sinusoid: from size-dependent solute exchange to fenestration repair".

- `udf/wall_dipole.c`, `udf/wall_dipole.h`: Ansys Fluent user-defined functions.
- `scripts/fenestration_table.py`: open-area fraction of each wall facet, Eq. (1).

Zone IDs and parameter values are those of Sinusoid 1.

## Requirements

Ansys Fluent 2024 R1; Python 3 with NumPy, SciPy, PyYAML.

## Fluent setup

- UDS: 0 pO2, 1 bound O2 (lumen only), 2 hematocrit (lumen only), 3 FA (tissue only), 4 VLDL. UDM: 9.
- Main outlet gauge pressure: p_CV.
- Hooks:

  | Function | Hook |
  |---|---|
  | `blood_viscosity` | viscosity |
  | `dipole_mass_source`, `dipole_x/y/z_mom_source` | mass and momentum sources, both zones |
  | `side_outlet_pressure` | side-outlet pressure |
  | `uds_flux`, `uds_diffusivity` | UDS flux and diffusivity |
  | `lumen_po2_source`, `lumen_b_source`, `hct_source` | lumen UDS 0, 1, 2 sources |
  | `tissue_po2_source`, `tissue_fa_source` | tissue UDS 0, 3 sources |
  | `vldl_source` | UDS 4 source, both zones |

- Runtime parameters (rp-variables), read by `init_flow`, `load_phi` and `init_solutes`; re-run the function concerned after a change:

  | Parameter | Meaning |
  |---|---|
  | `wd/fen-d` | fenestral diameter d [m] |
  | `wd/phi-table` | φ_face table |
  | `wd/pm-o2` | wall-matrix O2 permeability P_m [m/s] |
  | `wd/k-i` | K_i |
  | `wd/jv-relax` | under-relaxation factor of J_v |
  | `wd/tissue-src` | tissue-side dipole sources on (1) or off (0) |

## Procedure

1. `init_geometry`, `init_flow`, `load_phi`, `init_solutes`.
2. Flow: with `wd/tissue-src` = 0, repeat `update_p_tis`, `update_jv` and iterations until `check_jv` converges; then set `wd/tissue-src` = 1 and `wd/jv-relax` = 1, run `init_flow`, `update_p_tis` and `update_jv`, and solve the tissue flow.
3. Solutes on the frozen flow field; then `compute_tg`.

## License

MIT
