# BinaryBH4dST

Binary black holes in shift-symmetric 4-derivative scalar-tensor gravity
(Einstein-scalar-Gauss-Bonnet), ported from
`GRChombo/Examples/BinaryBH4dST/` of GRFolres to GRTeclyn.

Evolved variables: the CCZ4 variables plus the scalar field `phi` and its
conjugate momentum `Pi` (`StateVariables.hpp`).

Diagnostics (AMReX derived records, computed on demand for plotfiles /
extraction):

| record             | components                             | class |
|--------------------|----------------------------------------|-------|
| `constraints`      | `Ham`, `Mom1`, `Mom2`, `Mom3`          | `ModifiedGravityConstraints` |
| `Weyl4`            | `Weyl4_Re`, `Weyl4_Im`                | `ModifiedGravityWeyl4` |
| `rho_diagnostics`  | `rho_phi`, `rho_g2`, `rho_g3`, `rho_GB` | `RhoDiagnostics` |

## Building and running

Run the commands below from the `BinaryBH4dST` example directory. Replace
`<comp>` with the build configuration suffix (for example, `gnu`).

For the default build using superposed boosted black holes:

```bash
make -j
./BinaryBH4dST3d.<comp>.ex params_boosted.txt
```

`params_boosted.txt` reads the shared settings from `params.txt` and adds the
masses, offsets and momenta required by the boosted initial-data routine.

For the TwoPunctures build (requires GSL):

```bash
make -j USE_TWOPUNCTURES=TRUE TWOPUNCTURES_HOME=/path/to/TwoPunctures
./BinaryBH4dST3d.<comp>.TwoPunctures.ex params.txt
```

## Not yet ported

- Constraint-norm output (`calculate_constraint_norms`) — needs an
  `AMRReductions` equivalent in GRTeclyn.
- Apparent-horizon finder (`AH_*` parameters).

Use `KerrBH4dST/` for a fixed-grid single-BH 4dST example.
