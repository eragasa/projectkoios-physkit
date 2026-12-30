# Package `projectkoios.physkit.qm.piab1d`

## Current responsibility

This package owns the one-dimensional homogeneous-Dirichlet particle-in-a-box
model and its analytical and finite-difference time-independent and
time-dependent solution families. Maintained PIAB1D constructors and numerical
action inputs are keyword-only.

## Physical inputs and selected numerical scale

Use `Piab1D.from_quantities` to describe a physical box independently of the system in which the solver works. The factory checks the length and particle-mass dimensions, converts both into the selected `UnitSystem`, and constructs the same `Piab1D` model as the primary constructor. For example, this is a one-bohr box with one electron mass, represented in SI:

```python
from projectkoios.physkit.qm.piab1d.base import Piab1D
from projectkoios.physkit.units import PhysicalUnit, ScalarQuantity, UnitSystem

box = Piab1D.from_quantities(
    length=ScalarQuantity(magnitude=1.0, unit=PhysicalUnit("bohr")),
    mass=ScalarQuantity(magnitude=1.0, unit=PhysicalUnit("electron_mass")),
    unit_system=UnitSystem.SI,
)
```

Select `UnitSystem.ATOMIC` instead to represent the same physical inputs in bohr and electron masses, with energy results in hartrees. The system continues to supply reduced Planck's constant and the output units. These are ordinary numerical unit conversions, not a proof that every scaled solver result is bitwise identical. The factory does not accept `Unitless` inputs or a nondimensional working system: a physical-to-nondimensional map needs reference scales. The existing `Piab1D(length=..., mass=..., unit_system=...)` constructor remains the path for magnitudes already in the selected system, including explicitly nondimensional models.

## Navigation

- [Package `tise_fd`](tise_fd/index.md)
- [Package `tdse_analytical`](tdse_analytical/index.md)
- [Parent package](../index.md)

## Local mapping

- Code: `src/python/projectkoios/physkit/qm/piab1d/`
- Tests: `tests/projectkoios/physkit/qm/piab1d/`, including [physical-input factory checks](../../../../../../tests/projectkoios/physkit/qm/piab1d/base/test__Piab1D__from_quantities.py).
