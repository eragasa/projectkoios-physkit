"""Unit-aware one-dimensional particle-in-a-box model.

The represented ``[0, L]`` model and parameter invariants are adapted from
``ksdft2effmass/analysis/model_systems/particle_in_box/model.py`` at commit
``7bd913151f7e61ed2bdba593df920be36573b502``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Self

import numpy as np

from projectkoios.physkit.qm.models.model1d import BaseQuantumModel1D
from projectkoios.physkit.units import (
    ModelSystemUnitConverter,
    PhysicalUnit,
    ScalarQuantity,
    UnitSystem,
)


@dataclass(frozen=True, slots=True, kw_only=True)
class Piab1D(BaseQuantumModel1D):
    """Define a homogeneous-Dirichlet box on ``[0, length]``.

    Construction is keyword-only. With the primary constructor, ``length`` and
    ``mass`` are numerical values already expressed in ``unit_system``. Use
    :meth:`from_quantities` when physical inputs carry their own units. The
    working system supplies the represented energy unit and reduced Planck's
    constant in either case.
    """

    length: float
    mass: float
    unit_system: UnitSystem

    def __post_init__(self) -> None:
        """Check each one-dimensional box-model argument."""
        self._check_arg_length()
        self._check_arg_mass()
        self._check_arg_unit_system()

    @classmethod
    def from_quantities(
        cls,
        *,
        length: ScalarQuantity,
        mass: ScalarQuantity,
        unit_system: UnitSystem,
    ) -> Self:
        """Construct a physical box in a selected working unit system.

        Parameters
        ----------
        length
            Positive physical interval length, in any compatible length unit.
        mass
            Positive particle mass, in any compatible mass unit (not molar mass).
        unit_system
            Working unit system for the model and its solvers. It specifies the
            internal length, mass, action, and energy units, not the input units.

        Returns
        -------
        Piab1D
            The box with length and mass converted to the working system. The
            input quantities are not changed.

        Raises
        ------
        TypeError
            An input is not its declared quantity or unit-system type.
        ValueError
            An input is unitless or dimensionally incompatible, a converted
            magnitude is nonfinite or nonpositive, or the working system is
            nondimensional.

        Notes
        -----
        Conversion uses the existing binary64 quantity converter. This changes
        the units of the same model, up to rounding; it does not define a scale
        for nondimensionalization. Supply magnitudes already expressed in the
        selected system through the primary constructor instead.
        """
        if not isinstance(length, ScalarQuantity):
            raise TypeError("length must be ScalarQuantity")
        if not isinstance(mass, ScalarQuantity):
            raise TypeError("mass must be ScalarQuantity")
        if type(unit_system) is not UnitSystem:
            raise TypeError("unit_system must be UnitSystem")
        if unit_system is UnitSystem.NONDIMENSIONAL:
            raise ValueError("from_quantities requires a physical working unit system")
        if not isinstance(length.unit, PhysicalUnit):
            raise ValueError("length must carry a physical unit")
        if not isinstance(mass.unit, PhysicalUnit):
            raise ValueError("mass must carry a physical unit")

        selected_length = ModelSystemUnitConverter.convert_scalar(
            length, unit_system.length_unit
        )
        selected_mass = ModelSystemUnitConverter.convert_scalar(
            mass, unit_system.mass_unit
        )
        return cls(
            length=selected_length.magnitude,
            mass=selected_mass.magnitude,
            unit_system=unit_system,
        )

    def _check_arg_length(self) -> None:
        """Require a finite positive built-in floating-point box length."""
        if type(self.length) is not float:
            raise TypeError("length must be a built-in float")
        if not np.isfinite(self.length) or self.length <= 0.0:
            raise ValueError("length must be finite and positive")

    def _check_arg_mass(self) -> None:
        """Require a finite positive built-in floating-point particle mass."""
        if type(self.mass) is not float:
            raise TypeError("mass must be a built-in float")
        if not np.isfinite(self.mass) or self.mass <= 0.0:
            raise ValueError("mass must be finite and positive")

    def _check_arg_unit_system(self) -> None:
        """Require the coherent unit system used by every model parameter."""
        if type(self.unit_system) is not UnitSystem:
            raise TypeError("unit_system must be UnitSystem")

    @property
    def length_quantity(self) -> ScalarQuantity:
        """Return the box length in the selected numerical scale."""
        return ScalarQuantity(
            magnitude=self.length,
            unit=self.unit_system.length_unit,
        )

    @property
    def mass_quantity(self) -> ScalarQuantity:
        """Return the particle mass in the selected numerical scale."""
        return ScalarQuantity(
            magnitude=self.mass,
            unit=self.unit_system.mass_unit,
        )

    @property
    def hbar_quantity(self) -> ScalarQuantity:
        """Return reduced Planck's constant in the selected action unit."""
        return self.unit_system.hbar
