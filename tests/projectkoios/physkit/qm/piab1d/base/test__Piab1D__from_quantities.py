"""Verify physical-quantity admission and selected units for the PIAB1D model.

The fixtures exercise software and finite-matrix behavior without establishing
continuum accuracy or certifying external conversion arithmetic.
"""

import numpy as np
import pytest

from projectkoios.physkit.qm.piab1d.base import Piab1D
from projectkoios.physkit.qm.piab1d.tise_fd import Piab1dTiseFdSolver
from projectkoios.physkit.units import (
    PhysicalUnit,
    ScalarQuantity,
    Unitless,
    UnitSystem,
)

# Exact metric-prefix reference values, written independently of the converter.
SI_WORKING_SCALE = UnitSystem.SI
LENGTH_CENTIMETERS = ScalarQuantity(magnitude=3.25, unit=PhysicalUnit("centimeter"))
MASS_GRAMS = ScalarQuantity(magnitude=2.5, unit=PhysicalUnit("gram"))
EXPECTED_LENGTH_SI = ScalarQuantity(magnitude=0.0325, unit=PhysicalUnit("meter"))
EXPECTED_MASS_SI = ScalarQuantity(magnitude=0.0025, unit=PhysicalUnit("kilogram"))
METRIC_RELATIVE_TOLERANCE = 2e-16
NO_ABSOLUTE_TOLERANCE = 0.0

# Homogeneous Dirichlet control: L = one bohr, m = one electron mass, h = L/4.
BOX_LENGTH = ScalarQuantity(magnitude=1.0, unit=PhysicalUnit("bohr"))
BOX_MASS = ScalarQuantity(magnitude=1.0, unit=PhysicalUnit("electron_mass"))
ATOMIC_WORKING_SCALE = UnitSystem.ATOMIC
METAL_WORKING_SCALE = UnitSystem.METAL
INTERIOR_POINTS = 3
EXPECTED_ATOMIC_GRID_UNIT = PhysicalUnit("bohr")
EXPECTED_METAL_GRID_UNIT = PhysicalUnit("angstrom")
EXPECTED_ATOMIC_ENERGY_UNIT = PhysicalUnit("hartree")
EXPECTED_METAL_ENERGY_UNIT = PhysicalUnit("electron_volt")
# In Hartree: diagonal h^-2, adjacent -h^-2/2, zero elsewhere.
DIAGONAL_HARTREE = 16.0
NEIGHBOR_HARTREE = -8.0
OFF_SUPPORT_HARTREE = 0.0
EXPECTED_ATOMIC_STENCIL = (
    (DIAGONAL_HARTREE, NEIGHBOR_HARTREE, OFF_SUPPORT_HARTREE),
    (NEIGHBOR_HARTREE, DIAGONAL_HARTREE, NEIGHBOR_HARTREE),
    (OFF_SUPPORT_HARTREE, NEIGHBOR_HARTREE, DIAGONAL_HARTREE),
)
# Independently rounded Hartree in eV, not a call to the converter under test.
ELECTRON_VOLTS_PER_HARTREE = 27.211386245988
EXPECTED_METAL_STENCIL = tuple(
    tuple(entry * ELECTRON_VOLTS_PER_HARTREE for entry in row)
    for row in EXPECTED_ATOMIC_STENCIL
)
ATOMIC_STENCIL_RELATIVE_TOLERANCE = 2e-15
# Allow rounded physical constants in the metal-scale route, not changes of model.
METAL_STENCIL_RELATIVE_TOLERANCE = 2e-8

# Inputs deliberately outside the physical factory's contract.
WRONG_LENGTH_DIMENSION = ScalarQuantity(magnitude=1.0, unit=PhysicalUnit("second"))
WRONG_MASS_DIMENSION = ScalarQuantity(magnitude=1.0, unit=PhysicalUnit("meter"))
MOLAR_MASS = ScalarQuantity(magnitude=1.0, unit=PhysicalUnit("gram / mole"))
DIMENSIONLESS_MAGNITUDE = ScalarQuantity(magnitude=1.0, unit=Unitless())
ZERO_LENGTH = ScalarQuantity(magnitude=0.0, unit=PhysicalUnit("centimeter"))
NEGATIVE_MASS = ScalarQuantity(magnitude=-2.0, unit=PhysicalUnit("gram"))
BARE_MAGNITUDE = 1.0
UNTYPED_SYSTEM_LABEL = "si"
NO_REFERENCE_SCALE = UnitSystem.NONDIMENSIONAL
EXPECTED_INCOMPATIBLE_DIMENSIONS = "dimensionally incompatible"
EXPECTED_MISSING_PHYSICAL_SCALE = "physical working unit system"
EXPECTED_UNTYPED_LENGTH = "length must be ScalarQuantity"
EXPECTED_UNTYPED_MASS = "mass must be ScalarQuantity"
EXPECTED_UNTYPED_SYSTEM = "unit_system must be UnitSystem"


class TestPiab1DFromQuantities:
    """Own the physical-input factory without changing direct construction."""

    def test__from_quantities__independent_metric_scales__converts_to_si(self) -> None:
        """Use exact metric prefixes as an oracle for independently scaled inputs."""
        model = Piab1D.from_quantities(
            length=LENGTH_CENTIMETERS, mass=MASS_GRAMS, unit_system=SI_WORKING_SCALE
        )

        assert model.unit_system is SI_WORKING_SCALE
        assert model.length_quantity.unit == EXPECTED_LENGTH_SI.unit
        assert model.mass_quantity.unit == EXPECTED_MASS_SI.unit
        assert model.length_quantity.magnitude == pytest.approx(
            EXPECTED_LENGTH_SI.magnitude,
            rel=METRIC_RELATIVE_TOLERANCE,
            abs=NO_ABSOLUTE_TOLERANCE,
        )
        assert model.mass_quantity.magnitude == pytest.approx(
            EXPECTED_MASS_SI.magnitude,
            rel=METRIC_RELATIVE_TOLERANCE,
            abs=NO_ABSOLUTE_TOLERANCE,
        )

    def test__from_quantities__same_box__retains_selected_energy_scale(self) -> None:
        """Compare both representations to the predeclared three-node stencil."""
        atomic = Piab1D.from_quantities(
            length=BOX_LENGTH, mass=BOX_MASS, unit_system=ATOMIC_WORKING_SCALE
        )
        metal = Piab1D.from_quantities(
            length=BOX_LENGTH, mass=BOX_MASS, unit_system=METAL_WORKING_SCALE
        )
        atomic_solution = Piab1dTiseFdSolver(model=atomic).solve(
            interior_points=INTERIOR_POINTS
        )
        metal_solution = Piab1dTiseFdSolver(model=metal).solve(
            interior_points=INTERIOR_POINTS
        )

        assert atomic_solution.grid_spacing.unit == EXPECTED_ATOMIC_GRID_UNIT
        assert metal_solution.grid_spacing.unit == EXPECTED_METAL_GRID_UNIT
        assert atomic_solution.hamiltonian.unit == EXPECTED_ATOMIC_ENERGY_UNIT
        assert metal_solution.hamiltonian.unit == EXPECTED_METAL_ENERGY_UNIT
        np.testing.assert_allclose(
            actual=atomic_solution.hamiltonian.to_dense().magnitude,
            desired=EXPECTED_ATOMIC_STENCIL,
            rtol=ATOMIC_STENCIL_RELATIVE_TOLERANCE,
            atol=NO_ABSOLUTE_TOLERANCE,
        )
        np.testing.assert_allclose(
            actual=metal_solution.hamiltonian.to_dense().magnitude,
            desired=EXPECTED_METAL_STENCIL,
            rtol=METAL_STENCIL_RELATIVE_TOLERANCE,
            atol=NO_ABSOLUTE_TOLERANCE,
        )

    @pytest.mark.parametrize(
        ("length", "mass"),
        [
            pytest.param(WRONG_LENGTH_DIMENSION, BOX_MASS, id="time-for-length"),
            pytest.param(BOX_LENGTH, WRONG_MASS_DIMENSION, id="length-for-mass"),
            pytest.param(BOX_LENGTH, MOLAR_MASS, id="molar-for-particle-mass"),
        ],
    )
    def test__from_quantities__wrong_physical_dimension__rejects(
        self, *, length: ScalarQuantity, mass: ScalarQuantity
    ) -> None:
        """The selected system cannot reinterpret incompatible physical dimensions.

        Parameters
        ----------
        length
            Candidate physical length; it may instead have time dimensions.
        mass
            Candidate particle mass; it may instead have length or molar units.
        """
        with pytest.raises(ValueError, match=EXPECTED_INCOMPATIBLE_DIMENSIONS):
            Piab1D.from_quantities(
                length=length, mass=mass, unit_system=SI_WORKING_SCALE
            )

    @pytest.mark.parametrize(
        ("length", "mass", "expected_rejection"),
        [
            pytest.param(
                DIMENSIONLESS_MAGNITUDE,
                BOX_MASS,
                "length must carry a physical unit",
                id="unitless-length",
            ),
            pytest.param(
                BOX_LENGTH,
                DIMENSIONLESS_MAGNITUDE,
                "mass must carry a physical unit",
                id="unitless-mass",
            ),
        ],
    )
    def test__from_quantities__dimensionless_input__rejects(
        self, *, length: ScalarQuantity, mass: ScalarQuantity, expected_rejection: str
    ) -> None:
        """An unscaled input cannot stand for a physical length or particle mass.

        Parameters
        ----------
        length
            Candidate length, with or without a physical unit.
        mass
            Candidate particle mass, with or without a physical unit.
        expected_rejection
            Expected error identifying the specific dimensionless input.
        """
        with pytest.raises(ValueError, match=expected_rejection):
            Piab1D.from_quantities(
                length=length, mass=mass, unit_system=SI_WORKING_SCALE
            )

    def test__from_quantities__missing_scale__rejects_nondimensional(self) -> None:
        """Reject dropping physical units in the absence of a reference scale."""
        with pytest.raises(ValueError, match=EXPECTED_MISSING_PHYSICAL_SCALE):
            Piab1D.from_quantities(
                length=BOX_LENGTH, mass=BOX_MASS, unit_system=NO_REFERENCE_SCALE
            )

    @pytest.mark.parametrize(
        ("length", "mass", "expected_rejection"),
        [
            pytest.param(
                ZERO_LENGTH,
                BOX_MASS,
                "length must be finite and positive",
                id="zero-length",
            ),
            pytest.param(
                BOX_LENGTH,
                NEGATIVE_MASS,
                "mass must be finite and positive",
                id="negative-mass",
            ),
        ],
    )
    def test__from_quantities__outside_primary_invariants__rejects(
        self, *, length: ScalarQuantity, mass: ScalarQuantity, expected_rejection: str
    ) -> None:
        """The factory retains positivity requirements of the ordinary model.

        Parameters
        ----------
        length
            Physical length quantity, possibly with zero magnitude.
        mass
            Particle mass quantity, possibly with negative magnitude.
        expected_rejection
            Expected error identifying the model invariant that rejects the input.
        """
        with pytest.raises(ValueError, match=expected_rejection):
            Piab1D.from_quantities(
                length=length, mass=mass, unit_system=SI_WORKING_SCALE
            )

    def test__from_quantities__bare_length__does_not_guess_units(self) -> None:
        """A bare length is not accepted by the physical-quantity factory."""
        with pytest.raises(TypeError, match=EXPECTED_UNTYPED_LENGTH):
            Piab1D.from_quantities(
                length=BARE_MAGNITUDE,  # type: ignore[arg-type]
                mass=BOX_MASS,
                unit_system=SI_WORKING_SCALE,
            )

    def test__from_quantities__bare_mass__does_not_guess_units(self) -> None:
        """Reject a mass without its mandatory physical unit at this boundary."""
        with pytest.raises(TypeError, match=EXPECTED_UNTYPED_MASS):
            Piab1D.from_quantities(
                length=BOX_LENGTH,
                mass=BARE_MAGNITUDE,  # type: ignore[arg-type]
                unit_system=SI_WORKING_SCALE,
            )

    def test__from_quantities__untyped_scale_label__rejects(self) -> None:
        """Do not silently interpret arbitrary labels as working unit systems."""
        with pytest.raises(TypeError, match=EXPECTED_UNTYPED_SYSTEM):
            Piab1D.from_quantities(
                length=BOX_LENGTH,
                mass=BOX_MASS,
                unit_system=UNTYPED_SYSTEM_LABEL,  # type: ignore[arg-type]
            )
