"""TEAM36: one readable problem script, from geometry to plots.

Run from the repository root (Python 3.10+):
    python -u examples/team36/team36.py
    python -u examples/team36/team36.py --end 0.4 --output results/team36-smoke
    python -u examples/team36/team36.py --resume
    python -u examples/team36/team36.py --export-only --output results/team36-single-250s
    python -u examples/team36/team36.py --mesh-preview results/team36-one-steel-250s --output results/team36-mesh-preview
    python -u examples/team36/team36.py --mesh-study --output results/team36-mesh-study
    python -u examples/team36/team36.py --mesh-profile narrow --output results/team36-narrow
    python -u examples/team36/team36.py --mesh-profile lean --end 250 --output results/team36-lean-250s

Install the normal library dependencies with: pip install -e .
Optional memory/BLAS reporting: pip install psutil threadpoolctl

This file defines the TEAM36 materials, geometry, material-owned mesh
policies, fixed thermal grid, conservative handshake, moving EM mesh,
nonlinear solves, time loop, checkpointing and final plots/DAT exports.
It imports normal scikit-femm APIs, never its TEAM36 benchmark modules.
All 44 digitized reference curves and their provenance are embedded as
compressed DATA at the end of this file. The exporter reconstructs them
inside the result directory. --references DIRECTORY can override them.
Moving this script elsewhere requires an installed scikit-femm package.

State-dependent sizing lives in the steel material's CurieMeshPolicy below.
Its evaluate(MeshState) method returns radial/axial element-size targets;
resolve(mesh_size) supplies the regional Gmsh seed settings. The coordinator
samples accepted fields, reconciles targets into a conforming mesh, and
executes the material-owned RemeshTrigger recommendation before transferring
the magnetic initial guess. Remeshing and checkpoint loading
reattach the recorded policy controls. The generic state/target interface
is imported from scikit_femm.materials; the TEAM36 physical rule stays here.
There is one physical steel material, "billet", and one user material label.
Any rectangular seed subdivisions are described by that policy and created
internally by the mesh backend, without cold/skin/hot material definitions.

The physical model follows the far-air 300 s study: RMS 3500 A, 2 kHz;
1.44 x 2.60 m air half-domain; fixed 6000-cell thermal mesh; 20 damped
Picard iterations then Newton at t=0; Newton continuation thereafter;
one lagged EM mesh update per interval, 3-delta cold-start shell, bounded
permeability-gradient preference. The monitors are diagnostics, not
proofs of spatial convergence. No full 300 s CLN/MOR solve is performed.
The default run is the 250 s lean case. Its far-air target is 30 mm and
the shell narrows after a trace reaches Curie. Use --mesh-profile air for
the original shell width, or baseline for the original 20 mm air mesh.
The fully hot prefix next to the symmetry plane uses local radial counts.
Conforming all-quad transitions join the unchanged cold/front mesh, with a
guard based on two original axial row indices and even-row rounding.
The fixed heat mesh is never coarsened or remapped.
Compare against shared counts at saved physical states with:
    python examples/team36/team36.py --mesh-locality-study results/team36-lean-300s --output results/team36-local-rows-study

Sections: settings; material data/laws; geometry; handshake; adaptive
mesh; nonlinear solves; time integration; plotting; command-line entry.
"""
from __future__ import annotations

import argparse
import base64
import sys
import zlib
import csv
import hashlib
import json
import os
import platform
import shutil
import threading
import time
from contextlib import contextmanager
from copy import copy, deepcopy
from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
from math import ceil
from pathlib import Path
from time import perf_counter

import gmsh
import numpy as np
from scipy.sparse import coo_matrix, diags
from skfem import Basis, MeshQuad

# Allow direct execution from a source checkout, as well as installed use.
_checkout = Path(__file__).resolve().parents[2]
if (_checkout / 'scikit_femm').is_dir():
    sys.path.insert(0, str(_checkout))

from scikit_femm.core import Boundary, LengthUnit
from scikit_femm.geometry import Geometry, Line, Node
from scikit_femm.materials import (
    ConstantMeshPolicy,
    GradedMeshPolicy,
    StructuredMeshPolicy,
    MeshState,
    MeshSizeTargets,
    MeshRegion,
    ResolvedMeshPolicy,
    BoxRefinement,
    RemeshAssessment,
    RemeshDecision,
    RemeshTrigger,
    evaluate_mesh_policy,
    evaluate_remesh_policy,
)
from scikit_femm.mesh.layered import LayeredQuadGrid, overlay_quadrature, rectangular_target_overlay
from scikit_femm.mesh.sampling import NativeQuadSampler
from scikit_femm.mesh.quad_strip import quad_strip_mesh
from scikit_femm.mesh.quality import mesh_quality
from scikit_femm.physics.magnetic import (
    MagneticProblem,
    MagneticMaterial,
    LinearIsotropicModel,
    MagneticDirichletModel,
    MagneticConstitutiveModel,
)
from scikit_femm.physics.thermal import (
    HeatProblem,
    HeatMaterial,
    HeatFluxModel,
    HeatConvectionModel,
    HeatRadiationModel,
)
from scikit_femm.physics.thermal.materials import ThermalConstitutiveModel
from scikit_femm.post.fields import magnetic_components
from scikit_femm.post.scalar import volume_weights
from scikit_femm.post.losses import JouleLossEvaluator
from scikit_femm.solvers import Solver
from scikit_femm.solvers.assembly import CellCoefficientForm
from scikit_femm.solvers.recycling import RecycledLUSolver

MU0 = 4 * np.pi * 1e-7
BILLET_NAMES = ("billet",)
OBSERVATIONS = (
    0.0,
    1.0,
    12.5,
    25.0,
    49.5,
    62.5,
    87.5,
    125.0,
    150.0,
    188.0,
    250.0,
    300.0,
)
DEFAULT_REFERENCE_DIRECTORY = None


# ============================================================================
# 1. Problem settings: edit these defaults to define the experiment
# ============================================================================


@dataclass(frozen=True)
class Team36Parameters:
    """SI geometry/excitation; temperatures marked _c are in Celsius."""

    # Half-device: z=0 is the symmetry plane; z=0.5 m is the billet end.
    radius_m: float = 0.03
    half_length_m: float = 0.5
    coil_inner_radius_m: float = 0.048
    turn_radial_width_m: float = 0.02
    turn_axial_length_m: float = 0.04
    turn_wall_m: float = 0.003
    half_turns: int = 10
    # Each turn carries the RMS current; no peak-to-RMS correction is needed.
    frequency_hz: float = 2000.0
    current_rms_a: float = 3500.0
    initial_temperature_c: float = 20.0
    density_kg_m3: float = 7850.0
    curie_c: float = 770.0
    model_c: float = 20.0
    skin_width_m: float = 0.0005
    skin_dr_m: float = 0.0001
    core_dr_m: float = 0.001
    bulk_dz_m: float = 0.02
    end_width_m: float = 0.0005
    end_dz_m: float = 0.00025
    # A distant magnetic boundary is needed: a smaller air box underpredicted heat.
    air_radius_m: float = 1.44
    air_height_m: float = 2.6
    air_size_m: float = 0.02
    copper_size_m: float = 0.004
    order: int = 2
    em_precision: float = 1e-06
    heat_precision: float = 1e-08
    max_iter: int = 300
    em_method: str = "newton"
    heat_method: str = "newton"
    material_model: str = "paper-a"
    property_source: str = "paper-extended"
    mesh_sizing: str = "graded"
    mesh_cell_type: str = "quad"
    mesh_growth_rate: float = 0.3
    model_alpha: float = 6.0
    # Only the first magnetic solve needs Picard warm-up before Newton.
    em_cold_picard_steps: int = 20
    # Fixed Q2 thermal grid: 6000 cells; dr=0.5 mm, dz=5 mm.
    fixed_heat_radial_cells: int = 60
    fixed_heat_axial_cells: int = 100


    @property
    def turn_gap_m(self):
        return (self.half_length_m - self.half_turns * self.turn_axial_length_m) / (
            self.half_turns - 0.5
        )

    @property
    def copper_area_m2(self):
        w, h, t = (self.turn_radial_width_m, self.turn_axial_length_m, self.turn_wall_m)
        return w * h - (w - 2 * t) * (h - 2 * t)

@dataclass(frozen=True)
class CurieMeshControls:
    """Radial EM size targets; axial spacing is set independently above.

    Defaults define the final lagged policy. Recorded settings from earlier
    trials remain for metadata traceability; they do not add correction loops.
    """

    cold_dr_m: float = 0.0005
    transition_dr_m: float = 5e-05
    hot_dr_m: float = 0.001
    below_curie_c: float = 50.0
    above_curie_c: float = 30.0
    guard_m: float = 0.00015
    remap_rtol: float = 1e-10
    remap_quadrature_rtol: float = 0.0001
    refinement: str = "local-skin"
    # A bounded preference: noisy mu gradients cannot force unlimited refinement.
    permeability_step: float = 3.0
    permeability_refinement_factor: float = 2.0
    stability_temperature_K: float = 0.2
    stability_power_rtol: float = 0.0001
    stability_probe_dt_s: float = 0.5
    mesh_update: str = "lagged"
    em_linear_solver: str = "recycled-lu"
    # 770 C front: 2 delta on its cold side and 1 delta on its hot side.
    shell_width_delta: float = 3.0
    radial_growth: float = 0.25
    size_reserve: float = 0.70
    defer_shell_until_curie: bool = False
    # Independent axial row counts prevent a cold end from refining hot bulk.
    local_radial_counts: bool = True


def mesh_configuration(profile="baseline"):
    """Comparable EM policies; geometry, physics and the thermal grid stay fixed."""
    p, c = Team36Parameters(), CurieMeshControls()
    if profile in ("coarse", "narrow"):
        # Coarsen away from skin/front layers, and shorten the graded transition.
        p = replace(p, bulk_dz_m=0.03, air_size_m=0.03, copper_size_m=0.006)
        c = replace(
            c, cold_dr_m=0.001, hot_dr_m=0.002,
            permeability_refinement_factor=1.5,
            radial_growth=0.50, size_reserve=0.85,
        )
    if profile == "narrow":
        # The outer 2-delta / delta/3 requirement remains independent of this.
        c = replace(c, shell_width_delta=2.0)
    if profile in ("air", "lean"):
        # The coil-scale axial variation is interesting: retain its resolution.
        p = replace(p, air_size_m=0.03)
    if profile == "lean":
        # More cautious radial reduction; keep the original prediction reserve
        # and permeability monitor, and do not coarsen the coil or axial grid.
        c = replace(c, cold_dr_m=0.00075, hot_dr_m=0.0015,
                    radial_growth=0.50, shell_width_delta=2.0,
                    defer_shell_until_curie=True)
    return p, c


@dataclass(frozen=True)
class CurieMeshPlan:
    seed_regions: tuple
    transition_bounds_m: tuple | None
    required_bounds_m: tuple | None
    reason: str
    row_z: tuple = ()
    row_r: tuple = ()
    local_z: tuple = ()
    local_r: tuple = ()
    remesh_decision: RemeshDecision | None = None

    @property
    def signature(self):
        return (
            self.seed_regions,
            self.row_z,
            self.row_r,
            self.local_z,
            self.local_r,
        )


def _seed_regions(p, bands):
    """Backend-only rectangular layout, owned by the steel mesh policy."""
    regions = []
    for r0, r1, dr in bands:
        for z0, z1, dz in (
            (0.0, p.half_length_m - p.end_width_m, p.bulk_dz_m),
            (p.half_length_m - p.end_width_m, p.half_length_m, p.end_dz_m),
        ):
            bounds = (float(r0), z0, float(r1), z1)
            settings = seed_mesh_policy(p, bounds, radial_size=dr, axial_size=dz)
            regions.append(MeshRegion(bounds, settings.resolve(p.bulk_dz_m)))
    return tuple(regions)


# ============================================================================
# 2. Material data, provenance and constitutive laws (SI units)
# ============================================================================

# The printed 700 C resistivity typo is preserved below for provenance.
# Only original table entries ABOVE 1200 C extend the digitized transport data.
TEAM36_RHOEL_T_C = np.array(
    [
        0.0,
        100.0,
        200.0,
        300.0,
        400.0,
        500.0,
        600.0,
        700.0,
        800.0,
        900.0,
        1000.0,
        1100.0,
        1200.0,
        1400.0,
        1470.0,
        1500.0,
    ],
    dtype=float,
)


TEAM36_RHOEL_OHM_M = np.array(
    [
        1.77e-07,
        2.38e-07,
        3.12e-07,
        4e-07,
        5.1e-07,
        6.35e-07,
        7.55e-07,
        9.5e-06,
        1.11e-06,
        1.16e-06,
        1.19e-06,
        1.22e-06,
        1.24e-06,
        1.25e-06,
        1.3e-06,
        1.3e-06,
    ],
    dtype=float,
)


TEAM36_LAMBDA_T_C = np.array(
    [
        0.0,
        100.0,
        200.0,
        300.0,
        400.0,
        500.0,
        600.0,
        700.0,
        750.0,
        800.0,
        900.0,
        1000.0,
        1100.0,
        1200.0,
        1400.0,
        1470.0,
        1800.0,
    ],
    dtype=float,
)


TEAM36_LAMBDA_W_MK = np.array(
    [
        48.1,
        48.1,
        46.5,
        44.0,
        41.0,
        38.5,
        36.0,
        31.4,
        28.5,
        26.7,
        25.9,
        26.7,
        28.0,
        29.8,
        35.0,
        39.0,
        39.0,
    ],
    dtype=float,
)


TEAM36_CP_T_C = np.array(
    [
        0.0,
        50.0,
        100.0,
        200.0,
        300.0,
        400.0,
        500.0,
        600.0,
        650.0,
        700.0,
        710.0,
        720.0,
        730.0,
        747.0,
        760.0,
        770.0,
        775.0,
        780.0,
        785.0,
        787.0,
        790.0,
        800.0,
        850.0,
        900.0,
        1000.0,
        1100.0,
        1200.0,
        1300.0,
        1302.0,
        1304.0,
        1306.0,
        1308.0,
        1310.0,
        1312.0,
        1314.0,
        1316.0,
        1318.0,
        1320.0,
        1322.0,
        1324.0,
        1326.0,
        1328.0,
        1330.0,
        1332.0,
        1334.0,
        1336.0,
        1338.0,
        1340.0,
        1342.0,
        1344.0,
        1346.0,
        1348.0,
        1350.0,
        1352.0,
        1354.0,
        1356.0,
        1358.0,
        1360.0,
        1362.0,
        1364.0,
        1366.0,
        1368.0,
        1370.0,
        1372.0,
        1374.0,
        1376.0,
        1378.0,
        1380.0,
        1382.0,
        1384.0,
        1386.0,
        1388.0,
        1390.0,
        1392.0,
        1394.0,
        1396.0,
        1398.0,
        1400.0,
        1402.0,
        1404.0,
        1406.0,
        1408.0,
        1410.0,
        1412.0,
        1414.0,
        1416.0,
        1418.0,
        1420.0,
        1422.0,
        1424.0,
        1426.0,
        1428.0,
        1430.0,
        1432.0,
        1434.0,
        1436.0,
        1438.0,
        1440.0,
        1442.0,
        1444.0,
        1446.0,
        1448.0,
        1450.0,
        1452.0,
        1454.0,
        1456.0,
        1458.0,
        1460.0,
        1462.0,
        1464.0,
        1466.0,
        1468.0,
        1470.0,
        1472.0,
        1474.0,
        1476.0,
        1478.0,
        1480.0,
        1482.0,
        1484.0,
        1486.0,
        1488.0,
        1490.0,
        1492.0,
        1494.0,
        1496.0,
        1498.0,
        1500.0,
        1600.0,
        1700.0,
        1800.0,
    ],
    dtype=float,
)


TEAM36_CP_J_KGK = np.array(
    [
        481.06,
        486.09,
        494.04,
        522.93,
        561.03,
        599.13,
        669.89,
        720.13,
        749.86,
        808.89,
        870.02,
        919.84,
        1170.0,
        1470.0,
        1620.2,
        1699.8,
        1660.2,
        1630.7,
        1589.7,
        1520.7,
        1459.7,
        1353.0,
        979.4,
        766.15,
        658.02,
        655.97,
        661.93,
        709.69,
        709.72,
        709.75,
        709.78,
        709.81,
        709.85,
        709.89,
        709.93,
        709.99,
        710.05,
        710.12,
        710.21,
        710.33,
        710.48,
        710.68,
        710.93,
        711.27,
        711.72,
        712.3,
        713.07,
        714.07,
        715.37,
        717.05,
        719.21,
        721.98,
        725.49,
        729.92,
        735.47,
        742.39,
        750.94,
        761.45,
        774.26,
        789.77,
        808.42,
        830.68,
        857.04,
        888.05,
        924.25,
        966.18,
        1014.4,
        1069.4,
        1131.6,
        1201.5,
        1279.3,
        1365.3,
        1459.5,
        1561.7,
        1671.8,
        1789.1,
        1913.0,
        2042.6,
        2176.8,
        2314.3,
        2453.4,
        2592.5,
        2729.7,
        2863.1,
        2990.8,
        3110.5,
        3220.5,
        3318.7,
        3403.6,
        3473.4,
        3527.0,
        3563.3,
        3581.6,
        3581.6,
        3563.4,
        3527.1,
        3473.6,
        3403.8,
        3319.1,
        3220.9,
        3111.0,
        2991.2,
        2863.7,
        2730.3,
        2593.1,
        2454.1,
        2315.0,
        2177.6,
        2043.5,
        1913.9,
        1790.1,
        1672.8,
        1562.8,
        1460.6,
        1366.5,
        1280.6,
        1202.8,
        1133.0,
        1070.8,
        1015.9,
        967.7,
        925.83,
        889.69,
        858.73,
        832.42,
        810.22,
        791.63,
        776.17,
        820.0,
        890.11,
        900.16,
    ],
    dtype=float,
)

CP_T_C = np.array(
    [
        0,
        50,
        100,
        200,
        300,
        400,
        500,
        600,
        650,
        700,
        710,
        720,
        730,
        740,
        750,
        760,
        765,
        770,
        775,
        780,
        785,
        790,
        795,
        800,
        810,
        820,
        850,
        900,
        1000,
        1100,
        1200,
    ],
    dtype=float,
)


CP_VALUES = np.array(
    [
        484.78261,
        491.30435,
        500.0,
        526.08696,
        565.21739,
        602.17391,
        673.91304,
        721.73913,
        752.17391,
        823.91304,
        878.26087,
        945.65217,
        1145.65217,
        1386.95652,
        1526.08696,
        1623.91304,
        1671.73913,
        1673.91304,
        1654.34783,
        1615.21739,
        1552.17391,
        1452.17391,
        1386.95652,
        1358.69565,
        1260.86957,
        1191.30435,
        969.56522,
        767.3913,
        660.86957,
        660.86957,
        663.04348,
    ],
    dtype=float,
)


K_T_C = np.array(
    [0, 100, 200, 300, 400, 500, 600, 650, 700, 750, 800, 850, 900, 1000, 1100, 1200],
    dtype=float,
)


K_VALUES = np.array(
    [
        48.15705,
        48.11699,
        46.51442,
        43.99038,
        40.98558,
        38.42147,
        35.89744,
        33.49359,
        31.08974,
        28.20513,
        26.48237,
        26.04167,
        25.68109,
        26.48237,
        27.80449,
        29.48718,
    ],
    dtype=float,
)


SIGMA_T_C = np.array(
    [
        0,
        50,
        100,
        150,
        200,
        250,
        300,
        400,
        500,
        600,
        650,
        700,
        750,
        800,
        900,
        1000,
        1100,
        1200,
    ],
    dtype=float,
)


SIGMA_VALUES = np.array(
    [
        5546296.2963,
        4879629.62963,
        4185185.18519,
        3666666.66667,
        3185185.18519,
        2805555.55556,
        2435185.18519,
        1898148.14815,
        1518518.51852,
        1259259.25926,
        1120370.37037,
        990740.74074,
        907407.40741,
        833333.33333,
        805555.55556,
        787037.03704,
        759259.25926,
        759259.25926,
    ],
    dtype=float,
)


class _PaperMagneticModel(MagneticConstitutiveModel):
    """Article Eq. (3) and monotone constitutive inversion, owned by this scenario.

    No equivalent harmonic BH transformation is inferred. Bmag follows the
    selected run's declared phasor convention, as in the accepted formulation.
    """

    external_fields, iteration_fields = (("T",), ("Bmag",))

    def __init__(
        self, *, Tc=770.0, mu_initial=600.0, Bs=2.05, a=0.5, temperature_unit="K"
    ):
        self.Tc, self.mu_initial, self.Bs, self.a = (Tc, mu_initial, Bs, a)
        self.temperature_unit = temperature_unit

    def _temperature_c(self, temperature):
        t = np.asarray(temperature, dtype=float)
        return t - 273.15 if self.temperature_unit == "K" else t

    def _magnetization(self, x):
        y = x * (self.mu_initial - 1) / self.Bs
        return self.Bs * (2 * y / (y + 1 + np.sqrt((y - 1) ** 2 + 4 * self.a * y)))

    def _coefficients(self, temperature_c):
        raise NotImplementedError

    def forward_b(self, field_strength, temperature):
        h, t = np.broadcast_arrays(
            np.asarray(field_strength, dtype=float), self._temperature_c(temperature)
        )
        c, d = self._coefficients(t)
        x = MU0 * abs(h)
        return np.sign(h) * (c * x + d * self._magnetization(x))

    def relative_permeability(self, field_strength, temperature):
        h, t = np.broadcast_arrays(
            np.asarray(field_strength, dtype=float), self._temperature_c(temperature)
        )
        c, d = self._coefficients(t)
        slope = c + d * (self.mu_initial - 1)
        return np.divide(
            self.forward_b(h, temperature),
            MU0 * h,
            out=np.array(slope, copy=True),
            where=h != 0,
        )

    def reluctivity_derivative(self, *, n_elements, state=None, **fields):
        """Implicit Eq. (3) derivative, including the Model A/B coefficients."""
        b = abs(self._as_element_array("Bmag", fields["Bmag"], n_elements))
        t = self._temperature_c(self._as_element_array("T", fields["T"], n_elements))
        c, d = self._coefficients(t)
        nu = self.reluctivity(n_elements=n_elements, state=state, **fields)
        x = MU0 * b * nu
        y = x * (self.mu_initial - 1) / self.Bs
        root = np.sqrt((y - 1) ** 2 + 4 * self.a * y)
        denominator = y + 1 + root
        mp = (
            2
            * (self.mu_initial - 1)
            * (1 + (1 + (2 * self.a - 1) * y) / root)
            / denominator**2
        )
        ratio = MU0 * nu * (self.mu_initial - 1) / self.Bs
        derivative = (
            d
            * 2
            * self.Bs
            * ratio**2
            * (1 + (y + 2 * self.a - 1) / root)
            / (denominator**2 * (c + d * mp) * MU0)
        )
        return derivative

    def reluctivity(self, *, n_elements, state=None, **fields):
        b = abs(self._as_element_array("Bmag", fields["Bmag"], n_elements))
        t = self._temperature_c(self._as_element_array("T", fields["T"], n_elements))
        c, d = self._coefficients(t)
        slope = c + d * (self.mu_initial - 1)
        # Monotone B(H) inversion, bracketed by low-field and saturated laws.
        # This gives secant nu; the separate analytic derivative supplies Newton.
        lower, upper = (b / slope, b / c)
        for _ in range(56):
            middle = (lower + upper) / 2
            below = c * middle + d * self._magnetization(middle) < b
            lower = np.where(below, middle, lower)
            upper = np.where(below, upper, middle)
        x = (lower + upper) / 2
        return np.divide(x, MU0 * b, out=1 / (MU0 * slope), where=b != 0)


class Team36PaperModelA(_PaperMagneticModel):
    """Literal Eqs. (1)--(3), including the printed +1 in mu_r.

    The room-temperature low-field limit is about 601. The source Eq. (3)
    parameter mu_initial=600 is not silently adjusted to cancel that +1.
    """

    def __init__(self, *, C=20.0, **kwargs):
        super().__init__(**kwargs)
        self.C = C

    def f_temperature(self, temperature):
        t = self._temperature_c(temperature)
        t1 = self.Tc + self.C * np.log(0.9)
        t2 = t1 + 0.1 * self.C * np.log(0.1)
        f = np.empty_like(t)
        low = t < t1
        f[low] = -np.expm1((t[low] - self.Tc) / self.C)
        f[~low] = np.exp(10 * (t2 - t[~low]) / self.C)
        return f

    def _coefficients(self, temperature_c):
        temperature = (
            temperature_c + 273.15 if self.temperature_unit == "K" else temperature_c
        )
        f = self.f_temperature(temperature)
        return (1 + f, f)


def _paper_temperature(temperature_k):
    t = np.asarray(temperature_k, dtype=float) - 273.15
    if not np.all(np.isfinite(t)) or np.any(t < 0) or np.any(t > 1200):
        raise ValueError(
            "Digitized Fig. 2 transport laws support 0..1200 Celsius; no extrapolation."
        )
    return t


def paper_conductivity(temperature_k):
    """Direct sigma(T) digitization; no inversion/correction of legacy resistivity."""
    return np.interp(_paper_temperature(temperature_k), SIGMA_T_C, SIGMA_VALUES)


def paper_cp_primitive(temperature_c):
    t = _paper_temperature(np.asarray(temperature_c) + 273.15)
    x, y = (CP_T_C, CP_VALUES)
    accumulated = np.r_[0.0, np.cumsum((y[1:] + y[:-1]) * np.diff(x) / 2)]
    i = np.clip(np.searchsorted(x, t, side="right") - 1, 0, len(x) - 2)
    delta = t - x[i]
    return (
        accumulated[i]
        + y[i] * delta
        + 0.5 * (y[i + 1] - y[i]) / (x[i + 1] - x[i]) * delta**2
    )


class Team36PaperThermalModel(ThermalConstitutiveModel):
    """Article Fig. 2 cp/k digitization, SI, with explicit finite source range."""

    stiffness_linear = mass_linear = False
    iteration_fields = ("T",)

    def __init__(self, *, rho=7850.0):
        self.rho = rho

    def _temperature(self, n_elements, fields):
        return _paper_temperature(self._as_element_array("T", fields["T"], n_elements))

    def conductivity(self, *, n_elements, state=None, **fields):
        return np.interp(self._temperature(n_elements, fields), K_T_C, K_VALUES)

    def heat_capacity(self, *, n_elements, state=None, **fields):
        return np.interp(self._temperature(n_elements, fields), CP_T_C, CP_VALUES)

    def density(self, *, n_elements, state=None, **fields):
        return np.full(n_elements, self.rho)

    def temperature_derivatives(self, *, n_elements, state=None, **fields):
        from scikit_femm.solvers.tangents import interpolation_slope

        t = self._temperature(n_elements, fields)
        return (
            interpolation_slope(t, K_T_C, K_VALUES),
            self.rho * interpolation_slope(t, CP_T_C, CP_VALUES),
        )


def _join(x, y, xx, yy):
    # Keep the digitization through 1200 C; extend only above it from the
    # workshop table. The printed 700 C resistivity typo is never used.
    selected = xx > 1200.0
    return (np.r_[x, xx[selected]], np.r_[y, yy[selected]])


CP_X, CP_Y = _join(CP_T_C, CP_VALUES, TEAM36_CP_T_C, TEAM36_CP_J_KGK)


K_X, K_Y = _join(K_T_C, K_VALUES, TEAM36_LAMBDA_T_C, TEAM36_LAMBDA_W_MK)


SIGMA_X, SIGMA_Y = _join(
    SIGMA_T_C, SIGMA_VALUES, TEAM36_RHOEL_T_C, 1 / TEAM36_RHOEL_OHM_M
)


def temperature_c(temperature_k):
    t = np.asarray(temperature_k, dtype=float) - 273.15
    if not np.all(np.isfinite(t)) or np.any(t < 0) or np.any(t > 1500):
        raise ValueError(
            "Extended TEAM36 transport supports 0..1500 Celsius; no extrapolation."
        )
    return t


def conductivity(temperature_k):
    return np.interp(temperature_c(temperature_k), SIGMA_X, SIGMA_Y)


def cp_primitive(t):
    t = temperature_c(np.asarray(t) + 273.15)
    # Integrate piecewise-linear cp for the independent physical energy audit.
    # This differs from the endpoint rho*cp(T) mass approximation used by BE.
    integral = np.r_[0.0, np.cumsum(np.diff(CP_X) * (CP_Y[1:] + CP_Y[:-1]) / 2)]
    i = np.clip(np.searchsorted(CP_X, t, side="right") - 1, 0, len(CP_X) - 2)
    d = t - CP_X[i]
    return (
        integral[i]
        + CP_Y[i] * d
        + 0.5 * (CP_Y[i + 1] - CP_Y[i]) / np.diff(CP_X)[i] * d * d
    )


class ExtendedPaperThermalModel(Team36PaperThermalModel):
    def _temperature(self, n_elements, fields):
        return temperature_c(self._as_element_array("T", fields["T"], n_elements))

    def conductivity(self, *, n_elements, state=None, **fields):
        return np.interp(self._temperature(n_elements, fields), K_X, K_Y)

    def heat_capacity(self, *, n_elements, state=None, **fields):
        return np.interp(self._temperature(n_elements, fields), CP_X, CP_Y)

    def temperature_derivatives(self, *, n_elements, state=None, **fields):
        from scikit_femm.solvers.tangents import interpolation_slope

        t = self._temperature(n_elements, fields)
        return (
            interpolation_slope(t, K_X, K_Y),
            self.rho * interpolation_slope(t, CP_X, CP_Y),
        )


# ============================================================================
# 3. Geometry, excitation and material-owned mesh policies
# ============================================================================


class SurfaceLoss:
    """Compose validated convection/radiation with the correct axi metric."""

    boundary_type, is_nonlinear = ("weak", True)
    time_dependent_parameters = ("h", "emissivity", "Tinf", "Tlin0")

    def __init__(self, ambient_c):
        self.h, self.emissivity = (7.0, 0.8)
        self.Tinf, self.Tlin0 = (ambient_c + 273.15, 293.15)
        self.convection = HeatConvectionModel(self.h, self.Tinf)
        self.radiation = HeatRadiationModel(
            emissivity=self.emissivity, Tinf=self.Tinf, Tlin0=self.Tlin0
        )

    def jacobian_correction(self, basis, **fields):
        radiation_fields = {
            **fields,
            "Tinf": np.full(basis.dx.shape, fields.get("Tinf", self.Tinf)),
        }
        return self.radiation.jacobian_correction(basis, **radiation_fields)

    def assemble(self, basis, **fields):
        kc, fc = self.convection.assemble(basis, **fields)
        radiation_fields = dict(fields)
        radiation_fields["Tinf"] = np.full(
            basis.dx.shape, fields.get("Tinf", self.Tinf)
        )
        kr, fr = self.radiation.assemble(basis, **radiation_fields)
        return (kc + kr, fc + fr)


class HeatSource:
    def __init__(self, n):
        self.values = np.zeros(n)

    def __call__(self, *args):
        return self.values


@dataclass
class Team36Setup:
    params: Team36Parameters
    em: MagneticProblem
    heat: HeatProblem
    em_cells: np.ndarray
    source: HeatSource
    geometry: Geometry
    coil_boxes: list
    interfaces: list
    mesh_report: dict
    conductivity: object = conductivity
    cp_primitive: object = None
    billet_names: tuple = BILLET_NAMES


def _rectangle(geometry, bounds):
    r0, z0, r1, z1 = bounds
    nodes = [Node(r0, z0), Node(r1, z0), Node(r1, z1), Node(r0, z1)]
    lines = [Line(nodes[i], nodes[(i + 1) % 4]) for i in range(4)]
    for line in lines:
        geometry.add_line(line)
    return lines


@dataclass(frozen=True)
class CurieMeshPolicy:
    """Material-owned physical sizes for one complete sampled radial trace.

    resolve() describes the regional Gmsh seed; evaluate() supplies radial
    and axial full element widths from accepted T, Bmag and optional mu_r.
    The policy owns the skin, Curie-shell, bulk-cap and gradient rules.
    It does not construct connectivity, transfer fields or invoke a solver.
    """

    parameters: Team36Parameters
    controls: CurieMeshControls
    constitutive_model: object
    conductivity: object
    seed_policy: object = ConstantMeshPolicy()
    seed_regions: tuple = ()
    remesh_trigger: RemeshTrigger = RemeshTrigger(max_size_ratio=1 + 1e-8)

    def resolve(self, legacy_mesh_size):
        return replace(self.seed_policy.resolve(legacy_mesh_size), regions=self.seed_regions)

    def _active_controls(self, temperature):
        """Retain the conservative cold rule until this trace reaches Curie."""
        p, c = self.parameters, self.controls
        if c.defer_shell_until_curie and np.max(temperature) < p.curie_c + 273.15:
            return replace(c, cold_dr_m=0.0005, hot_dr_m=0.001,
                           radial_growth=0.25, shell_width_delta=3.0)
        return c

    def evaluate(self, state: MeshState) -> MeshSizeTargets:
        """Evaluate a radial trace, ordered from the axis to the surface."""
        r = state.points[0]
        t, b, _ = np.broadcast_arrays(state.fields["T"], state.fields["Bmag"], r)
        mu_monitor = state.fields.get("mu_r")
        p = self.parameters
        law, conductivity = self.constitutive_model, self.conductivity
        # Use local nonlinear secant permeability. dr is a full element width,
        # not the spacing between Q2 nodes.
        c = self._active_controls(t)
        delta = skin_depth(p, law, conductivity, t, b)
        h = np.where(t < p.curie_c + 273.15, c.cold_dr_m, c.hot_dr_m)
        band_limit = np.full_like(h, np.inf)
        # The outer 2-delta band uses SURFACE delta. Do not spread the smaller
        # cold-front delta across an already hot, nearly linear surface layer.
        surface = (max(0.0, p.radius_m - 2 * delta[-1]), p.radius_m)
        selected = r >= surface[0]
        h[selected] = np.minimum(h[selected], delta[-1] / 3)
        band_limit[selected] = delta[-1] / 3
        cold = np.flatnonzero(t < p.curie_c + 273.15)
        shell = None
        front = None
        # Follow the outermost cold-to-hot crossing of the 770 C isotherm.
        # Before penetration this falls back to the cold surface. Once the whole
        # trace is hot, only the surface band and the hot size cap remain.
        if len(cold):
            k = cold[-1]
            front = float(r[k])
            df = float(delta[k])
            if k < len(r) - 1:
                fraction = (p.curie_c + 273.15 - t[k]) / (t[k + 1] - t[k])
                front = float(r[k] + fraction * (r[k + 1] - r[k]))
                df = float(delta[k] + fraction * (delta[k + 1] - delta[k]))
            shell = (
                max(0.0, front - 2 / 3 * c.shell_width_delta * df),
                min(p.radius_m, front + 1 / 3 * c.shell_width_delta * df),
            )
            selected = (r >= shell[0]) & (r <= shell[1])
            h[selected] = np.minimum(h[selected], delta[selected] / 3)
            band_limit[selected] = np.minimum(band_limit[selected], delta[selected] / 3)
        # Shell WIDTH uses front delta; its radial SIZE limit uses local delta.
        # Keep this physical target separate from the optional mu-gradient preference.
        ungraded = h.copy()
        limited_points = 0
        if mu_monitor is not None:
            slope = np.abs(np.gradient(mu_monitor, r))
            gradient_size = np.divide(
                c.permeability_step, slope, out=np.full_like(h, np.inf), where=slope > 0
            )
            if c.permeability_refinement_factor:
                floor = ungraded / c.permeability_refinement_factor
                limited_points = int(np.count_nonzero(gradient_size < floor))
                gradient_size = np.maximum(gradient_size, floor)
            h = np.minimum(h, gradient_size)
        # Grade in both directions to avoid abrupt jumps into the coarse interior.
        # This coarser transition may extend beyond the physical shell.
        for j in range(1, len(r)):
            h[j] = min(h[j], h[j - 1] + c.radial_growth * (r[j] - r[j - 1]))
        for j in range(len(r) - 2, -1, -1):
            h[j] = min(h[j], h[j + 1] + c.radial_growth * (r[j + 1] - r[j]))
        info = dict(
            surface=surface,
            shell=shell,
            front=front,
            delta_min=float(delta.min()),
            delta_surface=float(delta[-1]),
            mu_gradient_limited_points=limited_points,
        )
        info.update(band_limit=band_limit, ungraded_limit=ungraded)
        axial = np.where(
            state.points[1] >= p.half_length_m - p.end_width_m,
            p.end_dz_m, p.bulk_dz_m,
        )
        return MeshSizeTargets(np.vstack((h, axial)), info)

    def initial_plan(self, temperature_c):
        """Conservative cold seed before an accepted magnetic field exists."""
        t = temperature_c
        p = self.parameters
        c = self._active_controls(t + 273.15)
        # No solved field exists yet. Combine a wide saturated skin-depth band
        # with the smallest cold-field size; update it after the first solve.
        law = self.constitutive_model
        conductivity = self.conductivity
        tk = np.array([t + 273.15])
        wide = float(skin_depth(p, law, conductivity, tk, np.array([1000000.0]))[0])
        fine = min(
            c.transition_dr_m,
            float(skin_depth(p, law, conductivity, tk, np.zeros(1))[0]) / 3,
        )
        a = max(0.0, p.radius_m - 2 * wide)
        bands = []
        if a > 0:
            bands.append((0.0, a, c.cold_dr_m))
        bands.append((a, p.radius_m, fine))
        return CurieMeshPlan(
            _seed_regions(p, bands), (a, p.radius_m), (a, p.radius_m), "cold T0 skin seed"
        )


def steel_mesh_policy(p, controls=None):
    """The single steel law and its complete mesh rule, including seed layout."""
    policy = GradedMeshPolicy if p.mesh_sizing == "graded" else ConstantMeshPolicy
    extra = dict(growth_rate=p.mesh_growth_rate) if p.mesh_sizing == "graded" else {}
    return CurieMeshPolicy(
        p, CurieMeshControls() if controls is None else controls,
        Team36PaperModelA(C=p.model_c, Tc=p.curie_c), conductivity,
        policy(mesh_size=p.bulk_dz_m, halo_factor=3, **extra),
    )


def seed_mesh_policy(p, bounds, *, radial_size=None, axial_size=None):
    # Material policies express separate radial and axial preferences.
    # Integer counts round towards finer resolution.
    r0, z0, r1, z1 = bounds
    dr = p.skin_dr_m if r0 > 0 else p.core_dr_m
    dz = p.end_dz_m if z0 > 0 else p.bulk_dz_m
    dr = dr if radial_size is None else radial_size
    dz = dz if axial_size is None else axial_size
    nx, ny = (ceil((r1 - r0) / dr), ceil((z1 - z0) / dz))
    if p.mesh_cell_type == "quad":
        nx, ny = (2 * ceil(nx / 2), 2 * ceil(ny / 2))
    policy = GradedMeshPolicy if p.mesh_sizing == "graded" else ConstantMeshPolicy
    extra = dict(growth_rate=p.mesh_growth_rate) if p.mesh_sizing == "graded" else {}
    return policy(
        mesh_size=p.bulk_dz_m,
        halo_factor=3.0,
        prefer_structured=True,
        structured=StructuredMeshPolicy(
            nodes_x=nx + 1,
            nodes_y=ny + 1,
            recombine=p.mesh_cell_type == "quad",
            nonrectangular="error",
        ),
        **extra,
    )


def build_team36(params=None, *, output_directory=".", verbose=0,
                 mesh_policy=None):
    """One physical billet material; all seed subdivision comes from its policy."""
    p = params if params is not None else (
        Team36Parameters() if mesh_policy is None else mesh_policy.parameters
    )
    steel_policy = mesh_policy if mesh_policy is not None else steel_mesh_policy(p)
    if not steel_policy.seed_regions:
        plan = steel_policy.initial_plan(p.initial_temperature_c)
        steel_policy = replace(steel_policy, seed_regions=plan.seed_regions)
    billet_names = BILLET_NAMES
    sigma, primitive, thermal_type = (
        steel_policy.conductivity,
        cp_primitive,
        ExtendedPaperThermalModel,
    )

    policy = GradedMeshPolicy if p.mesh_sizing == "graded" else ConstantMeshPolicy
    extra = dict(growth_rate=p.mesh_growth_rate) if p.mesh_sizing == "graded" else {}
    destination = Path(output_directory)
    destination.mkdir(parents=True, exist_ok=True)
    geometry, boxes = (Geometry(), [])
    far = _rectangle(geometry, (0, 0, p.air_radius_m, p.air_height_m))
    # Only the physical billet boundary belongs to the problem geometry.
    # Internal seed cuts are created by the backend from material.mesh_policy.
    for a, b in (
        ((0, p.half_length_m), (p.radius_m, p.half_length_m)),
        ((p.radius_m, 0), (p.radius_m, p.half_length_m)),
    ):
        geometry.add_line(Line(Node(*a), Node(*b)))
    copper_labels, air_labels = ([], [])
    for i in range(p.half_turns):
        r0, z0 = (
            p.coil_inner_radius_m,
            0.5 * p.turn_gap_m + i * (p.turn_axial_length_m + p.turn_gap_m),
        )
        r1, z1 = (r0 + p.turn_radial_width_m, z0 + p.turn_axial_length_m)
        _rectangle(geometry, (r0, z0, r1, z1))
        _rectangle(
            geometry,
            (
                r0 + p.turn_wall_m,
                z0 + p.turn_wall_m,
                r1 - p.turn_wall_m,
                z1 - p.turn_wall_m,
            ),
        )
        boxes.append((r0, z0, r1, z1))
        copper_labels.append(Node((r0 + r1) / 2, z0 + p.turn_wall_m / 2))
        air_labels.append(Node((r0 + r1) / 2, (z0 + z1) / 2))
    em = MagneticProblem(
        mesh_file=str(destination / "em.msh"), out_file=str(destination / "em.csv")
    )
    em.define_problem(
        p.frequency_hz,
        LengthUnit.METERS,
        "axi",
        dtype=complex,
        precision=p.em_precision,
        polyord=p.order,
    )
    try:
        em.create_gmsh_geometry(
            geometry, enclosing_bounds=(0, 0, p.air_radius_m, p.air_height_m)
        )
        gmsh.option.setNumber("General.Terminal", int(bool(verbose)))
        a0 = Boundary("a0", MagneticDirichletModel(0))
        em.add_boundary(a0)
        for line in (far[1], far[2], far[3]):
            em.set_boundary_definition_segment(line.selection_point(), a0)
        steel = MagneticMaterial(
            material_name="billet",
            constitutive_model=steel_policy.constitutive_model,
            Sigma=float(steel_policy.conductivity(p.initial_temperature_c + 273.15)),
            mesh_size=p.bulk_dz_m,
            mesh_policy=steel_policy,
        )
        em.add_material(steel)
        em.define_block_label(Node(p.radius_m / 2, p.half_length_m / 2), steel)
        # Impressed-current winding: sigma=0 excludes copper eddy currents/losses.
        # J integrates to I_rms in EACH hollow turn.
        copper = MagneticMaterial(
            material_name="copper",
            constitutive_model=LinearIsotropicModel(MU0),
            Sigma=0,
            J=p.current_rms_a / p.copper_area_m2,
            mesh_size=p.copper_size_m,
            mesh_policy=policy(p.copper_size_m, halo_factor=3, **extra),
        )
        air = MagneticMaterial(
            material_name="air",
            constitutive_model=LinearIsotropicModel(MU0),
            mesh_size=p.air_size_m,
            mesh_policy=policy(p.air_size_m, halo_factor=3, **extra),
        )
        for mat in (copper, air):
            em.add_material(mat)
        for point in copper_labels:
            em.define_block_label(point, copper)
        for point in air_labels + [Node(0.8 * p.air_radius_m, 0.8 * p.air_height_m)]:
            em.define_block_label(point, air)
        em.fields["T"] = p.initial_temperature_c + 273.15
        em.create_skfem_mesh(verbose=verbose, cell_type=p.mesh_cell_type)
        em.stiffness = CellCoefficientForm(em.stiffness, "nu")
        em.mass = CellCoefficientForm(em.mass, "sigma")
    finally:
        if gmsh.isInitialized():
            gmsh.finalize()
        em.gmsh_initialised = False
    cells = np.sort(
        np.concatenate([em.skmesh.subdomains[name] for name in billet_names])
    )
    thermal_mesh = em.skmesh.restrict(cells, skip_boundaries=True)
    thermal_mesh = thermal_mesh.with_boundaries(
        {
            "axis": lambda x: np.isclose(x[0], 0, rtol=0, atol=1e-10),
            "midplane": lambda x: np.isclose(x[1], 0, rtol=0, atol=1e-10),
            "surface": lambda x: np.isclose(x[0], p.radius_m, rtol=0, atol=1e-10),
            "end": lambda x: np.isclose(x[1], p.half_length_m, rtol=0, atol=1e-10),
        }
    )
    source = HeatSource(len(cells))
    materials = {
        name: HeatMaterial(
            material_name=name,
            constitutive_model=thermal_type(rho=p.density_kg_m3),
            q=source,
            mesh_size=p.bulk_dz_m,
            mesh_policy=em.materials[name].mesh_policy,
        )
        for name in billet_names
    }
    boundaries = {
        "axis": Boundary("axis", HeatFluxModel(0)),
        "midplane": Boundary("midplane", HeatFluxModel(0)),
        "surface": Boundary("surface", SurfaceLoss(70)),
        "end": Boundary("end", SurfaceLoss(25)),
    }
    heat = HeatProblem(
        skmesh=thermal_mesh,
        elemtype=em.elemtype,
        materials=materials,
        boundaries=boundaries,
        geomtype="axi",
        precision=p.heat_precision,
    )
    heat.fields["T"] = p.initial_temperature_c + 273.15
    heat.stiffness = CellCoefficientForm(heat.stiffness, "k")
    heat.mass = CellCoefficientForm(heat.mass, "rho_cp")
    basis = Basis(em.skmesh, em.elemtype)
    interfaces = []  # No artificial constitutive interfaces inside the steel.
    report = {
        "em_cells": int(em.skmesh.nelements),
        "em_dofs": int(basis.N),
        "thermal_cells": len(cells),
        "thermal_dofs": int(Basis(thermal_mesh, heat.elemtype).N),
        "order": p.order,
        "cell_type": em.mesh_cell_type,
        "materials": {},
    }
    report["mesh_generation"] = getattr(em, "mesh_generation_report", {})
    report["materials"]["billet"] = dict(cells=len(cells), seed_regions=len(steel_policy.seed_regions))
    if p.mesh_sizing == "graded":
        report["transition"] = em.mesh_transition_report
    setup = Team36Setup(
        p,
        em,
        heat,
        cells,
        source,
        geometry,
        boxes,
        interfaces,
        report,
        sigma,
        primitive,
        billet_names,
    )
    if p.fixed_heat_radial_cells:
        install_fixed_heat(setup)
    return setup


# ============================================================================
# 4. Independent fixed thermal mesh and conservative two-mesh handshake
# ============================================================================


def billet_basis(setup):
    if not setup.params.fixed_heat_radial_cells:
        return Basis(setup.heat.skmesh, setup.heat.elemtype)
    key = id(setup.em.skmesh)
    cached = getattr(setup, "_billet_basis_cache", None)
    if cached is None or cached[0] != key:
        mesh = setup.em.skmesh.restrict(setup.em_cells, skip_boundaries=True)
        setup._billet_basis_cache = (key, Basis(mesh, setup.em.elemtype))
    return setup._billet_basis_cache[1]


def billet_grid(setup):
    """Use the fast layered chart when possible, native quad maps otherwise."""
    basis = billet_basis(setup)
    cached = getattr(setup, "_billet_grid_cache", None)
    if cached is None or cached[0] is not basis.mesh:
        try:
            grid = LayeredQuadGrid(basis)
        except ValueError:
            grid = NativeQuadSampler(basis)
        setup._billet_grid_cache = (basis.mesh, grid)
    return setup._billet_grid_cache[1]


def install_fixed_heat(setup, previous=None):
    """Keep the same HeatProblem and source objects across every EM remesh."""
    p = setup.params
    if not p.fixed_heat_radial_cells:
        return
    if previous is not None:
        # Reuse the actual objects. EM remeshing never reinitializes the thermal
        # DOFs or interpolates their temperature state.
        setup.heat, setup.source = (previous.heat, previous.source)
    else:
        from scikit_femm.physics.thermal import HeatProblem
        from scikit_femm.solvers.assembly import CellCoefficientForm

        r = np.linspace(0, p.radius_m, p.fixed_heat_radial_cells + 1)
        z = np.linspace(0, p.half_length_m, p.fixed_heat_axial_cells + 1)
        mesh = MeshQuad.init_tensor(r, z).with_subdomains(
            {"billet_thermal": np.arange((len(r) - 1) * (len(z) - 1))}
        )
        mesh = mesh.with_boundaries(
            {
                "axis": lambda x: np.isclose(x[0], 0, rtol=0, atol=1e-12),
                "midplane": lambda x: np.isclose(x[1], 0, rtol=0, atol=1e-12),
                "surface": lambda x: np.isclose(x[0], p.radius_m, rtol=0, atol=1e-12),
                "end": lambda x: np.isclose(x[1], p.half_length_m, rtol=0, atol=1e-12),
            }
        )
        source = HeatSource(mesh.nelements)
        material = deepcopy(next(iter(setup.heat.materials.values())))
        material.material_name = "billet_thermal"
        material.q = source
        # The independent fixed thermal grid has no adaptive magnetic policy.
        material.mesh_policy = None
        heat = HeatProblem(
            skmesh=mesh,
            elemtype=setup.em.elemtype,
            materials={"billet_thermal": material},
            boundaries=deepcopy(setup.heat.boundaries),
            geomtype="axi",
            precision=p.heat_precision,
        )
        heat.fields["T"] = p.initial_temperature_c + 273.15
        heat.stiffness = CellCoefficientForm(heat.stiffness, "k")
        heat.mass = CellCoefficientForm(heat.mass, "rho_cp")
        setup.heat, setup.source = (heat, source)
    setup.mesh_report.update(
        thermal_cells=setup.heat.skmesh.nelements,
        thermal_dofs=int(Basis(setup.heat.skmesh, setup.heat.elemtype).N),
        thermal_mesh_policy="fixed independent tensor Q2",
        thermal_dr_m=p.radius_m / p.fixed_heat_radial_cells,
        thermal_dz_m=p.half_length_m / p.fixed_heat_axial_cells,
    )
    setup._coupling_cache = None


def overlap_operators(magnetic, thermal):
    """Integrate P0 volumes and thermal shape functions on polygon overlaps.

    Four-point Gauss rules on each Duffy triangle integrate Q2 rectangular
    thermal basis functions times the cylindrical radius exactly. No nearest
    neighbour assignment or global power rescaling is used.
    """
    try:
        old, new = LayeredQuadGrid(magnetic), LayeredQuadGrid(thermal)
        pieces = overlay_quadrature(old, new, 4)
    except ValueError:
        pieces = rectangular_target_overlay(magnetic, thermal, 4)
    em_rows = []
    th_cells = []
    volumes = []
    shape_values = []
    batch = []

    def flush():
        if not batch:
            return
        src = np.array([v[0] for v in batch])
        dst = np.array([v[1] for v in batch])
        points = np.concatenate([v[2] for v in batch], axis=1)
        weights = np.stack([v[3] * 2 * np.pi * v[2][0] for v in batch])
        n = weights.shape[1]
        corners = thermal.mesh.p[:, thermal.mesh.t[:, dst]]
        v = corners[:, 1] - corners[:, 0]
        w = corners[:, 3] - corners[:, 0]
        delta = points.reshape(2, len(batch), n) - corners[:, 0, :, None]
        det = v[0] * w[1] - v[1] * w[0]
        ref = np.array(
            [
                (delta[0] * w[1, :, None] - delta[1] * w[0, :, None]) / det[:, None],
                (v[0, :, None] * delta[1] - v[1, :, None] * delta[0]) / det[:, None],
            ]
        )
        integrated = np.array(
            [
                np.sum(thermal.elem.lbasis(ref, k)[0] * weights, axis=1)
                for k in range(thermal.Nbfun)
            ]
        ).T
        em_rows.extend(src)
        th_cells.extend(dst)
        volumes.extend(weights.sum(axis=1))
        shape_values.extend(integrated)
        batch.clear()

    for piece in pieces:
        batch.append(piece)
        if len(batch) == 512:
            flush()
    flush()
    # Both operators use the same overlaps with cylindrical weights 2*pi*r:
    # q_heat = diag(1/V_heat) C q_EM conserves integrated Joule power;
    # T_EM = diag(1/V_EM) S T_heat gives EM-cell mean temperatures.
    src = np.asarray(em_rows)
    dst = np.asarray(th_cells)
    volumes = np.asarray(volumes)
    cross = coo_matrix(
        (volumes, (dst, src)), shape=(thermal.mesh.nelements, magnetic.mesh.nelements)
    ).tocsr()
    integrated = coo_matrix(
        (
            np.asarray(shape_values).ravel(),
            (np.repeat(src, thermal.Nbfun), thermal.element_dofs[:, dst].T.ravel()),
        ),
        shape=(magnetic.mesh.nelements, thermal.N),
    ).tocsr()
    ve = np.sum(volume_weights(magnetic, "axi"), axis=1)
    vt = np.sum(volume_weights(thermal, "axi"), axis=1)
    errors = [
        np.max(abs(np.asarray(cross.sum(axis=0)).ravel() - ve) / ve),
        np.max(abs(np.asarray(cross.sum(axis=1)).ravel() - vt) / vt),
        np.max(abs(np.asarray(integrated.sum(axis=1)).ravel() - ve) / ve),
    ]
    if max(errors) > 1e-09:
        raise RuntimeError(f"Nonmatching mesh overlay failed volume closure: {errors}")
    return (
        diags(1 / vt) @ cross,
        diags(1 / ve) @ integrated,
        dict(volume_closure_relative=float(max(errors))),
    )


def coupling(setup):
    key = (id(setup.em.skmesh), id(setup.heat.skmesh))
    cached = getattr(setup, "_coupling_cache", None)
    if cached is None or cached[0] != key:
        from time import perf_counter

        started = perf_counter()
        operators = overlap_operators(
            billet_basis(setup), Basis(setup.heat.skmesh, setup.heat.elemtype)
        )
        setup._coupling_cache = (key, operators)
        setup.mesh_report["handshake"] = {
            **operators[2],
            "construction_seconds": perf_counter() - started,
        }
    return setup._coupling_cache[1]


def magnetic_temperatures(setup, temperature):
    if not setup.params.fixed_heat_radial_cells:
        return setup.heat.compute_T_elem(temperature)
    return coupling(setup)[1] @ temperature


# ============================================================================
# 5. Adaptive mesh coordination: consume the material-owned size targets
# ============================================================================


def _density_chart(r, h):
    """Exact integral of the sampled piecewise-constant size monitor."""
    edges = np.r_[r[0], (r[:-1] + r[1:]) / 2, r[-1]]
    cumulative = np.r_[0.0, np.cumsum(np.diff(edges) / h)]
    return (edges, cumulative)


def apply_front_coordinates(setup, plan):
    """Map only billet interior nodes; native Q2 uses the resulting bilinear cells."""
    if not plan.row_r:
        return
    em, heat = (setup.em, setup.heat)
    p = setup.params
    z = np.asarray(plan.row_z)
    rows = np.asarray(plan.row_r)
    logical = rows[-1]

    def mapped(mesh, vertices):
        coordinates = mesh.p.copy()
        fixed = (
            abs(coordinates[0, vertices] - p.radius_m)
            < 256 * np.finfo(float).eps * p.radius_m
        ) | (
            abs(coordinates[1, vertices] - p.half_length_m)
            < 256 * np.finfo(float).eps * p.half_length_m
        )
        vertices = vertices[~fixed]
        for value in np.unique(np.round(coordinates[1, vertices], 14)):
            selected = vertices[
                np.isclose(
                    coordinates[1, vertices],
                    value,
                    rtol=0,
                    atol=256 * np.finfo(float).eps * p.half_length_m,
                )
            ]
            k = np.clip(np.searchsorted(z, value, side="right") - 1, 0, len(z) - 2)
            t = (value - z[k]) / (z[k + 1] - z[k])
            target = (1 - t) * rows[k] + t * rows[k + 1]
            coordinates[0, selected] = np.interp(mesh.p[0, selected], logical, target)
        return replace(mesh, doflocs=coordinates)

    em.skmesh = mapped(em.skmesh, np.unique(em.skmesh.t[:, setup.em_cells]))
    if not p.fixed_heat_radial_cells:
        heat.skmesh = mapped(heat.skmesh, np.arange(heat.skmesh.nvertices))
    quality = mesh_quality(em.skmesh)
    LayeredQuadGrid(Basis(heat.skmesh, heat.elemtype))
    for problem in (em, heat):
        for form in (problem.stiffness, problem.mass):
            form.invalidate()
    setup.mesh_report["mapped_rows"] = len(z)
    setup.mesh_report["quality"] = quality
    setup.mesh_report[
        "seed_mesh_note"
    ] = "em.msh is the Gmsh logical seed; state NPZ contains the actual mapped mesh."
    if plan.local_r:
        install_local_billet(setup, plan)


def install_local_billet(setup, plan):
    """Replace the logical billet by conforming strips; keep the air interface.

    Only the fully hot prefix is rebuilt. The cold/front mesh above the cut
    retains its exact cells, avoiding a change of nonlinear P0 averaging.
    The transition's fine boundary is snapped to the original shared row.
    """
    local = quad_strip_mesh(plan.local_z, plan.local_r)
    cut = plan.local_z[-1]
    target = np.asarray(plan.row_r)[np.argmin(abs(np.asarray(plan.row_z)-cut))]
    top = np.flatnonzero(abs(local.p[1]-cut)<1e-12)
    top = top[np.argsort(local.p[0, top])]
    coordinates = local.p.copy()
    coordinates[0, top] = target
    local = replace(local, doflocs=coordinates)
    old = setup.em.skmesh
    removed = setup.em_cells[old.p[1, old.t[:, setup.em_cells]].max(axis=0)<=cut+1e-12]
    retained = np.setdiff1d(np.arange(old.nelements), removed)
    used = np.unique(old.t[:, retained])
    points = list(old.p[:, used].T)
    old_ids = np.full(old.nvertices, -1, dtype=int)
    old_ids[used] = np.arange(len(used))
    from scipy.spatial import cKDTree
    distances, neighbours = cKDTree(np.asarray(points)).query(local.p.T)
    local_ids = []
    for point, distance, neighbour in zip(local.p.T, distances, neighbours):
        if distance <= 1e-10:
            local_ids.append(int(neighbour))
        else:
            local_ids.append(len(points))
            points.append(point)
    connectivity = np.column_stack((old_ids[old.t[:, retained]], np.asarray(local_ids)[local.t]))
    exterior_ids = np.full(old.nelements, -1, dtype=int)
    exterior_ids[retained] = np.arange(len(retained))
    name = setup.billet_names[0]
    subdomains = {
        key: exterior_ids[value] for key, value in old.subdomains.items()
        if key not in setup.billet_names
    }
    old_steel = retained[np.isin(retained, setup.em_cells)]
    subdomains[name] = np.r_[exterior_ids[old_steel], np.arange(len(retained), connectivity.shape[1])]
    mesh = MeshQuad(np.ascontiguousarray(np.asarray(points).T),
                    np.ascontiguousarray(connectivity), _subdomains=subdomains)
    p = setup.params
    mesh = mesh.with_boundaries({"a0": lambda x:
        np.isclose(x[0], 0, atol=1e-12, rtol=0)
        | np.isclose(x[0], p.air_radius_m, atol=1e-12, rtol=0)
        | np.isclose(x[1], p.air_height_m, atol=1e-12, rtol=0)})
    # Every boundary edge of the billet must be axis, mid-plane, or shared
    # with air. A boundary inside the steel/air interface would be a crack.
    boundary_mid = mesh.p[:, mesh.facets[:, mesh.boundary_facets()]].mean(axis=1)
    crack = ((boundary_mid[0] > 1e-12) & (boundary_mid[0] < p.radius_m+1e-12)
             & (boundary_mid[1] > 1e-12) & (boundary_mid[1] <= p.half_length_m+1e-12))
    if np.any(crack):
        raise RuntimeError("Adaptive billet does not conform to the surrounding air mesh.")
    setup.em.skmesh = mesh
    setup.em.materials = {key: value for key, value in setup.em.materials.items()
                          if key not in setup.billet_names or key == name}
    setup.billet_names = (name,)
    setup.em_cells = subdomains[name]
    setup.interfaces = []
    for form in (setup.em.stiffness, setup.em.mass):
        form.invalidate()
    grid = billet_grid(setup)
    counts = [dict(z_m=float(z), cells=len(grid.trace(z)[0])) for z in grid.z]
    setup.mesh_report.update(
        em_cells=int(mesh.nelements), em_dofs=int(Basis(mesh, setup.em.elemtype).N),
        quality=mesh_quality(mesh), radial_topology="independent axial rows, conforming quad transitions",
        radial_cells_by_z=counts, local_remesh_cut_z_m=float(cut),
        retained_steel_cells=len(old_steel), rebuilt_steel_cells=int(local.nelements),
        materials={name: dict(cells=len(setup.em_cells),
            radial_cells_min=min(row["cells"] for row in counts),
            radial_cells_max=max(row["cells"] for row in counts))},
        seed_mesh_note="em.msh is the logical boundary seed; NPZ contains actual vertices and connectivity.",
    )


def billet_coefficients(setup, field):
    """Restrict shared native DOFs by element identity, without interpolation."""
    em = Basis(setup.em.skmesh, setup.em.elemtype)
    heat = billet_basis(setup)
    mapping = np.full(heat.N, -1, dtype=int)
    mapping[heat.element_dofs.ravel()] = em.element_dofs[:, setup.em_cells].ravel()
    return np.asarray(field)[mapping]


def magnetic_seed(setup, field, target_basis):
    """Native complex interpolation; no nearest-point transfer or differentiation."""
    points = target_basis.doflocs
    p = setup.params
    inside = (points[0] <= p.radius_m + 64 * np.finfo(float).eps) & (
        points[1] <= p.half_length_m + 64 * np.finfo(float).eps
    )
    result = np.empty(target_basis.N, dtype=np.asarray(field).dtype)
    result[inside] = billet_grid(setup).sample(
        billet_coefficients(setup, field), points[:, inside]
    )
    em = Basis(setup.em.skmesh, setup.em.elemtype)
    exterior = np.setdiff1d(np.arange(setup.em.skmesh.nelements), setup.em_cells)
    mesh = setup.em.skmesh.restrict(exterior, skip_boundaries=True)
    external = Basis(mesh, setup.em.elemtype)
    mapping = np.full(external.N, -1, dtype=int)
    mapping[external.element_dofs.ravel()] = em.element_dofs[:, exterior].ravel()
    from scikit_femm.mesh.sampling import NativeQuadSampler

    result[~inside] = NativeQuadSampler(external)(
        np.asarray(field)[mapping], points[:, ~inside]
    )
    return result


def skin_depth(params, law, conductivity, temperature, bmag):
    t, b = np.broadcast_arrays(temperature, bmag)
    nu = law.reluctivity(n_elements=t.size, T=t.ravel(), Bmag=b.ravel()).reshape(
        t.shape
    )
    return np.sqrt(2 * nu.real / (2 * np.pi * params.frequency_hz * conductivity(t)))


def billet_mesh_policy(setup):
    """The steel region owns the physical rule used by the coordinator."""
    return setup.em.materials[setup.billet_names[0]].mesh_policy


def sizing_view(setup, parameters, controls):
    """Study-only policy variant sharing the accepted mesh and FE operators.

    Copy material containers so a paired experiment cannot change the policy
    stored on the reference state. No mesh, field or constitutive law is copied.
    """
    view = copy(setup)
    view.params = parameters
    view.em = copy(setup.em)
    view.em.materials = dict(setup.em.materials)
    for name in setup.billet_names:
        material = copy(setup.em.materials[name])
        material.mesh_policy = replace(
            material.mesh_policy, parameters=parameters, controls=controls
        )
        view.em.materials[name] = material
    return view


def monitors(setup, temperature, field):
    """Sample native fields; obtain physical sizes from the material policy."""
    p = setup.params
    c = billet_mesh_policy(setup).controls
    grid = billet_grid(setup)
    thermal = LayeredQuadGrid(Basis(setup.heat.skmesh, setup.heat.elemtype))
    r = np.linspace(
        0, p.radius_m, max(601, int(np.ceil(4 * p.radius_m / c.transition_dr_m)) + 1)
    )
    z = np.sort(np.r_[grid.z, (grid.z[1:] + grid.z[:-1]) / 2])
    coefficients = billet_coefficients(setup, field)
    law = setup.em.materials[setup.billet_names[0]].constitutive_model
    tcells = magnetic_temperatures(setup, temperature)
    bcells = setup.em.compute_Bmag_elem(field)[setup.em_cells]
    mucells = (
        1 / (MU0 * law.reluctivity(n_elements=len(tcells), T=tcells, Bmag=bcells)).real
    )
    samples = []
    details = []
    for zz in z:
        points = np.array([r, np.full_like(r, zz)])
        value, dr, dz = grid.operators(points)
        av = value @ coefficients
        radial = dr @ coefficients
        bz = radial + np.divide(av, r, out=radial.copy(), where=r != 0)
        b = np.sqrt(abs(dz @ coefficients) ** 2 + abs(bz) ** 2)
        cells, left, right = grid.trace(zz)
        centers = (left + right) / 2
        mu_monitor = np.interp(r, centers, mucells[cells])
        targets = evaluate_mesh_policy(
            setup.em.materials[setup.billet_names[0]],
            MeshState(points, {
                "T": thermal.sample(temperature, points),
                "Bmag": b,
                "mu_r": mu_monitor,
            }),
        )
        h = targets.element_sizes[0]
        info = dict(targets.diagnostics)
        indices = np.clip(np.searchsorted(right, r, side="right"), 0, len(cells) - 1)
        widths = (right - left)[indices]
        surface_points = r >= info["surface"][0]
        info["max_surface_band_ratio"] = float(
            np.max(widths[surface_points] / (info["delta_surface"] / 3))
        )
        info["max_skin_band_ratio"] = float(np.max(widths / info.pop("band_limit")))
        info["max_ungraded_physical_ratio"] = float(
            np.max(widths / info.pop("ungraded_limit"))
        )
        info["worst_r_m"] = float(r[np.argmax(widths / h)])
        samples.append(h)
        details.append(dict(z_m=float(zz), **info))
    return (grid, r, z, np.array(samples), details)


def coverage(grid, r, z, samples):
    worst = 0.0
    for zz, h in zip(z, samples):
        cells, left, right = grid.trace(zz)
        indices = np.clip(np.searchsorted(right, r, side="right"), 0, len(cells) - 1)
        worst = max(worst, float(np.max((right - left)[indices] / h)))
    return worst


def mesh_assessment(setup, temperature, field):
    grid, r, z, samples, details = monitors(setup, temperature, field)
    radial = np.concatenate([right-left for zz in z for cells,left,right in [grid.trace(zz)]])
    return dict(
        max_radial_size_ratio=coverage(grid, r, z, samples),
        max_skin_band_ratio=max((d["max_skin_band_ratio"] for d in details)),
        max_surface_band_ratio=max(d["max_surface_band_ratio"] for d in details),
        max_ungraded_physical_ratio=max(
            (d["max_ungraded_physical_ratio"] for d in details)
        ),
        dr_min_m=float(radial.min()),
        dr_max_m=float(radial.max()),
        dz_min_m=float(np.diff(grid.z).min()),
        dz_max_m=float(np.diff(grid.z).max()),
        monitor=details,
    )


def end_bands(r, end, min_width=4e-05):
    """Merge CAD slivers by refining the whole merged band, never coarsening.

    Geometry deduplicates vertices within 1e-5 model units. A terminal half
    monitor sample can be smaller, even though the interior sample spacing
    exceeds that tolerance. Four tolerances provide a geometric margin.
    """
    cuts = np.flatnonzero(end[1:] != end[:-1]) + 1
    bounds = np.r_[r[0], (r[cuts - 1] + r[cuts]) / 2, r[-1]]
    result = [
        [a, b, float(end[min(np.searchsorted(r, (a + b) / 2), len(r) - 1)])]
        for a, b in zip(bounds[:-1], bounds[1:])
    ]
    while len(result) > 1:
        narrow = next(
            (i for i, (a, b, h) in enumerate(result) if b - a < min_width), None
        )
        if narrow is None:
            break
        i = narrow
        j = (
            1
            if i == 0
            else i - 1
            if i == len(result) - 1
            else min((i - 1, i + 1), key=lambda k: abs(result[k][2] - result[i][2]))
        )
        a, b = sorted((i, j))
        merged = [result[a][0], result[b][1], min(result[a][2], result[b][2])]
        result[a : b + 1] = [merged]
    return result


def end_trace_plan(r, target, requested):
    """Allocate the requested common count after conservative CAD merging.

    Merging can extend a tiny target over a wider band. Its added density
    already contributes to the shared count, so it must enter the scaling
    denominator. Using the unmerged density multiplies that extra cost.
    """
    base = 1e-05
    quantized = base * 2 ** np.floor(np.log2(target / base))
    merged = end_bands(r, quantized)
    merged_density = sum(((b - a) / size for a, b, size in merged))
    factor = max(1.0, requested / merged_density)
    seed = []
    bands = []
    for j, (a, b, size) in enumerate(merged):
        n = max(2, int(2 * np.ceil((b - a) / size * factor / 2)))
        bands.append((a, b, np.nextafter((b - a) / n, np.inf)))
        seed.extend(np.linspace(a, b, n + 1)[:-1])
    return (np.r_[seed, r[-1]], bands)


def local_plan(
    setup,
    temperature,
    previous=None,
    *,
    field=None,
):
    """One lagged prediction; equidistribute inverse size with a size reserve.

    Fully hot traces activate independent radial row counts and conforming
    transitions. Before that, the original shared-row construction is retained.
    The physical skin/shell monitors and prediction reserve are identical.
    """
    c = billet_mesh_policy(setup).controls
    grid, r, z, samples, details = monitors(setup, temperature, field)
    ratio = coverage(grid, r, z, samples)
    hs = []
    for i in range(len(grid.z)):
        nearby = samples[max(0, 2 * i - 1) : min(len(samples), 2 * i + 2)]
        # Reserve resolution for front motion during the next time interval.
        hs.append(c.size_reserve * np.min(nearby, axis=0))
    hs = np.array(hs)
    # Equidistribute integral(1/h dr); a shared count keeps axial rows conforming.
    charts = [_density_chart(r, h) for h in hs]
    requested = int(2 * np.ceil(max((chart[-1][-1] for chart in charts)) / 2))
    # The material owns the trigger, including coarsening hysteresis. Local
    # moving rows require redistribution even if their cell count is unchanged.
    old_count = len(grid.trace(0.)[0])
    material = setup.em.materials[setup.billet_names[0]]
    assessment = RemeshAssessment(
        max_size_ratio=ratio, current_count=old_count, requested_count=requested,
        redistribution_required=bool(
            previous is not None and (previous.local_r
                or (c.local_radial_counts and details[0]["front"] is None))
        ),
    )
    if previous is not None:
        decision = evaluate_remesh_policy(material, assessment)
        if not decision.remesh:
            return replace(previous, reason=decision.reason, remesh_decision=decision)
    seed, bands = end_trace_plan(r, hs[-1], requested)
    n = len(seed) - 1
    rows = [np.interp(np.linspace(0, cv[-1], n + 1), cv, rr) for rr, cv in charts]
    rows[-1] = seed
    plan = CurieMeshPlan(
        _seed_regions(setup.params, bands),
        None,
        None,
        "local skin/Curie shell moved",
        tuple(map(float, grid.z)),
        tuple((tuple(map(float, row)) for row in rows)),
    )
    if c.local_radial_counts:
        plan = local_strip_plan(setup, c, grid, r, samples, details, plan)
    # An unchanged proposal never causes another rebuild. The coordinator only
    # executes this policy recommendation; it does not duplicate trigger rules.
    decision = evaluate_remesh_policy(material, replace(
        assessment, plan_changed=previous is None or plan.signature != previous.signature,
    ))
    return replace(plan, remesh_decision=decision)


def local_strip_plan(setup, c, grid, r, samples, details, shared):
    """Coarsen the hot prefix; keep the shared cold/front cells unchanged.

    Two original axial cells separate the last rebuilt row from the first
    cold trace. Count transitions happen inside hot material. The common
    fine count is imposed only at that joining row, not throughout the bulk.
    """
    # Include mid-row probes too: an isolated cold pocket between two hot
    # vertex rows must not be swallowed by the coarsened prefix.
    first_sample = next((i for i, d in enumerate(details) if d["front"] is not None), len(details))
    first_cold = (first_sample+1)//2
    # Once the whole billet is hot, the shared count is already small. Its
    # fast layered maps were slightly cheaper in the fully hot control, so
    # return to that simple topology instead of keeping transition machinery.
    if first_sample == len(details):
        return shared
    cut = 2*((first_cold-2)//2)
    if cut < 6:
        return shared
    indices = list(range(0, cut+1, 2))
    heights = grid.z[indices]
    targets = []
    for i in indices:
        neighbours = samples[max(0, 2*i-2):min(len(samples), 2*i+3)]
        targets.append(c.size_reserve * np.min(neighbours, axis=0))
    charts = [_density_chart(r, h) for h in targets]
    counts = np.maximum(2, np.ceil([chart[1][-1]/2 for chart in charts]).astype(int))
    counts[-1] = (len(shared.row_r[cut])-1)//2
    for i in range(len(counts)-2, -1, -1):
        counts[i] = max(counts[i], int(np.ceil(counts[i+1]/2)))
    for i in range(1, len(counts)-1):
        counts[i] = max(counts[i], int(np.ceil(counts[i-1]/2)))
    rows = [np.interp(np.linspace(0, cv[-1], int(n)+1), cv, rr)
            for n, (rr, cv) in zip(counts, charts)]
    rows[-1] = np.asarray(shared.row_r[cut])[::2]
    return replace(shared,
        reason="local hot radial counts; unchanged cold/front cells",
        local_z=tuple(map(float, heights)),
        local_r=tuple(tuple(map(float, row)) for row in rows),
    )


# ============================================================================
# 6. Nonlinear magnetic/thermal solves, physical power and raw profiles
# ============================================================================


def transfer_joule_source(setup, report):
    """Average EM-cell losses, then conservatively transfer to fixed heat cells."""
    values = np.zeros(setup.em.skmesh.nelements)
    for name, sample in report.samples.items():
        values[setup.em.skmesh.subdomains[name]] = np.sum(
            sample.weights * sample.power_density, axis=1
        ) / np.sum(sample.weights, axis=1)
    setup.source.values = values[setup.em_cells]
    if setup.params.fixed_heat_radial_cells:
        setup.source.values = coupling(setup)[0] @ setup.source.values
    basis = Basis(setup.heat.skmesh, setup.heat.elemtype)
    thermal_power = float(
        np.sum(volume_weights(basis, "axi") * setup.source.values[:, None])
    )
    error = abs(thermal_power - report.total) / max(
        abs(report.total), np.finfo(float).tiny
    )
    if error > 1e-10:
        raise RuntimeError(f"Parent-cell Joule transfer lost power: {error:.3e}.")
    return error


def solve_magnetic_state(setup, temperature, previous=None, *, linear_solver=None):
    counters = (
        "factorizations",
        "krylov_iterations",
        "direct_recoveries",
        "solve_seconds",
    )
    before = {key: getattr(linear_solver, key, 0) for key in counters}
    em, p = (setup.em, setup.params)
    temperatures = np.full(em.skmesh.nelements, p.initial_temperature_c + 273.15)
    temperatures[setup.em_cells] = magnetic_temperatures(setup, temperature)
    em.fields["T"] = temperatures
    for name in setup.billet_names:
        em.materials[name].Sigma = setup.conductivity(
            temperatures[em.skmesh.subdomains[name]]
        )
    # At t=0 damp 20 Picard updates by 0.1 before Newton. Every later solve
    # starts from the preceding accepted A, interpolated only after remeshing.
    cold_start = (
        previous is None and p.em_cold_picard_steps > 0 and (p.em_method == "newton")
    )
    method = "hybrid" if cold_start else p.em_method
    solver = Solver(
        em,
        initial_solution=previous,
        max_iter=p.max_iter,
        relaxation=0.1,
        adaptive_relaxation=False,
        linear_solver=linear_solver,
        hybrid_picard_steps=p.em_cold_picard_steps if cold_start else 3,
        nonlinear_method=method if method in ("newton", "hybrid") else "picard",
    )
    field = solver.solve_step(0)
    report = dict(solver.step_reports[-1])
    report["linear_backend"] = (
        type(linear_solver).__name__ if linear_solver is not None else "default"
    )
    for key in counters:
        report["linear_" + key] = getattr(linear_solver, key, 0) - before[key]
    return (field, report)


def thermal_balance(setup, old, new, dt):
    """Accepted backward-Euler algebraic balance, without claiming enthalpy exactness."""
    heat = setup.heat
    mass = heat.M_linear + heat.M_nonlinear
    storage = float(np.sum(mass @ ((new - old) / dt)))
    # Assembled domains are halves; reported watts refer to the full device.
    kb, rb, _, _ = heat.assemble_boundaries(u_iter=new)
    loss = float(np.sum(kb @ new - rb))
    power = float(np.sum(heat.rhs_total))
    return dict(
        storage_w=2 * storage,
        boundary_loss_w=2 * loss,
        source_w=2 * power,
        balance_relative=abs(storage + loss - power) / max(abs(power), 1.0),
    )


def radial_profile(setup, temperature, field, *, count=601, radii=None):
    """Native mid-plane Q2 traces, without smoothing elementwise field jumps."""
    r = (
        np.linspace(0, setup.params.radius_m, count)
        if radii is None
        else np.asarray(radii)
    )
    count = len(r)
    points = np.array([r, np.zeros_like(r)])
    grid = billet_grid(setup)
    value, dr, dz = grid.operators(points)
    tq = LayeredQuadGrid(Basis(setup.heat.skmesh, setup.heat.elemtype)).sample(
        temperature, points
    )
    coefficients = billet_coefficients(setup, field)
    b = magnetic_components(
        value @ coefficients,
        np.array([dr @ coefficients, dz @ coefficients]),
        points,
        "axi",
    )
    bq = np.sqrt(np.sum(abs(b) ** 2, axis=0))
    model = setup.em.materials[setup.billet_names[0]].constitutive_model
    mu = 1 / (MU0 * model.reluctivity(n_elements=count, Bmag=bq, T=tq))
    return dict(radius_m=r, temperature_c=tq - 273.15, mu_r=mu, b_rms_t=bq)


# ============================================================================
# 7. Accepted-state files and single-writer protection
# ============================================================================


def _write_json(path, content):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(content, indent=2, allow_nan=False), encoding="utf-8"
    )
    temporary.replace(path)


def _fingerprint(setup):
    digest = hashlib.sha256()
    for value in (
        setup.em.skmesh.p,
        setup.em.skmesh.t,
        setup.heat.skmesh.p,
        setup.heat.skmesh.t,
    ):
        digest.update(np.ascontiguousarray(value).tobytes())
    return digest.hexdigest()


@contextmanager
def _output_lock(directory):
    """OS-released single-writer lock, including after an interrupted process."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".run.lock").open("a+b") as stream:
        if stream.tell() == 0:
            stream.write(b"0")
            stream.flush()
        stream.seek(0)
        try:
            if os.name == "nt":
                import msvcrt

                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as error:
            raise FileExistsError(
                f"Another TEAM36 writer is using {directory}."
            ) from error
        try:
            yield
        finally:
            stream.seek(0)
            if os.name == "nt":
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


@dataclass
class AdaptiveTeam36Result:
    setup: object
    temperature: np.ndarray
    field: np.ndarray
    diagnostics: list
    remesh_events: list
    output_directory: Path


def _save_state(path, setup, t, field, plan, step, *, restart_data=None):
    temporary = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        temporary,
        step=step,
        temperature=t,
        field=field,
        em_p=setup.em.skmesh.p,
        em_t=setup.em.skmesh.t,
        heat_p=setup.heat.skmesh.p,
        heat_t=setup.heat.skmesh.t,
        seed_regions=json.dumps([asdict(v) for v in plan.seed_regions]),
        mesh_sha256=_fingerprint(setup),
        row_z=np.asarray(plan.row_z),
        row_r=np.asarray(plan.row_r),
        local_z=np.asarray(plan.local_z),
        local_r=json.dumps(plan.local_r),
        em_subdomains=json.dumps({name: cells.tolist() for name, cells in setup.em.skmesh.subdomains.items()}),
        em_boundaries=json.dumps({name: facets.tolist() for name, facets in setup.em.skmesh.boundaries.items()}),
        billet_names=json.dumps(setup.billet_names),
        phase_cells=json.dumps(
            {
                name: cells.tolist()
                for name, cells in setup.heat.skmesh.subdomains.items()
            }
        ),
        mesh_report=json.dumps(setup.mesh_report),
        restart_data=json.dumps(restart_data),
    )
    temporary.replace(path)


def saved_seed_regions(saved, parameters):
    """Read policy geometry; migrate older named-patch checkpoints on input."""
    if "seed_regions" in saved:
        result = []
        for region in json.loads(str(saved["seed_regions"])):
            settings = dict(region["settings"])
            structured = settings["structured"]
            settings["structured"] = None if structured is None else StructuredMeshPolicy(**structured)
            settings["refinements"] = tuple(BoxRefinement(**v) for v in settings["refinements"])
            settings["regions"] = ()
            result.append(MeshRegion(tuple(region["bounds"]), ResolvedMeshPolicy(**settings)))
        return tuple(result)
    # Old names/phases were meshing labels, not different steel laws.
    return tuple(
        MeshRegion(tuple(v["bounds"]), seed_mesh_policy(
            parameters, v["bounds"], radial_size=v["dr_m"], axial_size=v["dz_m"]
        ).resolve(parameters.bulk_dz_m))
        for v in json.loads(str(saved["layout"]))
    )


def restore_saved_mesh(setup, saved):
    """Restore actual connectivity too; legacy files used the Gmsh seed's cells."""
    if "em_subdomains" in saved:
        subdomains = {name: np.asarray(cells, dtype=int)
                      for name, cells in json.loads(str(saved["em_subdomains"])).items()}
        boundaries = {name: np.asarray(facets, dtype=int)
                      for name, facets in json.loads(str(saved["em_boundaries"])).items()}
        names = tuple(json.loads(str(saved["billet_names"])))
        setup.em_cells = np.sort(np.concatenate([subdomains[name] for name in names]))
        subdomains = {name: cells for name, cells in subdomains.items() if name not in names}
        subdomains["billet"] = setup.em_cells
        setup.em.skmesh = MeshQuad(saved["em_p"].copy(), saved["em_t"].copy(),
                                   _subdomains=subdomains, _boundaries=boundaries)
        setup.billet_names = BILLET_NAMES
        setup.interfaces = []
    else:
        setup.em.skmesh = replace(setup.em.skmesh, doflocs=saved["em_p"].copy())
    setup.heat.skmesh = replace(setup.heat.skmesh, doflocs=saved["heat_p"].copy())
    if _fingerprint(setup) != str(saved["mesh_sha256"]):
        raise ValueError("Saved state mesh fingerprint mismatch.")
    setup.mesh_report = json.loads(str(saved["mesh_report"]))
    setup.mesh_report.pop("patches", None)
    setup.mesh_report.pop("logical_seed_patches", None)
    setup.mesh_report.setdefault("materials", {}).setdefault(
        "billet", dict(cells=len(setup.em_cells), seed_regions=len(billet_mesh_policy(setup).seed_regions))
    )


# ============================================================================
# 8. Time grid, initial cold solve and the readable multiphysics time loop
# ============================================================================


def publication_times(end=250.0, *, step=0.5, late_start=200.0, late_step=1.0):
    """0.2 s through 1 s, 0.5 s through 200 s, then 1 s; exact observations."""
    if any(not np.isfinite(v) or v <= 0 for v in (end, step, late_start, late_step)):
        raise ValueError("Time limits and increments must be positive and finite.")
    if late_start <= 1:
        raise ValueError("The late stage must start after 1 s.")
    early_end = min(end, 1.0)
    early = np.arange(int(np.ceil(early_end / 0.2))) * 0.2
    middle_end = min(end, late_start)
    middle = 1.0 + step * np.arange(
        1, int(np.ceil(max(0.0, middle_end - 1.0) / step)) + 1
    )
    late = late_start + late_step * np.arange(
        1, int(np.ceil(max(0.0, end - late_start) / late_step)) + 1
    )
    return np.unique(
        np.round(
            np.r_[
                early[early < early_end],
                early_end,
                middle[middle < middle_end],
                middle_end,
                late[late < end],
                end,
                [v for v in OBSERVATIONS if v <= end],
            ],
            12,
        )
    )


def remesh_state(setup, temperature, field, plan, *, output_directory):
    """Change only the EM mesh; retain the identical HeatProblem and T vector."""
    candidate = build_team36(
        setup.params, output_directory=output_directory,
        mesh_policy=replace(billet_mesh_policy(setup), seed_regions=plan.seed_regions),
    )
    apply_front_coordinates(candidate, plan)
    install_fixed_heat(candidate, previous=setup)
    # Interpolate complex A onto new native Q2 DOFs solely as a Newton seed.
    # This does not transfer heat: T stays on the identical fixed thermal mesh.
    seed = magnetic_seed(
        setup, field, Basis(candidate.em.skmesh, candidate.em.elemtype)
    )
    return candidate, temperature, seed, dict(
        energy_relative=0.0,
        quadrature_relative=0.0,
        thermal_state_transfer="none: identical fixed mesh and coefficients",
    )


def _thermal_mesh_hash(setup):
    digest = hashlib.sha256()
    for array in (setup.heat.skmesh.p, setup.heat.skmesh.t):
        digest.update(array.tobytes())
    return digest.hexdigest()


def print_step(row, total, remeshes):
    """One flushed progress line after each accepted physical state."""
    print(
        f"[{row['step']:3d}/{total}] t={row['time_s']:7.2f} s | "
        f"T_axis={row['center_c']:8.2f} C | "
        f"T_surface={row['surface_c']:8.2f} C | "
        f"T_max={row['temperature_max_c']:8.2f} C | "
        f"P={row['power_w']/1000:8.3f} kW | "
        f"EM cells={row['em_cells']:6d} | "
        f"compute={row['advance_compute_seconds']:6.1f} s | remeshes={remeshes}",
        flush=True,
    )


def run_simulation(p, c, times, destination, *, resume=False, stop_after_time=None):
    """The actual staggered multiphysics loop, without benchmark-module calls.

    At state n: solve EM(T_n), conserve its heat source on the fixed grid,
    save/print the state, and advance heat using that source. Predict the
    next EM mesh from (T_n,A_n), then interpolate A_n solely as a Newton
    seed. There is no same-time mesh correction or thermal remapping.
    Caller holds _output_lock throughout simulation and final export.
    """
    destination = Path(destination)
    started = perf_counter()
    checkpoint = destination / "checkpoint.npz"
    config = dict(
        parameters=asdict(p),
        controls=asdict(c),
        remesh_trigger=asdict(steel_mesh_policy(p, c).remesh_trigger),
        times=times.tolist(),
        phasors="RMS exp(+j omega t)",
        integrals="full billet",
        initial_state="uniform",
    )
    if not resume and (checkpoint.exists() or (destination / "metadata.json").exists()):
        raise FileExistsError(
            "Existing run found. Use --resume or select a fresh --output directory."
        )
    rows, events = [], []
    first, energy, elapsed = 0, 0.0, 0.0

    if resume:
        recorded = json.loads((destination / "metadata.json").read_text())
        # Older runs used these exact hard-coded thresholds. Only that legacy
        # default is supplied when metadata predates material-owned triggers.
        recorded.setdefault("remesh_trigger", asdict(RemeshTrigger(max_size_ratio=1 + 1e-8)))
        # Older checkpoints predate local topology. Preserve their shared-row
        # policy during continuation rather than silently changing the model.
        if "local_radial_counts" not in recorded["controls"]:
            recorded["controls"]["local_radial_counts"] = False
            c = replace(c, local_radial_counts=False)
            config["controls"] = asdict(c)
        if recorded != config:
            raise ValueError(
                "Resume requires exactly the same parameters, mesh policy and time grid."
            )
        with np.load(checkpoint, allow_pickle=False) as saved:
            first = int(saved["step"])
            temperature = saved["temperature"].copy()
            seed = saved["field"].copy()
            regions = saved_seed_regions(saved, p)
            plan = CurieMeshPlan(
                regions,
                None,
                None,
                "restart",
                tuple(saved["row_z"]),
                tuple(tuple(v) for v in saved["row_r"]),
                tuple(saved["local_z"]) if "local_z" in saved else (),
                tuple(tuple(v) for v in json.loads(str(saved["local_r"]))) if "local_r" in saved else (),
            )
            setup = build_team36(
                p,
                output_directory=destination / f"mesh_restart_{first:04d}",
                mesh_policy=replace(steel_mesh_policy(p, c), seed_regions=regions),
            )
            restore_saved_mesh(setup, saved)
            restart = json.loads(str(saved["restart_data"]))
        rows = restart["rows"][: first + 1]
        events = [v for v in restart["events"] if v["step"] <= first]
        energy, elapsed = rows[-1]["energy_j"], restart["elapsed_s"]
        if first == len(times) - 1:
            print(
                "The simulation is already complete; refreshing final exports.",
                flush=True,
            )
            return AdaptiveTeam36Result(
                setup, temperature, seed, rows, events, destination
            )
    else:
        policy = steel_mesh_policy(p, c)
        plan = policy.initial_plan(p.initial_temperature_c)
        setup = build_team36(
            p, output_directory=destination / "mesh_0000",
            mesh_policy=replace(policy, seed_regions=plan.seed_regions),
        )
        temperature = np.full(
            Basis(setup.heat.skmesh, setup.heat.elemtype).N,
            p.initial_temperature_c + 273.15,
        )
        seed = None

    _write_json(destination / "metadata.json", config)
    fixed_heat_hash = _thermal_mesh_hash(setup)
    em_linear, heat_linear = RecycledLUSolver(), RecycledLUSolver()
    balance = dict(
        storage_w=0.0,
        boundary_loss_w=0.0,
        source_w=0.0,
        balance_relative=0.0,
        heat_residual=0.0,
        heat_iterations=0,
        heat_seconds=0.0,
        heat_jacobians=0,
        heat_jacobian_nnz=0,
    )
    interval_started = perf_counter()

    for step in range(first, len(times)):
        state_started = perf_counter()
        if resume and step == first:
            # Restore the accepted field exactly. Re-solving it could change
            # the next source slightly while retaining the old energy ledger.
            temperatures = np.full(
                setup.em.skmesh.nelements, p.initial_temperature_c + 273.15
            )
            temperatures[setup.em_cells] = magnetic_temperatures(setup, temperature)
            setup.em.fields["T"] = temperatures
            for name in setup.billet_names:
                setup.em.materials[name].Sigma = setup.conductivity(
                    temperatures[setup.em.skmesh.subdomains[name]]
                )
            field = seed
            em_report = dict(
                residual=rows[-1]["em_residual"],
                iterations=0,
                seconds=0.0,
                method="restored accepted checkpoint",
            )
        else:
            field, em_report = solve_magnetic_state(
                setup, temperature, seed, linear_solver=em_linear
            )
        # Instantaneous ratios are diagnostics, not triggers for same-time mesh
        # corrections, which previously caused mesh/solution cycling.
        monitor = mesh_assessment(setup, temperature, field)
        setup.mesh_report["local_skin"] = monitor
        _write_json(
            destination / f"mesh_checks_{step:04d}.json",
            dict(
                time_s=float(times[step]),
                policy="previous accepted state; no same-time mesh corrections",
                checks=[
                    dict(
                        corrections=0,
                        em_dofs=len(field),
                        max_radial_size_ratio=monitor["max_radial_size_ratio"],
                        max_skin_band_ratio=monitor["max_skin_band_ratio"],
                    )
                ],
            ),
        )
        losses = JouleLossEvaluator(setup.em, materials=setup.billet_names).evaluate(
            field, convention="rms"
        )
        # RMS losses are already time averages: no extra factor 1/2.
        # Do not double the half-domain source, only the reported device power.
        transfer_error = transfer_joule_source(setup, losses)
        profile = radial_profile(setup, temperature, field)
        if _thermal_mesh_hash(setup) != fixed_heat_hash:
            raise RuntimeError(
                "Fixed thermal mesh invariant violated; state not accepted."
            )

        row = dict(
            step=step,
            time_s=float(times[step]),
            power_w=float(2 * losses.total),
            energy_j=float(energy),
            center_c=float(profile["temperature_c"][0]),
            surface_c=float(profile["temperature_c"][-1]),
            temperature_max_c=float(np.max(temperature) - 273.15),
            em_residual=em_report["residual"],
            em_iterations=em_report["iterations"],
            em_seconds=em_report["seconds"],
            em_method=em_report["method"],
            em_jacobians=em_report.get("jacobians", 0),
            em_jacobian_nnz=em_report.get("jacobian_nnz", 0),
            em_newton_fallbacks=em_report.get("newton_fallbacks", 0),
            em_linear_backend=em_report.get("linear_backend", "unknown"),
            em_linear_krylov_iterations=em_report.get("linear_krylov_iterations", 0),
            em_linear_factorizations=em_report.get("linear_factorizations", 0),
            em_linear_direct_recoveries=em_report.get("linear_direct_recoveries", 0),
            em_linear_seconds=em_report.get("linear_solve_seconds"),
            em_total_seconds=em_report["seconds"],
            em_total_iterations=em_report["iterations"],
            state_em_mesh_seconds=perf_counter() - state_started,
            em_dofs=len(field),
            thermal_dofs=len(temperature),
            em_cells=setup.em.skmesh.nelements,
            thermal_cells=setup.heat.skmesh.nelements,
            transfer_relative=transfer_error,
            interface_jump_l2=max(
                (i.l2_norm(i.evaluate(field).jump) for i in setup.interfaces),
                default=0.0,
            ),
            radial_size_ratio=monitor["max_radial_size_ratio"],
            skin_band_ratio=monitor["max_skin_band_ratio"],
            dr_min_m=monitor["dr_min_m"],
            dr_max_m=monitor["dr_max_m"],
            dz_min_m=monitor["dz_min_m"],
            dz_max_m=monitor["dz_max_m"],
            mesh_acceptance_reason="lagged_mesh_diagnostic_only",
            acceptance_probe_seconds=0.0,
            acceptance_temperature_bound_K=None,
            acceptance_power_relative=None,
            thermal_mesh_sha256=fixed_heat_hash,
            **balance,
        )
        row["advance_compute_seconds"] = perf_counter() - interval_started
        if resume and step == first:
            row.update(rows[-1])
        rows = rows[:step] + [row]

        # Atomic accepted checkpoints allow Ctrl+C without losing the last state.
        _save_state(
            destination / f"state_{step:04d}.npz", setup, temperature, field, plan, step
        )
        _save_state(
            checkpoint,
            setup,
            temperature,
            field,
            plan,
            step,
            restart_data=dict(
                rows=rows, events=events, elapsed_s=elapsed + perf_counter() - started
            ),
        )
        np.savetxt(
            destination / f"profile_{step:04d}.csv",
            np.column_stack(list(profile.values())),
            delimiter=",",
            header=",".join(profile),
            comments="",
        )
        _write_json(
            destination / "ledger.json",
            dict(
                rows=rows, events=events, elapsed_s=elapsed + perf_counter() - started
            ),
        )
        _write_json(
            destination / "progress.json",
            dict(
                step=step,
                time_s=float(times[step]),
                completed=step == len(times) - 1,
                em_dofs=len(field),
                power_w=row["power_w"],
            ),
        )
        with (destination / "diagnostics.csv").open(
            "w", newline="", encoding="utf-8"
        ) as stream:
            writer = csv.DictWriter(stream, fieldnames=list(row))
            writer.writeheader()
            writer.writerows(rows)
        print_step(row, len(times) - 1, len(events))
        if step == len(times) - 1 or (
            stop_after_time is not None and times[step] >= stop_after_time
        ):
            break

        interval_started = perf_counter()
        dt = float(times[step + 1] - times[step])
        # Staggered backward Euler: q(A_n,T_n) heats T_n -> T_(n+1).
        # Thermal coefficients and boundary losses use Newton at T_(n+1).
        heat_solver = Solver(
            setup.heat,
            times=times[step : step + 2],
            initial_solution=temperature,
            max_iter=p.max_iter,
            relaxation=0.7,
            adaptive_relaxation=True,
            linear_solver=heat_linear,
            nonlinear_method="newton",
        )
        next_temperature = heat_solver.solve_step(1, u_prev=temperature, transient=True)
        balance = thermal_balance(setup, temperature, next_temperature, dt)
        heat_report = heat_solver.step_reports[-1]
        balance.update(
            heat_residual=heat_report["residual"],
            heat_iterations=heat_report["iterations"],
            heat_seconds=heat_report["seconds"],
            heat_jacobians=heat_report.get("jacobians", 0),
            heat_jacobian_nnz=heat_report.get("jacobian_nnz", 0),
        )

        # Prediction uses T_n,A_n, not the unsolved mixture T_(n+1),A_n.
        next_plan = local_plan(setup, temperature, previous=plan, field=field)
        seed = field
        if next_plan.remesh_decision.remesh:
            remesh_started = perf_counter()
            candidate, next_temperature, seed, transfer = remesh_state(
                setup,
                next_temperature,
                field,
                next_plan,
                output_directory=destination / f"mesh_{step + 1:04d}",
            )
            events.append(
                dict(
                    step=step + 1,
                    time_s=float(times[step + 1]),
                    reason=next_plan.reason,
                    trigger_reason=next_plan.remesh_decision.reason,
                    required_bounds_m=next_plan.required_bounds_m,
                    transition_bounds_m=next_plan.transition_bounds_m,
                    old_em_dofs=len(field),
                    new_em_dofs=candidate.mesh_report["em_dofs"],
                    transfer=transfer,
                    em_factorizations_discarded=em_linear.factorizations,
                    heat_factorizations_discarded=0,
                    seconds=perf_counter() - remesh_started,
                )
            )
            setup = candidate
            # New EM topology invalidates its LU factors. The fixed heat mesh
            # retains its own solver and factorization-reuse machinery.
            em_linear = RecycledLUSolver()
        temperature, plan = next_temperature, next_plan
        energy += row["power_w"] * dt

    _write_json(
        destination / "run_summary.json",
        dict(
            completed=step == len(times) - 1,
            states=len(rows),
            remeshes=len(events),
            end_time_s=float(times[step]),
            elapsed_s=elapsed + perf_counter() - started,
            energy_j=energy,
            initial_state="uniform",
            final_mesh=setup.mesh_report,
            max_em_residual=max(v["em_residual"] for v in rows),
            max_heat_residual=max(v["heat_residual"] for v in rows),
            max_remap_energy_relative=0.0,
        ),
    )
    return AdaptiveTeam36Result(setup, temperature, field, rows, events, destination)


# ============================================================================
# 9. Native saved-state diagnostics and final publication plots
# ============================================================================


def load_saved_state(directory, step, *, state_path=None, mesh_directory=None):
    """Restore the actual mesh, fields and recorded material-policy controls.

    Neither a magnetic solve nor thermal remapping is performed. A separate
    mesh_directory keeps the generated logical seed outside a reference run.
    """
    directory = Path(directory)
    metadata = json.loads((directory / "metadata.json").read_text(encoding="utf-8"))
    p = Team36Parameters(**metadata["parameters"])
    recorded_controls = metadata.get("controls", {})
    controls = CurieMeshControls(**{
        "local_radial_counts": False, **recorded_controls,
    })
    with np.load(
        directory / f"state_{step:04d}.npz" if state_path is None else state_path,
        allow_pickle=False,
    ) as z:
        regions = saved_seed_regions(z, p)
        setup = build_team36(
            p,
            output_directory=directory / f"post_mesh_{step:04d}"
            if mesh_directory is None
            else mesh_directory,
            mesh_policy=replace(steel_mesh_policy(p, controls), seed_regions=regions),
        )
        restore_saved_mesh(setup, z)
        t, a = (z["temperature"].copy(), z["field"].copy())
    temperatures = np.full(setup.em.skmesh.nelements, p.initial_temperature_c + 273.15)
    temperatures[setup.em_cells] = magnetic_temperatures(setup, t)
    setup.em.fields["T"] = temperatures
    for name in setup.billet_names:
        setup.em.materials[name].Sigma = setup.conductivity(
            temperatures[setup.em.skmesh.subdomains[name]]
        )
    return (setup, t, a)


def radial_diagnostics(setup, temperature, field, *, count=2401, native_sampling=False):
    """Separate point constitutive reconstruction, P0 assembly and raw B jumps.

    Total variation is an indicator, not an error estimate: physical saturation
    can also make mu nonmonotone. Bz jumps are evaluated from both FE sides at
    identical geometric points; no smoothing or finite difference is applied.
    """
    grid = billet_grid(setup)
    midplane_cells, rleft, rright = grid.trace(0.)
    radii = None
    if native_sampling:
        fractions = np.array([1e-07, 0.25, 0.5, 0.75, 1 - 1e-07])
        radii = np.unique(
            np.r_[
                np.linspace(0, setup.params.radius_m, count),
                (
                    rleft[:, None] + (rright-rleft)[:, None] * fractions
                ).ravel(),
            ]
        )
        count = len(radii)
    profile = radial_profile(setup, temperature, field, count=count, radii=radii)
    heat_a = billet_coefficients(setup, field)
    nx = len(midplane_cells)
    radial_nodes = np.r_[rleft[0], rright]
    cells = grid.cell_indices(np.array([profile["radius_m"], np.zeros(count)]))
    actual_t = magnetic_temperatures(setup, temperature)
    actual_b = setup.em.compute_Bmag_elem(field)[setup.em_cells]
    model = setup.em.materials[setup.billet_names[0]].constitutive_model
    actual_mu = 1 / (
        MU0 * model.reluctivity(n_elements=len(actual_t), Bmag=actual_b, T=actual_t)
    )
    profile["mu_assembled"] = actual_mu[cells]
    profile["mu_low_field"] = 1 / (
        MU0
        * model.reluctivity(
            n_elements=count, Bmag=np.zeros(count), T=profile["temperature_c"] + 273.15
        )
    )
    points = np.array([radial_nodes[1:-1], np.zeros(nx - 1)])
    sides = []
    for selected in (midplane_cells[:-1], midplane_cells[1:]):
        value, dr, dz = grid.operators(points, cells=selected)
        b = magnetic_components(
            value @ heat_a, np.array([dr @ heat_a, dz @ heat_a]), points, "axi"
        )
        sides.append(b[1])
    difference = sides[1] - sides[0]
    rms = float(np.sqrt(np.mean(abs(difference) ** 2))) if len(difference) else 0.0
    reference = (
        float(np.sqrt(np.mean(abs(np.r_[sides[0], sides[1]]) ** 2)))
        if len(difference)
        else 0.0
    )
    mu = profile["mu_r"]
    report = dict(
        bz_jump_rms_t=rms,
        bz_jump_relative=rms / max(reference, np.finfo(float).tiny),
        mu_total_variation=float(np.sum(abs(np.diff(mu)))),
        mu_variation_excess=float(np.sum(abs(np.diff(mu))) - abs(mu[-1] - mu[0])),
        max_point_vs_assembled_mu=float(
            np.max(abs(profile["mu_r"] - profile["mu_assembled"]))
        ),
        radial_cells=nx,
        profile_points=count,
    )
    return (report, profile)


def table(path, names, values):
    np.savetxt(
        path,
        np.real(np.column_stack(values)),
        fmt="%.12g",
        header=" ".join(names),
        comments="",
    )


def reference_directory_for_export(requested, output):
    """Restore embedded numerical reference data, never executable source."""
    if requested is not None:
        path = Path(requested)
        if not path.is_dir():
            raise FileNotFoundError(f'Reference directory does not exist: {path}')
        return path
    raw = zlib.decompress(base64.b85decode(''.join(REFERENCE_DATA_B85.split())))
    if hashlib.sha256(raw).hexdigest() != REFERENCE_DATA_SHA256:
        raise ValueError('Embedded reference-data checksum mismatch.')
    directory = output / 'reference'
    directory.mkdir(exist_ok=True)
    for name, content in json.loads(raw).items():
        if Path(name).name != name or not (name.endswith('.dat') or name == 'provenance.json'):
            raise ValueError('Invalid embedded reference-data filename.')
        (directory / name).write_text(content, encoding='utf-8')
    return directory


def export(directory, reference_directory=None):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    # Keep raw wiggles visible in Fig.2-style resolution diagnostics.
    # Digitized publication curves have provenance, not exact-data status.
    plt.rcParams["path.simplify"] = False

    directory = Path(directory)
    out = directory / "publication"
    out.mkdir(exist_ok=True)
    ledger = json.loads((directory / "ledger.json").read_text())
    rows = ledger["rows"]
    events = ledger["events"]
    times = np.array([v["time_s"] for v in rows])
    last = float(times[-1])
    reference = reference_directory_for_export(reference_directory, out)

    def column(key):
        return np.array([v.get(key, 0.0) for v in rows], dtype=float)

    table(
        out / "temperature_history.dat",
        ["time_s", "axis_C", "surface_C", "surface_minus_axis_K"],
        [
            times,
            column("center_c"),
            column("surface_c"),
            column("surface_c") - column("center_c"),
        ],
    )
    keys = [
        "time_s",
        "power_w",
        "energy_j",
        "em_cells",
        "thermal_cells",
        "em_dofs",
        "thermal_dofs",
        "dr_min_m",
        "dr_max_m",
        "dz_min_m",
        "dz_max_m",
        "radial_size_ratio",
        "em_total_seconds",
        "heat_seconds",
        "em_total_iterations",
        "heat_iterations",
        "em_residual",
        "heat_residual",
        "advance_compute_seconds",
    ]
    table(out / "mesh_solver_history.dat", keys, [column(k) for k in keys])
    acceptance_keys = [
        "time_s",
        "skin_band_ratio",
        "radial_size_ratio",
        "acceptance_probe_seconds",
        "acceptance_temperature_bound_K",
        "acceptance_power_relative",
    ]
    table(
        out / "mesh_acceptance_history.dat",
        acceptance_keys + ["observable_acceptance", "lagged_mesh"],
        [column(k) for k in acceptance_keys]
        + [
            [
                int(v.get("mesh_acceptance_reason") == "skin_bands_and_observables")
                for v in rows
            ],
            [
                int(v.get("mesh_acceptance_reason") == "lagged_mesh_diagnostic_only")
                for v in rows
            ],
        ],
    )
    linear_keys = [
        "time_s",
        "em_linear_krylov_iterations",
        "em_linear_factorizations",
        "em_linear_direct_recoveries",
        "em_linear_seconds",
    ]
    table(
        out / "linear_solver_history.dat",
        linear_keys + ["ilu_gmres_selected"],
        [column(k) for k in linear_keys]
        + [[int(v.get("em_linear_backend") == "ILUGMRESSolver") for v in rows]],
    )
    table(
        out / "remesh_history.dat",
        ["time_s", "wall_s", "enthalpy_relative", "quadrature_relative"],
        [
            [e["time_s"] for e in events],
            [e.get("seconds", 0) for e in events],
            [e["transfer"]["energy_relative"] for e in events],
            [e["transfer"]["quadrature_relative"] for e in events],
        ],
    )
    monitor_rows = []
    for row in rows:
        with np.load(
            directory / f'state_{row['step']:04d}.npz', allow_pickle=False
        ) as saved:
            mesh_report = json.loads(str(saved["mesh_report"]))
        for monitor in mesh_report.get("local_skin", {}).get("monitor", []):
            shell = (
                monitor["shell"] if monitor["shell"] is not None else [np.nan, np.nan]
            )
            front = np.nan if monitor["front"] is None else monitor["front"]
            isotherm = int(np.isfinite(front) and front < monitor["surface"][1] - 1e-12)
            monitor_rows.append(
                [
                    row["time_s"],
                    monitor["z_m"],
                    front,
                    *shell,
                    *monitor["surface"],
                    monitor["delta_surface"],
                    monitor["delta_min"],
                    isotherm,
                ]
            )
    monitor_names = [
        "time_s",
        "z_m",
        "front_r_m",
        "shell_inner_m",
        "shell_outer_m",
        "surface_inner_m",
        "surface_outer_m",
        "surface_delta_m",
        "minimum_delta_m",
        "front_isotherm",
    ]
    table(
        out / "front_history.dat",
        monitor_names,
        [[row[i] for row in monitor_rows] for i in range(len(monitor_names))],
    )
    profiles = {}
    diagnostics = {}
    for target in sorted({*OBSERVATIONS, last}):
        indices = np.flatnonzero(abs(times - target) < 1e-09)
        if not len(indices):
            continue
        k = int(indices[0])
        label = f"{target:g}".replace(".", "p")
        cache = out / f"profile_t{label}.dat"
        diagnostic = out / f"diagnostic_t{label}.json"
        if cache.exists() and diagnostic.exists():
            data = np.genfromtxt(cache, names=True)
            profiles[target] = {n: data[n] for n in data.dtype.names}
            diagnostics[str(target)] = json.loads(diagnostic.read_text())
            continue
        setup, t, a = load_saved_state(directory, k)
        if target == 0:
            thermal = setup.heat.skmesh
            corners = thermal.p[:, thermal.t]
            table(
                out / "thermal_mesh_cells.dat",
                ["r_min_m", "r_max_m", "z_min_m", "z_max_m"],
                [
                    corners[0].min(axis=0),
                    corners[0].max(axis=0),
                    corners[1].min(axis=0),
                    corners[1].max(axis=0),
                ],
            )
            fig, ax = plt.subplots(figsize=(4, 7))
            ax.add_collection(
                PolyCollection(
                    corners.transpose(2, 1, 0) * 1000,
                    facecolors="none",
                    edgecolors=".4",
                    linewidths=0.25,
                )
            )
            ax.set(
                xlim=(0, 30),
                ylim=(0, 500),
                xlabel="Radius [mm]",
                ylabel="Axial position [mm]",
                title=f"Fixed thermal Q2 mesh: {thermal.nelements} cells\nAxes displayed with different scales",
            )
            fig.tight_layout()
            fig.savefig(out / "thermal_mesh.png", dpi=160)
            plt.close(fig)
        report, profile = radial_diagnostics(setup, t, a, native_sampling=True)
        values = {
            "radius_m": profile["radius_m"],
            "radius_cm": 100 * profile["radius_m"],
            "temperature_C": profile["temperature_c"],
            "mu_r": profile["mu_r"],
            "B_rms_T": profile["b_rms_t"],
            "mu_assembled": profile["mu_assembled"],
        }
        table(cache, list(values), list(values.values()))
        profiles[target] = values
        diagnostics[str(target)] = report
        _write_json(diagnostic, report)
        grid = billet_grid(setup)
        cells, left, right = grid.trace(0.)
        table(
            out / f"radial_cells_t{label}.dat",
            ["r_left_m", "r_right_m", "dr_m"],
            [left, right, right-left],
        )
        mesh = billet_basis(setup).mesh
        polygons = mesh.p[:, mesh.t].transpose(2, 1, 0) * 1000
        fig, ax = plt.subplots(figsize=(5, 7))
        ax.add_collection(
            PolyCollection(
                polygons, facecolors="none", edgecolors=".45", linewidths=0.18
            )
        )
        for row in setup.mesh_report.get("local_skin", {}).get("monitor", []):
            if row["shell"] is not None:
                ax.plot(
                    np.array(row["shell"]) * 1000,
                    [row["z_m"] * 1000] * 2,
                    color="tab:orange",
                    alpha=0.4,
                    lw=2,
                )
        ax.set(
            xlim=(0, 30),
            ylim=(0, 500),
            xlabel="Radius [mm]",
            ylabel="Axial position [mm]",
            title=f"Actual Q2 mesh, t = {target:g} s\nAxes displayed with different scales",
        )
        fig.tight_layout()
        fig.savefig(out / f"mesh_t{label}.png", dpi=160)
        plt.close(fig)

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(out / f"{name}.png", dpi=180)
        fig.savefig(out / f"{name}.svg")
        plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, panel, other in zip(axes, ["fig7a", "fig7b"], ["Flux", "ELTA"]):
        labelled = set()
        for f in reference.glob(f"{panel}_*.dat"):
            reference_time = float(f.stem.rsplit("_t", 1)[1].replace("p", "."))
            if reference_time > last:
                continue
            solver = "MagNet" if "MagNet" in f.name else other
            d = np.genfromtxt(f, names=True)
            ax.plot(
                d["radius_cm"],
                d["temperature_C"],
                "k-" if solver == "MagNet" else "b--",
                lw=0.7,
                alpha=0.55,
                label=f"{solver} (digitized)"
                if solver not in labelled
                else "_nolegend_",
            )
            labelled.add(solver)
        for sample_time, p in profiles.items():
            if (
                sample_time in [12.5, 25.0, 62.5, 87.5, 125.0, 150.0, 188.0, 250.0]
                or sample_time == last
            ):
                ax.plot(p["radius_cm"], p["temperature_C"], lw=1.1, label=f"{sample_time:g} s")
        ax.set(
            xlabel="Radius [cm]",
            ylabel="Temperature [C]",
            title=f"Fig. 7: MagNet / {other} and scikit-femm",
        )
        ax.grid(alpha=0.25)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=7, ncol=2)
    save(fig, "fig7_temperature_profiles")
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for j, (panel, other) in enumerate([("fig8a", "Flux"), ("fig8b", "ELTA")]):
        for solver, style in [("MagNet", "k-"), (other, "b--")]:
            for which in ["axis", "surface", "difference"]:
                reference_file = reference / f"{panel}_{solver}_{which}.dat"
                if not reference_file.exists():
                    continue
                d = np.genfromtxt(reference_file, names=True)
                d = d[d["time_s"] <= last]
                if not len(d):
                    continue
                ax = axes[1 if which == "difference" else 0, j]
                ax.plot(
                    d["time_s"],
                    d["temperature_C"],
                    style,
                    lw=1.4 if solver == "MagNet" else 0.8,
                    label=f"{solver} {which}",
                )
        axes[0, j].plot(
            times, column("center_c"), color="tab:orange", lw=0.8, label="scikit-femm axis"
        )
        axes[0, j].plot(
            times, column("surface_c"), color="tab:red", lw=0.8, label="scikit-femm surface"
        )
        axes[1, j].plot(
            times,
            column("surface_c") - column("center_c"),
            color="tab:red",
            lw=0.8,
            label="scikit-femm difference",
        )
        for ax in axes[:, j]:
            ax.set(xlabel="Time [s]", ylabel="Temperature / difference [C or K]")
            ax.grid(alpha=0.25)
            ax.legend(fontsize=7)
    save(fig, "fig8_temperature_history")
    fig, axes = plt.subplots(2, 1, figsize=(8, 7))
    for sample_time in [v for v in (12.5, 25.0, 49.5, 62.5) if v in profiles] or [last]:
        if sample_time not in profiles:
            continue
        p = profiles[sample_time]
        axes[0].plot(p["radius_cm"], np.real(p["mu_r"]), label=f"{sample_time:g} s")
        d = np.genfromtxt(
            out / f'radial_cells_t{str(sample_time).removesuffix('.0').replace('.', 'p')}.dat',
            names=True,
        )
        axes[1].step(
            50 * (d["r_left_m"] + d["r_right_m"]),
            d["dr_m"] * 1000,
            where="mid",
            label=f"{sample_time:g} s",
        )
    axes[0].set(
        ylabel="Relative permeability", title="Native unsmoothed profiles at z = 0"
    )
    axes[1].set(ylabel="Radial element width [mm]", xlabel="Radius [cm]")
    for ax in axes:
        ax.grid(alpha=0.25)
        if ax.get_legend_handles_labels()[0]:
            ax.legend()
    save(fig, "problem36_fig2_permeability")
    fig, axes = plt.subplots(2, 2, figsize=(10, 7))
    for name in ["em_dofs", "thermal_dofs"]:
        axes[0, 0].plot(times, column(name), label=name)
    axes[0, 0].set(ylabel="Degrees of freedom")
    axes[0, 0].legend()
    for name in ["dr_min_m", "dr_max_m"]:
        axes[0, 1].plot(times, column(name) * 1000, label=name)
    axes[0, 1].set(ylabel="Radial size [mm]")
    axes[0, 1].legend()
    axes[1, 0].plot(times, column("em_total_seconds"), label="EM including corrections")
    axes[1, 0].plot(times, column("heat_seconds"), label="Heat")
    axes[1, 0].set(ylabel="Solve wall time [s]")
    axes[1, 0].legend()
    axes[1, 0].plot(
        times, column("acceptance_probe_seconds"), label="Acceptance probes"
    )
    axes[1, 0].legend()
    axes[1, 1].plot(times, column("radial_size_ratio"), label="Combined monitor")
    axes[1, 1].plot(times, column("skin_band_ratio"), label="Mandatory skin bands")
    axes[1, 1].axhline(1, color="k", ls="--")
    axes[1, 1].legend()
    axes[1, 1].set(ylabel="Maximum sampled radial size / target")
    for ax in axes.ravel():
        ax.set(xlabel="Time [s]")
        ax.grid(alpha=0.25)
    save(fig, "mesh_and_solver_cost")
    summary = dict(
        end_time_s=last,
        states=len(rows),
        completed=last
        >= json.loads((directory / "metadata.json").read_text())["times"][-1],
        remeshes=len(events),
        accepted_wall_seconds=ledger["elapsed_s"],
        em_seconds=float(column("em_total_seconds").sum()),
        heat_seconds=float(column("heat_seconds").sum()),
        remesh_seconds=sum((e.get("seconds", 0) for e in events)),
        em_dofs_min=int(column("em_dofs").min()),
        em_dofs_max=int(column("em_dofs").max()),
        thermal_dofs_min=int(column("thermal_dofs").min()),
        thermal_dofs_max=int(column("thermal_dofs").max()),
        maximum_radial_size_ratio=float(column("radial_size_ratio").max()),
        acceptance_probe_seconds=float(column("acceptance_probe_seconds").sum()),
        observable_acceptance_states=sum(
            (
                v.get("mesh_acceptance_reason") == "skin_bands_and_observables"
                for v in rows
            )
        ),
        lagged_mesh_states=sum(
            (
                v.get("mesh_acceptance_reason") == "lagged_mesh_diagnostic_only"
                for v in rows
            )
        ),
        max_remap_enthalpy_relative=max(
            [e["transfer"]["energy_relative"] for e in events], default=0
        ),
        final_axis_C=float(column("center_c")[-1]),
        final_surface_C=float(column("surface_c")[-1]),
        profile_diagnostics=diagnostics,
    )
    summary["reference_comparisons"] = reference_comparisons(
        reference, out, times, rows, profiles
    )
    summary["physical_energy_audit"] = energy_audit(directory, out, rows)
    if (directory / "resource_samples.csv").exists():
        samples = np.genfromtxt(
            directory / "resource_samples.csv", names=True, delimiter=","
        )
        summary["observed_peak_working_set_bytes"] = float(
            np.max(samples["peak_wset_bytes"])
        )
        summary["sampled_wall_clock_span_seconds"] = float(
            np.max(samples["unix_time_s"]) - np.min(samples["unix_time_s"])
        )
        summary[
            "memory_sampling_note"
        ] = "5 s samples; see attempt metadata for process starts and restarts."
    _write_json(out / "summary.json", summary)
    report = performance_report(directory, rows, events, summary)
    (out / "run-report.md").write_text(report, encoding="utf-8")
    print(
        json.dumps(
            {k: v for k, v in summary.items() if k != "profile_diagnostics"}, indent=2
        )
    )
    return summary


def energy_audit(directory, out, rows):
    """Physical enthalpy versus the actual lagged-source and BE boundary ledger."""
    from skfem import MeshQuad, ElementQuad1, ElementQuad2
    from scikit_femm.post.scalar import volume_weights

    metadata = json.loads((directory / "metadata.json").read_text())
    p = metadata["parameters"]
    times = np.array([r["time_s"] for r in rows])
    boundary = np.cumsum(
        [0.0]
        + [
            rows[k]["boundary_loss_w"] * (times[k] - times[k - 1])
            for k in range(1, len(rows))
        ]
    )
    records = []
    initial = None
    selected = {*OBSERVATIONS, float(times[-1])}
    for k, row in enumerate(rows):
        if row["time_s"] not in selected:
            continue
        with np.load(
            directory / f'state_{row['step']:04d}.npz', allow_pickle=False
        ) as saved:
            mesh = MeshQuad(doflocs=saved["heat_p"], t=saved["heat_t"])
            temperature = saved["temperature"]
        basis = Basis(
            mesh, ElementQuad2() if p["order"] == 2 else ElementQuad1(), intorder=12
        )
        tq = np.asarray(basis.interpolate(temperature))
        enthalpy = float(
            2
            * p["density_kg_m3"]
            * np.sum(cp_primitive(tq - 273.15) * volume_weights(basis, "axi"))
        )
        if initial is None:
            initial = enthalpy
        change = enthalpy - initial
        imbalance = change + boundary[k] - row["energy_j"]
        records.append(
            dict(
                time_s=row["time_s"],
                input_J=row["energy_j"],
                boundary_out_J=float(boundary[k]),
                enthalpy_change_J=change,
                closure_J=float(imbalance),
                relative_closure=float(imbalance / max(abs(row["energy_j"]), 1.0)),
            )
        )
    names = [
        "time_s",
        "input_J",
        "boundary_out_J",
        "enthalpy_change_J",
        "closure_J",
        "relative_closure",
    ]
    table(out / "energy_audit.dat", names, [[r[n] for r in records] for n in names])
    return dict(
        available=True,
        quadrature_order=12,
        states=records,
        interpretation="Physical enthalpy closure includes time discretization and cellwise material averaging; it is distinct from the algebraic BE balance.",
    )


def reference_comparisons(reference, out, times, rows, profiles):
    """Differences to digitized curves, not errors against an exact solution."""
    import re

    records = []
    for file in sorted(reference.glob("*.dat")):
        data = np.genfromtxt(file, names=True)
        if file.name.startswith("fig8"):
            kind = file.stem.split("_")[-1]
            x = np.asarray(data["time_s"])
            y = np.asarray(data["temperature_C"])
            a = max(0.0, float(x.min()))
            b = min(float(times[-1]), float(x.max()))
            if b <= a:
                continue
            sample = np.linspace(a, b, 501)
            axis = np.array([v["center_c"] for v in rows])
            surface = np.array([v["surface_c"] for v in rows])
            own = np.interp(
                sample,
                times,
                axis
                if kind == "axis"
                else surface
                if kind == "surface"
                else surface - axis,
            )
            physical_time = -1.0
        else:
            match = re.search("_t([0-9p]+)$", file.stem)
            if match is None:
                continue
            physical_time = float(match[1].replace("p", "."))
            if physical_time not in profiles:
                continue
            p = profiles[physical_time]
            x = np.asarray(data["radius_cm"])
            y = np.asarray(data["temperature_C"])
            sample = np.linspace(
                max(float(x.min()), float(p["radius_cm"].min())),
                min(float(x.max()), float(p["radius_cm"].max())),
                501,
            )
            own = np.interp(sample, p["radius_cm"], p["temperature_C"])
        order = np.argsort(x, kind="stable")
        x = x[order]
        y = y[order]
        unique, inverse = np.unique(x, return_inverse=True)
        mean = np.bincount(inverse, weights=y) / np.bincount(inverse)
        difference = own - np.interp(sample, unique, mean)
        records.append(
            dict(
                reference=file.stem,
                time_s=physical_time,
                rms_difference_K=float(np.sqrt(np.mean(difference**2))),
                max_difference_K=float(np.max(abs(difference))),
                samples=len(sample),
            )
        )
    with (out / "reference_differences.dat").open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=[
                "reference",
                "time_s",
                "rms_difference_K",
                "max_difference_K",
                "samples",
            ],
            delimiter=" ",
        )
        writer.writeheader()
        writer.writerows(records)
    return records


def performance_report(directory, rows, events, summary):
    metadata = json.loads((directory / "metadata.json").read_text())
    fixed = bool(metadata["parameters"].get("fixed_heat_radial_cells", 0))
    hashes = {v.get("thermal_mesh_sha256") for v in rows}
    title = (
        f"Completed {summary['end_time_s']:g} s run"
        if summary["completed"]
        else f'Partial run through {summary['end_time_s']:g} s'
    )
    items = [
        ("Accepted states", len(rows)),
        ("EM remesh events", len(events)),
        (
            "EM cells min / max",
            f'{min((v['em_cells'] for v in rows))} / {max((v['em_cells'] for v in rows))}',
        ),
        (
            "Thermal cells min / max",
            f'{min((v['thermal_cells'] for v in rows))} / {max((v['thermal_cells'] for v in rows))}',
        ),
        (
            "Complex EM coefficients min / max",
            f'{summary['em_dofs_min']} / {summary['em_dofs_max']}',
        ),
        (
            "Real thermal coefficients min / max",
            f'{summary['thermal_dofs_min']} / {summary['thermal_dofs_max']}',
        ),
        (
            "Fixed thermal mesh hash verified",
            fixed and None not in hashes and (len(hashes) == 1),
        ),
        ("Accepted-run wall time [s]", summary["accepted_wall_seconds"]),
        ("EM solve wall time, including corrections [s]", summary["em_seconds"]),
        ("Thermal solve wall time [s]", summary["heat_seconds"]),
        (
            "Observable acceptance thermal probes [s]",
            summary["acceptance_probe_seconds"],
        ),
        (
            "States accepted by skin bands and observables",
            summary["observable_acceptance_states"],
        ),
        (
            "States with lagged mesh and diagnostic-only size monitors",
            summary["lagged_mesh_states"],
        ),
        ("Remesh and seed transfer [s]", summary["remesh_seconds"]),
        ("Maximum sampled radial width / target", summary["maximum_radial_size_ratio"]),
        (
            "Maximum Joule power transfer relative error",
            max((v["transfer_relative"] for v in rows)),
        ),
        (
            "Maximum discrete heat balance relative error",
            max((v["balance_relative"] for v in rows)),
        ),
        ("Final axis temperature [C]", summary["final_axis_C"]),
        ("Final surface temperature [C]", summary["final_surface_C"]),
    ]
    if "observed_peak_working_set_bytes" in summary:
        items.extend(
            [
                (
                    "Observed peak working set [MiB]",
                    summary["observed_peak_working_set_bytes"] / 2**20,
                ),
                (
                    "Wall-clock span across sampled attempts [s]",
                    summary["sampled_wall_clock_span_seconds"],
                ),
            ]
        )
    audit = summary.get("physical_energy_audit", {})
    if audit.get("available") and audit["states"]:
        items.append(
            (
                "Physical energy closure at last audited state [%]",
                100 * audit["states"][-1]["relative_closure"],
            )
        )
    text = f"# TEAM36 mesh and solution performance\n\n{title}. Values refer to accepted states.\n\n| Quantity | Value |\n|---|---:|\n"
    text += "".join(
        (
            f"| {name} | {value:.9g} |\n"
            if isinstance(value, float)
            else f"| {name} | {value} |\n"
            for name, value in items
        )
    )
    text += "\nTwenty damped Picard iterations initialize the first cold EM solve, followed by Newton. Later states use Newton continuation. "
    text += (
        "Only the EM mesh changes. Thermal coordinates, connectivity and coefficients are retained exactly during remeshing. Native complex A interpolation supplies a seed; EM and Joule losses are recomputed. Conservative polygon-overlap operators exchange mean temperature and cellwise Joule power between the independent meshes.\n\n"
        if fixed
        else "This legacy/pilot run uses a shared billet mesh and enthalpy remapping; it does not satisfy the fixed-thermal-mesh production requirement.\n\n"
    )
    text += "EM DOFs count complex coefficients; the real-block linear system has twice that many entries before boundary elimination. "
    text += "The source paper reports 75000 Flux EM elements and 775000 MagNet EM elements, not thermal counts. "
    text += "No direct cross-solver speedup is claimed. Timings include OS scheduling and nested costs are not disjoint. "
    text += "Attempt and failure records distinguish accepted work from abandoned attempts.\n\n"
    text += (
        "Mesh targets are predicted from the previous accepted T,A pair. "
        "Both instantaneous size ratios are diagnostics, not acceptance guarantees. "
        "No same-time correction loop or observable acceptance probe is used. "
        "All production intervals use the same mesh policy from t=0.\n\n"
    )
    text += "The physical enthalpy audit uses the temperature-dependent heat-capacity primitive. Its closure includes time discretization "
    text += "and cellwise coefficient averaging; the algebraic backward-Euler balance is a separate quantity.\n\n"
    text += "Reference curves are PDF digitizations. Different magnetic models and transport datasets affect their agreement. "
    text += "Algebraic convergence, sampled radial resolution, spatial convergence and temporal convergence are separate checks. "
    text += "Raw native permeability and two-sided field jumps are exported without smoothing. Frozen-source thermal checks "
    text += "measure conditional thermal discretization error and do not establish convergence of the complete coupled history.\n"
    return text


# ============================================================================
# 10. Command-line entry: run the simulation, then export automatically
# ============================================================================


@contextmanager
def sample_resources(destination):
    """Optional process-memory/CPU samples; physics needs no psutil dependency."""
    try:
        import psutil
    except ImportError:
        print(
            "Optional psutil is absent: process resource sampling is disabled.",
            flush=True,
        )
        yield
        return
    stopped = threading.Event()
    process = psutil.Process()

    def sample():
        target = destination / "resource_samples.csv"
        fresh = not target.exists()
        with target.open("a", newline="") as stream:
            writer = csv.writer(stream)
            if fresh:
                writer.writerow(
                    [
                        "unix_time_s",
                        "rss_bytes",
                        "peak_wset_bytes",
                        "cpu_user_s",
                        "cpu_system_s",
                        "pid",
                    ]
                )
            while not stopped.is_set():
                memory, cpu = process.memory_info(), process.cpu_times()
                writer.writerow(
                    [
                        time.time(),
                        memory.rss,
                        getattr(memory, "peak_wset", memory.rss),
                        cpu.user,
                        cpu.system,
                        process.pid,
                    ]
                )
                stream.flush()
                stopped.wait(5)

    sampler = threading.Thread(target=sample, daemon=True)
    sampler.start()
    try:
        yield
    finally:
        stopped.set()
        sampler.join(timeout=2)


def record_environment(destination, attempt):
    """Keep the executed script, core-source hashes and numerical environment."""
    import scipy
    import skfem
    import scikit_femm

    environment = dict(
        python=platform.python_version(),
        platform=platform.platform(),
        processor=platform.processor(),
        logical_cpus=os.cpu_count(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        skfem=skfem.__version__,
        gmsh=gmsh.__version__,
    )
    try:
        from threadpoolctl import threadpool_info

        environment["threadpools"] = threadpool_info()
    except ImportError:
        environment["threadpools"] = "Not recorded; optional threadpoolctl is absent."
    _write_json(destination / "environment.json", environment)
    source = Path(__file__).resolve()
    snapshot = destination / "source_snapshots" / attempt
    snapshot.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, snapshot / source.name)
    package = Path(scikit_femm.__file__).parent
    hashes = {
        str(p.relative_to(package)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in package.rglob("*.py")
        if "benchmarks" not in p.relative_to(package).parts
    }
    _write_json(
        destination / f"attempt_{attempt}.json",
        dict(
            started_utc=attempt,
            entry_script=str(source),
            entry_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            core_source_sha256=hashes,
        ),
    )


def mesh_study_report(destination, records):
    """Export the measured trade-off and actual saved meshes without re-solving."""
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    destination = Path(destination)
    states = ("cold", "curie", "hot")
    policies = tuple(dict.fromkeys(row["profile"] for row in records))
    numbers = [
        "em_cells", "em_coefficients", "em_remesh_work_seconds", "em_solve_seconds",
        "power_relative", "max_probe_temperature_difference_K",
        "heat_source_relative_l1", "max_skin_band_ratio",
    ]
    table(
        destination / "comparison.dat", ["state_id", "policy_id"] + numbers,
        [[states.index(row["state"]) for row in records],
         [policies.index(row["profile"]) for row in records]]
        + [[row[key] for row in records] for key in numbers],
    )
    text = (
        "# Frozen-state EM mesh comparison\n\n"
        "State IDs: 0=cold, 1=prescribed Curie front, 2=prescribed hot. "
        f"Policy IDs: {', '.join(f'{i}={name}' for i, name in enumerate(policies))}.\n\n"
        "The physical geometry, constitutive laws and 6000-cell thermal grid are identical. "
        "The Curie test uses T[C]=650+300(r/R)^2+40(z/L)^4; the hot test uses "
        "T[C]=1100+30(r/R)^2+20(z/L)^4. These are prescribed test fields, "
        "not snapshots of a heating trajectory.\n\n"
        "EM work includes planning, mesh generation, native field interpolation, "
        "a fresh-factor nonlinear EM solve and conservative source transfer. "
        "It excludes the diagnostic assessment, file export and thermal probe. "
        "The temperature difference compares matched nonlinear 1 s heat solves "
        "from the identical temperature vector. Speed ratios are single-sample "
        "remeshing measurements, not full-run speedup estimates.\n\n"
        "Differences are relative to the baseline policy, not an exact solution. "
        "The skin ratio is sampled radial width / required delta/3 in the active bands; "
        "values above one flag underresolution relative to the instantaneous monitor.\n\n"
        "| State | Policy | EM cells | EM work [s] | Speed ratio | dP [%] | max dT(1 s) [K] | Skin ratio |\n"
        "|---|---|---:|---:|---:|---:|---:|---:|\n"
    )
    for row in records:
        baseline = next(v for v in records if v["state"] == row["state"] and v["profile"] == "baseline")
        text += (
            f"| {row['state']} | {row['profile']} | {row['em_cells']} | "
            f"{row['em_remesh_work_seconds']:.3f} | "
            f"{baseline['em_remesh_work_seconds']/row['em_remesh_work_seconds']:.3f} | "
            f"{100*row['power_relative']:+.5f} | {row['max_probe_temperature_difference_K']:.5f} | "
            f"{row['max_skin_band_ratio']:.3f} |\n"
        )
    text += (
        "\nThe outer 2-delta band retains the delta/3 radial target in every policy. "
        "Instantaneous size ratios are diagnostic: the mesh was predicted from "
        "the common preceding field. A reduced shell needs independent temporal "
        "and coupled-trajectory checks before publication claims.\n"
    )
    lean_metadata = destination / "cold_lean" / "metadata.json"
    if lean_metadata.exists():
        recorded = json.loads(lean_metadata.read_text(encoding="utf-8"))
        if not recorded.get("controls", {}).get("defer_shell_until_curie", False):
            text += (
                "\nThese raw lean rows were measured before adding the cold-trace "
                "fallback. The final conditional lean policy retains the air-policy "
                "cold mesh; see conditional_policy_validation.json when available. "
                "The original cold lean timing/error above is preserved, not replaced.\n"
            )
    (destination / "comparison.md").write_text(text, encoding="utf-8")

    fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharex=True, sharey=True)
    for i, state in enumerate(("curie", "hot")):
        for j, policy in enumerate(policies):
            with np.load(destination / f"{state}_{policy}" / "state_0000.npz") as saved:
                polygons = saved["em_p"][:, saved["em_t"]].transpose(2, 1, 0)
            centers = polygons.mean(axis=1)
            billet = polygons[(centers[:, 0] < 0.03) & (centers[:, 1] < 0.5)]
            ax = axes[i, j]
            ax.add_collection(PolyCollection(
                billet * 1000, facecolors="none", edgecolors="0.4", linewidths=0.15,
            ))
            ax.set(xlim=(0, 30), ylim=(0, 500), title=f"{state}: {policy}",
                   xlabel="Radius [mm]", ylabel="Axial position [mm]")
    fig.suptitle("Actual EM billet meshes; axes use different scales")
    fig.tight_layout()
    fig.savefig(destination / "mesh_comparison.png", dpi=170)
    plt.close(fig)


def mesh_study(destination, reference_directory=None):
    """Frozen-state remesh experiment, not a replacement heating trajectory.

    All policies see identical prescribed temperatures and the same predictor
    field. Compare total loss and a matched 1 s thermal advance on the fixed
    grid. Timings describe fresh remesh/solve work, not steady mesh LU reuse.
    """
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    p0, c0 = mesh_configuration()
    record_environment(destination, datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ"))
    initial = destination / "initial"
    if reference_directory is not None:
        reference_directory = Path(reference_directory)
        setup, temperature, field = load_saved_state(reference_directory / "cold_baseline", 0)
        print("Using saved baseline fields for the cautious follow-up.", flush=True)
    elif (initial / "state_0000.npz").exists():
        setup, temperature, field = load_saved_state(initial, 0)
        print("Restored the cold predictor for the mesh study.", flush=True)
    else:
        print("Mesh study: building/solving the cold Picard-to-Newton predictor...", flush=True)
        policy = steel_mesh_policy(p0, c0)
        plan = policy.initial_plan(p0.initial_temperature_c)
        setup = build_team36(p0, output_directory=initial,
                             mesh_policy=replace(policy, seed_regions=plan.seed_regions))
        temperature = np.full(Basis(setup.heat.skmesh, setup.heat.elemtype).N, 293.15)
        field, _ = solve_magnetic_state(setup, temperature, linear_solver=RecycledLUSolver())
        _write_json(initial / "metadata.json", dict(parameters=asdict(p0)))
        _save_state(initial / "state_0000.npz", setup, temperature, field, plan, 0)

    fixed_hash = _thermal_mesh_hash(setup)
    records = []
    for state in ("cold", "curie", "hot"):
        if reference_directory is not None:
            setup, temperature, field = load_saved_state(reference_directory / f"{state}_baseline", 0)
        # These are controlled spatial test fields, not states at claimed times.
        basis = Basis(setup.heat.skmesh, setup.heat.elemtype)
        r, z = basis.doflocs / np.array([[p0.radius_m], [p0.half_length_m]])
        temperature = 273.15 + (
            np.full_like(r, 20.0) if state == "cold" else
            650 + 300 * r**2 + 40 * z**4 if state == "curie" else
            1100 + 30 * r**2 + 20 * z**4
        )
        if state != "cold" and reference_directory is None:
            print(f"Mesh study: solving the common {state} predictor...", flush=True)
            field, _ = solve_magnetic_state(
                setup, temperature, field, linear_solver=RecycledLUSolver()
            )
        reference_power = reference_probe = reference_q = None
        next_reference = None
        profiles = ("baseline", "air", "lean") if reference_directory is not None else ("baseline", "coarse", "narrow")
        for profile in profiles:
            directory = destination / f"{state}_{profile}"
            print(f"Mesh study: {state}/{profile}: plan, remesh, EM and heat probe...", flush=True)
            p, c = mesh_configuration(profile)
            started = perf_counter()
            # Only meshing preferences change here. Preserve the already-built
            # operators for the identical predictor and fixed thermal grid.
            sizing = sizing_view(setup, p, c)
            plan = local_plan(sizing, temperature, field=field)
            plan_seconds = perf_counter() - started
            candidate = build_team36(p, output_directory=directory,
                mesh_policy=replace(billet_mesh_policy(sizing), seed_regions=plan.seed_regions))
            apply_front_coordinates(candidate, plan)
            install_fixed_heat(candidate, previous=setup)
            seed = magnetic_seed(setup, field, Basis(candidate.em.skmesh, candidate.em.elemtype))
            mesh_seconds = perf_counter() - started - plan_seconds
            result, report = solve_magnetic_state(
                candidate, temperature, seed, linear_solver=RecycledLUSolver()
            )
            losses = JouleLossEvaluator(candidate.em, materials=candidate.billet_names).evaluate(
                result, convention="rms"
            )
            transfer_error = transfer_joule_source(candidate, losses)
            em_work_seconds = perf_counter() - started
            q = candidate.source.values.copy()
            power = float(2 * losses.total)
            assessment = mesh_assessment(candidate, temperature, result)
            heat_solver = Solver(
                candidate.heat, times=[0.0, 1.0], initial_solution=temperature,
                max_iter=p.max_iter, nonlinear_method="newton",
                linear_solver=RecycledLUSolver(),
            )
            probe = heat_solver.solve_step(1, u_prev=temperature, transient=True)
            if reference_power is None:
                reference_power, reference_probe, reference_q = power, probe.copy(), q.copy()
                next_reference = candidate, result
            worst_probe = int(np.argmax(abs(probe - reference_probe)))
            row = dict(
                state=state, profile=profile,
                em_cells=candidate.em.skmesh.nelements, em_coefficients=len(result),
                thermal_cells=candidate.heat.skmesh.nelements,
                plan_seconds=plan_seconds, mesh_and_seed_seconds=mesh_seconds,
                em_solve_seconds=report["seconds"], em_iterations=report["iterations"],
                em_remesh_work_seconds=em_work_seconds,
                heat_probe_seconds=heat_solver.step_reports[-1]["seconds"],
                power_w=power, power_relative=(power / reference_power - 1),
                max_probe_temperature_difference_K=float(np.max(abs(probe - reference_probe))),
                worst_probe_r_m=float(basis.doflocs[0, worst_probe]),
                worst_probe_z_m=float(basis.doflocs[1, worst_probe]),
                heat_source_relative_l1=float(
                    np.sum(volume_weights(basis, "axi").sum(axis=1) * abs(q - reference_q))
                    / np.sum(volume_weights(basis, "axi").sum(axis=1) * abs(reference_q))
                ),
                max_skin_band_ratio=assessment["max_skin_band_ratio"],
                max_surface_band_ratio=assessment["max_surface_band_ratio"],
                max_radial_size_ratio=assessment["max_radial_size_ratio"],
                transfer_relative=transfer_error,
                thermal_mesh_unchanged=_thermal_mesh_hash(candidate) == fixed_hash,
            )
            candidate.mesh_report["local_skin"] = assessment
            _write_json(directory / "metadata.json", dict(parameters=asdict(p), controls=asdict(c)))
            _save_state(directory / "state_0000.npz", candidate, temperature, result, plan, 0)
            np.savez_compressed(directory / "heat_probe.npz", temperature=probe, source=q)
            profile_values = radial_profile(candidate, temperature, result)
            table(directory / "radial_profile.dat", list(profile_values), list(profile_values.values()))
            records.append(row)
            _write_json(destination / "comparison.json", records)
            with (destination / "comparison.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader()
                writer.writerows(records)
            print(
                f"  {row['em_cells']} cells; EM/remesh work {em_work_seconds:.1f} s; "
                f"P={power/1000:.3f} kW ({100*row['power_relative']:+.4f}%); "
                f"max dT(1 s)={row['max_probe_temperature_difference_K']:.4f} K; "
                f"skin ratio={row['max_skin_band_ratio']:.3f}", flush=True,
            )
        setup, field = next_reference
    mesh_study_report(destination, records)
    print(f"Frozen-state mesh comparison: {destination / 'comparison.csv'}", flush=True)
    return records


def mesh_locality_study(destination, reference, *, times=(87.5, 125., 150.)):
    """Paired fresh EM solves at saved temperatures, followed by 0.5 s heat probes.

    Shared/local plans use the same accepted predictor, material law and fixed
    heat grid. This isolates axial mesh locality from the heating trajectory.
    Existing reference states are read only; results go into a new directory.
    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    reference = Path(reference)
    ledger = json.loads((reference / "ledger.json").read_text())
    metadata = json.loads((reference / "metadata.json").read_text())
    controls = CurieMeshControls(**metadata["controls"])
    records = []
    fig, axes = plt.subplots(len(times), 2, figsize=(9, 4*len(times)), sharex=True, sharey=True, squeeze=False)
    for i, time_s in enumerate(times):
        step = next(row["step"] for row in ledger["rows"] if row["time_s"] == time_s)
        setup, temperature, field = load_saved_state(reference, step,
            mesh_directory=destination / f"predictor_{step:04d}")
        fixed_hash = _thermal_mesh_hash(setup)
        reference_power = reference_probe = None
        for j, topology in enumerate(("shared", "local")):
            c = replace(controls, local_radial_counts=topology == "local")
            directory = destination / f"t{time_s:g}_{topology}"
            print(f"Locality study: t={time_s:g} s, {topology} rows...", flush=True)
            started = perf_counter()
            sizing = sizing_view(setup, setup.params, c)
            plan = local_plan(sizing, temperature, field=field)
            candidate, _, seed, _ = remesh_state(sizing, temperature, field, plan,
                                                output_directory=directory)
            result, report = solve_magnetic_state(candidate, temperature, seed,
                                                  linear_solver=RecycledLUSolver())
            loss = JouleLossEvaluator(candidate.em, materials=candidate.billet_names).evaluate(
                result, convention="rms")
            transfer_error = transfer_joule_source(candidate, loss)
            work = perf_counter() - started
            power = float(2 * loss.total)
            assessment = mesh_assessment(candidate, temperature, result)
            candidate.mesh_report["local_skin"] = assessment
            heat_solver = Solver(candidate.heat, times=[0., .5], initial_solution=temperature,
                max_iter=candidate.params.max_iter, nonlinear_method="newton",
                linear_solver=RecycledLUSolver())
            probe = heat_solver.solve_step(1, u_prev=temperature, transient=True)
            if reference_power is None:
                reference_power, reference_probe = power, probe.copy()
            grid = billet_grid(candidate)
            cells, left, right = grid.trace(0.)
            outer = left >= .025
            row = dict(time_s=time_s, topology=topology,
                em_cells=candidate.em.skmesh.nelements, em_dofs=len(result),
                midplane_radial_cells=len(cells), outer_dr_m=float(np.median((right-left)[outer])),
                work_seconds=work, em_seconds=report["seconds"], power_w=power,
                power_relative=power/reference_power-1,
                max_probe_temperature_difference_K=float(np.max(abs(probe-reference_probe))),
                max_surface_band_ratio=assessment["max_surface_band_ratio"],
                max_skin_band_ratio=assessment["max_skin_band_ratio"],
                transfer_relative=transfer_error,
                thermal_mesh_unchanged=_thermal_mesh_hash(candidate)==fixed_hash)
            _write_json(directory / "metadata.json", dict(parameters=asdict(candidate.params), controls=asdict(c)))
            _save_state(directory / "state_0000.npz", candidate, temperature, result, plan, 0)
            # Reload actual topology and field without solving, then check identity.
            restored, restored_t, restored_a = load_saved_state(directory, 0,
                mesh_directory=directory / "reload_seed")
            row["checkpoint_roundtrip_exact"] = (
                _fingerprint(restored)==_fingerprint(candidate)
                and np.array_equal(restored_t, temperature) and np.array_equal(restored_a, result))
            records.append(row)
            _write_json(destination / "comparison.json", records)
            with (destination / "comparison.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader(); writer.writerows(records)
            mesh = billet_basis(candidate).mesh
            axes[i,j].add_collection(PolyCollection(mesh.p[:,mesh.t].transpose(2,1,0)*1000,
                facecolors="none", edgecolors=".4", linewidths=.18))
            axes[i,j].set(xlim=(0,30), ylim=(0,500), xlabel="Radius [mm]",
                ylabel="Axial position [mm]", title=f"{time_s:g} s, {topology}: {row['em_cells']} EM cells")
            print(f"  {row['em_cells']} cells, {work:.1f} s work, dP={100*row['power_relative']:+.5f}%, "
                  f"max dT(0.5 s)={row['max_probe_temperature_difference_K']:.5f} K, "
                  f"outer dr={1000*row['outer_dr_m']:.3f} mm", flush=True)
    fig.suptitle("Independent radial counts with conforming all-quad transitions")
    fig.tight_layout(); fig.savefig(destination / "mesh_comparison.png", dpi=170)
    plt.close(fig)
    mesh_locality_report(destination, records)
    print(f"Locality study saved: {destination / 'comparison.csv'}", flush=True)
    return records


def mesh_locality_report(destination, records):
    """Publication-friendly measurements, with the frozen-state scope explicit."""
    selected = []
    text = (
        "# Local radial counts in TEAM36\n\n"
        "Paired fresh EM solves use the same accepted temperature and magnetic predictor. "
        "Only the fully hot prefix is rebuilt; cold/front cells and a two-axial-cell guard "
        "are retained. The independent 6000-cell thermal mesh is unchanged. "
        "Hot rows are connected by conforming Q2 quad transitions, with no hanging nodes.\n\n"
        "Times include planning, mesh generation, seed transfer, EM solve and source transfer; "
        "they exclude mesh diagnostics, checkpoint IO and the matched 0.5 s heat probes. "
        "These are single-sample timings, not a measured full-trajectory speedup.\n\n"
        "| Time [s] | Shared/local EM cells | Shared/local work [s] | dP [%] | max dT(0.5 s) [K] |\n"
        "|---|---:|---:|---:|---:|\n"
    )
    for row in records:
        if row["topology"] != "local":
            continue
        baseline = next(v for v in records if v["time_s"]==row["time_s"] and v["topology"]=="shared")
        selected.append([row["time_s"], baseline["em_cells"], row["em_cells"],
            baseline["work_seconds"], row["work_seconds"], row["power_relative"],
            row["max_probe_temperature_difference_K"]])
        text += (f"| {row['time_s']:g} | {baseline['em_cells']} / {row['em_cells']} | "
                 f"{baseline['work_seconds']:.2f} / {row['work_seconds']:.2f} | "
                 f"{100*row['power_relative']:+.6f} | {row['max_probe_temperature_difference_K']:.5f} |\n")
    text += (
        "\nEvery saved state passed an exact mesh/field/temperature reload check. "
        "See comparison.csv for the instantaneous skin monitors and conservative source-transfer error. "
        "The monitors remain diagnostics; a frozen-temperature comparison does not establish "
        "mesh/time convergence of a new 300 s trajectory. The original reference run is unchanged.\n"
    )
    (destination / "comparison.md").write_text(text, encoding="utf-8")
    table(destination / "comparison.dat",
        ["time_s", "shared_cells", "local_cells", "shared_work_s", "local_work_s", "power_relative", "max_dT_K"],
        np.asarray(selected).T)


def plot_mesh_overview(records, destination):
    """Plot only the accepted billet meshes, with no overall title."""
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    fig, axes = plt.subplots(1, len(records), figsize=(3.1*len(records), 5),
                             squeeze=False, layout="constrained")
    for j, record in enumerate(records):
        item = record["accepted"]
        ax = axes[0, j]
        ax.add_collection(PolyCollection(item["polygons"], facecolors="none",
            edgecolors="#353b43", linewidths=0.22, rasterized=True))
        ax.set(xlim=(0, 30), ylim=(0, 500), xlabel="Radius r [mm]")
        ax.set_ylabel("Axial position z [mm]" if j == 0 else "")
        ax.set_title(f"t = {record['time']:g} s\n"
            f"{item['cells']:,} total EM cells; {item['dofs']:,} complex DOFs", fontsize=9)
        ax.grid(False)
    for extension in ("png", "pdf"):
        fig.savefig(Path(destination) / f"mesh_overview.{extension}", dpi=200)
    plt.close(fig)


def mesh_preview(reference, destination, times):
    """Show accepted meshes and the next policy proposal, without field solves.

    Source checkpoints are read only. The exported VTU/NPZ files contain the
    actual mapped mesh, rather than the intermediate Gmsh logical seed.
    Colours describe sizing zones within one physical steel material.
    """
    import matplotlib.pyplot as plt
    import meshio
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch

    reference = Path(reference).resolve()
    destination = Path(destination).resolve()
    if reference == destination:
        raise ValueError("Use a separate output directory for mesh previews.")
    ledger = json.loads((reference / "ledger.json").read_text(encoding="utf-8"))["rows"]
    selected = []
    for target in times:
        row = next((v for v in ledger if abs(v["time_s"] - target) < 1e-9), None)
        if row is None:
            raise ValueError(f"No accepted checkpoint at {target:g} s in {reference}.")
        selected.append(row)

    # Keep only plot arrays after each state: solver/overlap caches can be large.
    records, report = [], []
    colours = ["#e1e4e8", "#b9e2d4", "#83b9e6", "#f6b75f"]
    zone_names = ["Cold bulk", "Hot bulk (T >= 770 C)", "Surface skin band", "Curie shell"]
    cmap = ListedColormap(colours)
    norm = BoundaryNorm(np.arange(-0.5, 4.5), 4)

    def snapshot(setup, temperature, details, plan):
        mesh = setup.em.skmesh
        polygons = mesh.p[:, mesh.t[:, setup.em_cells]].transpose(2, 1, 0)
        centres = polygons.mean(axis=1)
        thermal = LayeredQuadGrid(Basis(setup.heat.skmesh, setup.heat.elemtype))
        zone = (thermal.sample(temperature, centres.T) >= 1043.15).astype(int)
        # Show policy bands sampled from the accepted state, not material IDs.
        zz = np.array([v["z_m"] for v in details])
        surface = np.interp(centres[:, 1], zz, [v["surface"][0] for v in details])
        zone[centres[:, 0] >= surface] = 2
        shell = np.array([v["shell"] if v["shell"] is not None else (np.nan, np.nan)
                          for v in details])
        inner = np.interp(centres[:, 1], zz, shell[:, 0])
        outer = np.interp(centres[:, 1], zz, shell[:, 1])
        zone[(centres[:, 0] >= inner) & (centres[:, 0] <= outer)] = 3
        return dict(polygons=polygons * 1000, zones=zone,
                    cells=int(mesh.nelements), billet_cells=len(setup.em_cells),
                    dofs=int(Basis(mesh, setup.em.elemtype).N), plan=plan)

    def save_mesh(setup, filename):
        mesh = setup.em.skmesh
        material_ids = np.zeros(mesh.nelements, dtype=int)
        materials = list(mesh.subdomains)
        for number, name in enumerate(materials, 1):
            material_ids[mesh.subdomains[name]] = number
        meshio.write(destination / f"{filename}.vtu", meshio.Mesh(
            np.column_stack((mesh.p.T, np.zeros(mesh.nvertices))),
            [("quad", mesh.t.T)], cell_data={"material_id": [material_ids]},
        ))
        np.savez_compressed(destination / f"{filename}.npz", em_p=mesh.p, em_t=mesh.t,
                            billet_cells=setup.em_cells,
                            heat_p=setup.heat.skmesh.p, heat_t=setup.heat.skmesh.t)
        return dict(enumerate(materials, 1))

    for row in selected:
        target, step = row["time_s"], row["step"]
        label = f"{target:g}".replace(".", "p")
        print(f"Mesh preview: loading accepted t={target:g} s...", flush=True)
        setup, temperature, field = load_saved_state(
            reference, step, mesh_directory=destination / f"seed_t{label}")
        with np.load(reference / f"state_{step:04d}.npz", allow_pickle=False) as saved:
            plan = CurieMeshPlan(
                seed_regions=saved_seed_regions(saved, setup.params),
                transition_bounds_m=None, required_bounds_m=None, reason="saved accepted mesh",
                row_z=tuple(saved["row_z"]), row_r=tuple(map(tuple, saved["row_r"])),
                local_z=tuple(saved["local_z"]),
                local_r=tuple(map(tuple, json.loads(str(saved["local_r"])))),
            )
        _, _, _, _, details = monitors(setup, temperature, field)
        accepted = snapshot(setup, temperature, details, plan)
        materials = save_mesh(setup, f"accepted_t{label}")
        thermal_hash = _thermal_mesh_hash(setup)
        thermal = setup.heat
        heat_mesh = thermal.skmesh
        heat_polygons = heat_mesh.p[:, heat_mesh.t].transpose(2, 1, 0) * 1000
        heat_dofs = int(Basis(heat_mesh, thermal.elemtype).N)
        next_plan = local_plan(setup, temperature, previous=plan, field=field)
        decision = next_plan.remesh_decision
        if decision.remesh:
            candidate, _, _, _ = remesh_state(setup, temperature, field, next_plan,
                output_directory=destination / f"proposal_seed_t{label}")
        else:
            candidate = setup
        unchanged = candidate.heat is thermal and _thermal_mesh_hash(candidate) == thermal_hash
        if not unchanged:
            raise RuntimeError("Mesh preview changed the fixed thermal mesh.")
        proposed = snapshot(candidate, temperature, details, next_plan)
        proposed_materials = save_mesh(candidate, f"proposed_t{label}")
        records.append(dict(time=target, accepted=accepted, proposed=proposed,
                            action="Remesh" if decision.remesh else "Retain"))
        report.append(dict(time_s=target, step=step, remesh=decision.remesh,
            reason=decision.reason, accepted_em_cells=accepted["cells"],
            proposed_em_cells=proposed["cells"], accepted_complex_dofs=accepted["dofs"],
            proposed_complex_dofs=proposed["dofs"], thermal_mesh_unchanged=unchanged,
            thermal_cells=heat_mesh.nelements, accepted_material_ids=materials,
            proposed_material_ids=proposed_materials))
        print(f"  {decision.reason}: {accepted['cells']} -> {proposed['cells']} EM cells; "
              f"fixed heat: {heat_mesh.nelements} cells", flush=True)
        del setup, candidate, thermal, field

    def draw(ax, item, *, zones=False, ylim=(0, 500)):
        collection = PolyCollection(item["polygons"],
            facecolors=cmap(norm(item["zones"])) if zones else "none",
            edgecolors="#353b43", linewidths=0.22, rasterized=True)
        ax.add_collection(collection)
        ax.set(xlim=(0, 30), ylim=ylim, xlabel="Radius r [mm]")
        ax.grid(False)

    def save_figure(fig, name):
        fig.savefig(destination / f"{name}.png", dpi=200)
        fig.savefig(destination / f"{name}.pdf")
        plt.close(fig)

    plot_mesh_overview(records, destination)

    # Prefer the saved state with local row counts, so the real transition is visible.
    chosen = next((v for v in records if v["accepted"]["plan"].local_r), records[-1])
    item = chosen["accepted"]
    plan = item["plan"]
    fig, axes = plt.subplots(1, 3, figsize=(12, 8), layout="constrained")
    draw(axes[0], item, zones=True)
    axes[0].set(title=f"Accepted EM mesh at {chosen['time']:g} s", ylabel="Axial position z [mm]")
    if plan.local_r:
        counts = np.array([len(v)-1 for v in plan.local_r])
        changes = np.flatnonzero(counts[1:] != counts[:-1])
        start = 1000*plan.local_z[changes[0]] if len(changes) else 0.
        cut = 1000*plan.local_z[-1]
        for ax in axes[:2]:
            ax.axhline(start, color="#703da0", ls="--", lw=1.4)
            ax.axhline(cut, color="#703da0", lw=1.4)
        draw(axes[1], item, zones=True, ylim=(max(0, start-8), min(500, cut+8)))
        axes[1].set_title("Local-count transition (zoom)\n"
                          "Purple lines bound count-changing strips")
        axes[0].text(0.7, cut+5, "Shared cold/front mesh", fontsize=8, va="bottom",
                     bbox=dict(facecolor="white", alpha=.85, edgecolor="none"))
        axes[0].text(0.7, max(5, start-10), "Independent hot-row counts", fontsize=8, va="top",
                     bbox=dict(facecolor="white", alpha=.85, edgecolor="none"))
    else:
        draw(axes[1], item, zones=True, ylim=(460, 500))
        axes[1].set_title("End region (zoom)")
    draw(axes[2], item, zones=True, ylim=(460, 500))
    axes[2].set_title("Billet end region (zoom)")
    handles = [Patch(facecolor=c, label=name) for c, name in zip(colours, zone_names)]
    fig.legend(handles=handles, loc="outside lower center", ncol=4, fontsize=9)
    fig.suptitle("Adaptive sizing zones within ONE steel material\n"
        "Surface and Curie bands may overlap (Curie colour takes precedence). Axis scales differ.")
    save_figure(fig, "adaptive_zones")

    fig, ax = plt.subplots(figsize=(4.5, 8), layout="constrained")
    ax.add_collection(PolyCollection(heat_polygons, facecolors="none", edgecolors=".35",
                                    linewidths=.25, rasterized=True))
    ax.set(xlim=(0, 30), ylim=(0, 500), xlabel="Radius r [mm]", ylabel="Axial position z [mm]",
           title=f"Fixed thermal Q2 mesh\n{heat_mesh.nelements:,} cells; {heat_dofs:,} real DOFs\n"
                 "Unchanged during EM adaptation")
    save_figure(fig, "fixed_thermal_mesh")
    _write_json(destination / "mesh_preview.json", dict(reference=str(reference),
        field_solve_performed=False, proposal="Geometry only; an interpolated A is only a Newton seed.",
        states=report))
    print(f"Mesh images, VTU geometry and NPZ arrays: {destination}", flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/team36-single-250s"),
        help="Fresh result directory, or the existing directory with --resume.",
    )
    parser.add_argument(
        "--end",
        type=float,
        default=250.0,
        help="Final physical time [s] (default: 250).",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Continue the identical saved configuration.",
    )
    parser.add_argument(
        "--stop-after-time",
        type=float,
        help="Stop at an accepted checkpoint, retaining the full configured time grid.",
    )
    parser.add_argument(
        "--export-only",
        action="store_true",
        help="Regenerate plots/DAT without solving.",
    )
    parser.add_argument(
        "--mesh-profile", choices=("baseline", "coarse", "narrow", "air", "lean"), default="lean",
        help="EM policy (default: lean); lean narrows only after Curie; coarse/narrow are aggressive trials.",
    )
    parser.add_argument(
        "--mesh-study-reference", type=Path,
        help="Reuse baseline cases from a previous study to test cautious air/lean policies.",
    )
    parser.add_argument(
        "--mesh-study", action="store_true",
        help="Compare all three policies on cold/prescribed Curie/hot states, then exit.",
    )
    parser.add_argument("--mesh-locality-study", type=Path, metavar="REFERENCE_RUN",
        help="Compare shared/local radial counts at saved 87.5, 125 and 150 s states.")
    parser.add_argument("--mesh-preview", type=Path, metavar="REFERENCE_RUN",
        help="Export accepted/proposed meshes and sizing-zone images; no field solve.")
    parser.add_argument("--mesh-times", type=float, nargs="+", default=[12.5, 62.5, 125., 250.],
        help="Exact accepted times for --mesh-preview (default: 12.5 62.5 125 250).")
    parser.add_argument("--shared-radial-count", action="store_true",
        help="Use the legacy common radial count instead of local hot-region coarsening.")
    parser.add_argument(
        "--references",
        type=Path,
        default=DEFAULT_REFERENCE_DIRECTORY,
        help="Use external digitized curves instead of the embedded reference data.",
    )
    args = parser.parse_args(argv)
    if not np.isfinite(args.end) or args.end <= 0:
        parser.error("--end must be positive and finite.")
    if args.stop_after_time is not None and (
        not np.isfinite(args.stop_after_time)
        or not 0 <= args.stop_after_time <= args.end
    ):
        parser.error("--stop-after-time must lie between 0 and --end.")
    if args.resume and args.export_only:
        parser.error("Choose --resume or --export-only, not both.")

    destination = args.output.resolve()
    with _output_lock(destination):
        if args.mesh_preview:
            mesh_preview(args.mesh_preview, destination, args.mesh_times)
            return
        if args.mesh_locality_study:
            record_environment(destination, datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ"))
            mesh_locality_study(destination, args.mesh_locality_study)
            return
        if args.mesh_study:
            mesh_study(destination, args.mesh_study_reference)
            return
        if args.export_only:
            if not (destination / "ledger.json").exists():
                parser.error(
                    "--export-only requires an existing accepted-state ledger."
                )
            export(destination, args.references)
            print(f'Plots and DAT files: {destination / "publication"}', flush=True)
            return
        if not args.resume and (destination / "metadata.json").exists():
            parser.error(
                "Existing run found; use --resume or a fresh --output directory."
            )
        if args.resume and not (destination / "checkpoint.npz").exists():
            parser.error("--resume requires an existing checkpoint.")
        params, mesh_controls = mesh_configuration(args.mesh_profile)
        if args.shared_radial_count:
            mesh_controls = replace(mesh_controls, local_radial_counts=False)
        times = publication_times(args.end)
        attempt = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        record_environment(destination, attempt)
        print(
            f"TEAM36: RMS {params.current_rms_a:g} A, {params.frequency_hz:g} Hz; "
            f"{len(times)-1} intervals through {args.end:g} s.",
            flush=True,
        )
        print(
            f"Air half-domain: r={params.air_radius_m:g} m, z={params.air_height_m:g} m; "
            f"fixed heat grid: {params.fixed_heat_radial_cells} x {params.fixed_heat_axial_cells} Q2 cells.",
            flush=True,
        )
        print(f"Results: {destination}", flush=True)
        print(
            f"EM mesh profile: {args.mesh_profile}; "
            "state-dependent sizes: material.mesh_policy (CurieMeshPolicy).",
            flush=True,
        )
        if not args.resume:
            print(
                "Cold start: 20 damped Picard iterations, then Newton. Building the initial mesh...",
                flush=True,
            )
        started = perf_counter()
        completed = False
        _write_json(
            destination / "publication_status.json",
            dict(
                completed=False,
                running=True,
                export_completed=False,
                started_utc=attempt,
            ),
        )
        try:
            with sample_resources(destination):
                result = run_simulation(
                    params,
                    mesh_controls,
                    times,
                    destination,
                    resume=args.resume,
                    stop_after_time=args.stop_after_time,
                )
            simulation_wall = perf_counter() - started
            completed = result.diagnostics[-1]["time_s"] >= args.end
            _write_json(
                destination / "publication_status.json",
                dict(
                    completed=completed,
                    running=False,
                    export_completed=False,
                    accepted_time_s=result.diagnostics[-1]["time_s"],
                    wall_seconds=simulation_wall,
                ),
            )
            print(
                f'Simulation saved through {result.diagnostics[-1]["time_s"]:g} s. '
                'Creating final plots and DAT exports...',
                flush=True,
            )
            export_started = perf_counter()
            export(destination, args.references)
            _write_json(
                destination / "publication_status.json",
                dict(
                    completed=completed,
                    running=False,
                    export_completed=True,
                    accepted_time_s=result.diagnostics[-1]["time_s"],
                    wall_seconds=simulation_wall,
                    export_wall_seconds=perf_counter() - export_started,
                ),
            )
            print(
                f'Finished. Plots, data and measured run report: {destination / "publication"}',
                flush=True,
            )
        except (Exception, KeyboardInterrupt):
            import traceback

            _write_json(
                destination / "publication_status.json",
                dict(
                    completed=completed,
                    running=False,
                    export_completed=False,
                    error=traceback.format_exc(),
                    wall_seconds=perf_counter() - started,
                ),
            )
            raise


# Embedded digitized reference DATA. The simulation code above is ordinary Python.
# These are the original 44 DAT curve files, unchanged, plus digitization provenance.
REFERENCE_DATA_SHA256 = "a8fa65e05a8f9a206b3330857acb348980a9e77e776c75558aa35a72fee45093"
REFERENCE_DATA_B85 = """
c-oZxOUphzv*n3>m4_Oe8=ViHHH|&8J@U}7*>;zkhHg`ocY(oQ-fM-flv1%0>h*?q^W6IV^U6%64k0OG#sBv|{XhSg|GEGBzx^No
*Z=na`M3Xwss8;>|NbBU>3{#9{_DU0Pyfq*`+xu2|KorA=Rf}Q|Mp-0^MC#K|M+kJ^*{gH|M-9Ve}#X>%ztg9kaNPHf4TNi`j}n7
Xsz|qV+HAdC51RgBdNLd9!IH4a7k#PxAe~p{D(E?R!Lf&A;(;jlF>&Gt>g?+{!%Y7*Fn;I$u-1KrY9rJm|IFIf{ecqQ^x;{%-UjU
UCB(P;Qpnxe`bt-JrDd*jEoWb#H*y6L|op+oW(%>E4|e*hk;%yDu{QvK@2meipv4UU!Ae1-VL-iM~QI?m~BLS16+~PU(TVXHVINK
rT3JofH70cco%^77usleH-a2T7zsZuptKoMnRwhZQG0FRs}qz^P+$0-0`knIPdshT_*w~nBrBgi@Q14hHPw+C-y(N>s!(IH*Q*sZ
Uh(M!j9F^R4ObLvZE2KD&`QVWtuYJeb>=W4uPA>Jm0VV(_kfBD5iQk&JZo+EpaA_3ztm#2r|q-HS;y!e;2lD)ao~!IJBHBFHVh2B
2dcGsFe82fl}J$WnPx?`87TM`l^@)dqw_>I8G!LuO2T`gC#1iCy6jdVuDszFX0Ldrmj3vSOJsShcvf^+DIW!WDzKhf<@4c-6@pYi
GCG?8+&5*b@;1>|dqnjR<Tg9ngk5oiIZ%DPb<g+%y}4(Wqw}M&r8)&<R8bun57paWjS)SC<vooSBgPzGjy97+3DN)13>~9K8VYjD
wG50(*R#5J`cMBmH)Q^oe__mw=ztBwRJBnq77RpvWK^&N7)Mjacdr1Aoon>zMp+NeC>t|>8hvrtsD$1ZW5TmfPbx;M%+Ue&M<*Nu
A3RSt{(3TNNwx7yqPzc1{4PcvH!^#2M&^i~*wH|&v*SNw>ll}7NJ20x#E|e4AO$ah>S)D{=8n8Z^H|1TiV3a2o*Io6?H;3q64ctP
0d3|V3>AO)Pqtw<132=U0V29&Xth|c2dQA8&K8B7xgnxg4h#+$CGWYxgMzk(2@7{Yw?wt)U&lX_1||cH;-TX2d(!YAkJt+S`X}~)
I}X&kn@u7*LC0VbLcC{_i0(8nU}hT$F^#m0QF!?BJ;`AFKr0#1deeK7K^wyG)pA(l_L*cbO7fiw?s!i!abmoTyxb}zqc5ivSnadm
D-2Y1x@R945NL>)4@S9WA774JjgFiDlLE&eOo(~j(-Q83Y72bBYg$SH^P4^3xTmEQ8wMeCv^ei+36G3X7-mjfvrile-xYI7N|<EO
0MQBV`6{K(M%G74_k4v0jAjvP&2GNJ^ofo!_`COfl?q1XS_4|IfrhToa!ddixktojFZV=-nn%B!XsPX<$k4LTkub7`YM|DEmdnR&
7=I#1vvSXHs4zV4#85Ks84lAo`d1j}d)EvH)9kM$j3YVUGh7;&jsgtEl58dm9EaEv(x`uErLpC5O?_!%K%E^=((kD+2ad1kz;RtL
N1o{E1t8-IG2=9wH(*_)Jn(h?$q|DNN4Jpf*%B@I4`w00QoE;1bV7U^jK$gJ-Gt86Fx01iFg;;xMK=xYo<}oAKQt+HY&VahGyL&a
%NRCY28>B;ivM7W!fb$naJ@Ks*c^D^`48qtd?pl^e9yeOp%37zhINlU^P)juR)AR%Y}POM2&uCr<N-q-74j>u4MQHP>K_cae+eHW
b$h)s8lS5DgGm-+J!faT0mgFtKDyjLCE}GD=FMRrqoPS*+^-Q}(o9Ahv0uXEh6hEr`3F-rEmaJj@wNu=ssF4Wr*vBbDEs3OP}c<w
)ltw(QI1I)(?y<E<(LLBOktw>2fYoWT&iI`?Xe&5QSj`%W4sLrJSF}aTK#H-9Yb)%hl&5-q48x3#sQX(h~J#(y#LhL@k^8a(g2<b
O%THop8pRs&=~8XI6vZ5|3P~}9iXCyvrsU|V5lA#(Z_9}U?jk}QSjt;YnWqb+cOhjG(w9nyhFbK^rlM<|9#5^PmWOmy=s{o34<wS
=TNec2@8N@7fd<~-x&1*dc89@JUI(N^hI<eOq9#qcrWU1@-iJJ26wD#@KJ}G>^*r+_UO$Rn=-zRpST@)P23oE@YT`EvYUo)@S27L
W{Zk-ZA)%ay}@f%MTf?KJ@T3)U$f^8Ub82D1XCmWM|G3r4PKLEz>I|Ehk4+h^BmZ79?CPTwbyb_Z4R8N4WP3r*XmYW4xAYbJ(O=%
`kFq^eB{8Hj{so)!9=X>o^~8K(+<F3KMKjsA|5=m2pSl!N9829Q1W08{cMu#k#h}oXT0`ckJq$h@tIH&?H*MeIKztjsWVJ?u!o83
ar6DB9}QrP{rA@~n3lPch%MR@1IBLXm^6wI%t8s%4<-SS&Xq(?%`XaW@?I3cP)DnpFa~}9b>wBNbN4E<iFId1J8-%$MlTown0T7&
r8ju>QamfB^;oCd7V+S8#)z?fqNl`u8=xMX&KUD##~H(!jUH^X5mle@Ex0PYZ9NZ8-$J)StA<tFFFVYaZ#yh<vPk#}!&x>SY|91!
Mj*PunwXDK;K4Qu+)tf}*@HbXUypnB6bJSMeAUR+g&a6t=w0jYnf3zt{+_OH{VUt5SpK2OWo`l3Rsf7heEHg@kh6PmnS9q2>`2Cx
oiK%9nTFvFk6G5v<!krgDt~qC%X++a6&!g@^SQ%1jI2z*tLw?xRk*BC3=>$uV6sVQ7oME`22A)EKQLrhzZ2}pYiM~Jx7T(9>H>ep
)_<eX*=}&;wcU^>Y6L&sk~2UYIOEr4Lto=po>=@9Ob=<g&4$aqzHAmxj?ID^W`AEBpJ%I~gu%UY)O)=L$;(uK50YpKe-rkU?G3(d
oXduPZ#Ce{V3COVGNya0!Gk^CmejbTJ;z!QpYiru4!k!TO2*8Al~!CU%wsNH>x8$tgm#J5LEvG-J#=G<zScz5*-`J6#oLTRlY!-4
>u+hj_ZqGh$9t&9H-y#8uj%$0uBFJ!?kXKiQnc~V+r8I-x5rE1Oa2VCZIE4Sm-nQBQI~@<K7YF>jcZZ!w$w0IV!)&|9B)hQz1n$i
HQ>Iqo4HQBr=M#X^qziT0AmG*mR_7`cdd`!TMgF=>233&Ibm%Vm)-HU`L3nYYl^#8PVXu1S}MJb#EOv-mE7Z6SZ^Z{T?YdTYGh4h
XR86rS$?zWHX86QxHzUB+(rXx9-}9$!rE?YvjsGNe7u&%ZEa#OMXlj=a=)iz3?}%LlN(s~bd2!|Ka5IQ3&yk2&|vB`ER4rm+#bWV
l|YLIHr%`oSF|AvI<VW8eR?(;ur@>+o;*FdHX2%Eb>jC{&7O@0jC*LqSlcwW(*TPc^_e(yTssZuv)s;0?YD2RjS37g=&Ld1^%lpd
=os+OpL<wuadsLoHly$HpS63Z0n;8jd*lxLz0=S!=1k1|7%%Uw28@+>b~N)D@2v*3MDBxOc4@aogZ_b<VkdDH4Z7MNhn$|>qM)Pa
b1xpP?KXArLYUqIkLqqy2Q`ebi3d&Zt%g3)4p6gsZE76@2ouyFx4LF^YX}T&sD!~DLp$gCQ|z4ZubhQ6HX00JHUpw(VYJ8GScIIt
29U;mz%u+o;Rdh61GEut5T>=$_*xA(a8?5eqb?eLDb+2s9XLimdJ*e>4LvV={4PIhVAM071TUD~8qtBXMtuF!WkcWP$Ao@A>bp^U
up9MN9q+d5z{?tcRr$4Sy~<y<`1`9~wzvbo7Rs$y%=9UCzshysnCJ;JGAbv;=uC7Bkuc<79oc5s^`~pP?O!^_!$inKfNZnr)pk8O
ZMTQY4*@GTIs@8~mjQi^T9+~G$uWjIEI9PaYI_-1U-0Buw$~td8L*xl3l{wd#%YbUJ2TaRW2IuA!)Teg{J5=A4|XTL#^ATn>A^NS
J1j+fc5dU}MyChc=tS4x2}xP^J~pQ--zMiZ{J%|32hPBOpM#kcQKR!7I6T-U=QWeOZB7p!o3q1s#bgou?m~y{nlX9*_8E`K>A*HQ
uc_*7a$@vCCm-C0yG>39j>&mVZtroiV}O9U8HP7GuUYSHa-yknNa^d4?wFjed|RB?Ecv!L`{1Laj;FIYuj%t`alWU|x50T$pl^fI
gU8^!Cf2vXdCjD6gL8z8Ho=wkeYWMxx4}7JnHPEvjC7lvBXW=mY}&WU>A^NRN5s;jStGhlPV^eg4kbmu1LVOrIkC<|4YF-Ilhc7S
4`P18WQM6@8Nz2C^kAEuu<y|mTTZJEx5??skI6Z5;(;41%KHq<m7l40VC8|vmBzA*&XnrGo>Ecy_}z)6_PnQ~3*`F;+;lYhzcd}a
`^`P+IC6G|-d*R~r*+^pO}#tSwVUI~+0D87+dWM=a`tSlu6R#VH+gNqynE?Af8F3UeZ9NsJ%2g!n!xTZ{F=ZVI1|{rZ@;Zf2hPlP
b?)~B=E0u8u3rD1!93Vg*wyRbGnEH>rn-iM_e|x$nW?Vf;5{XIu&1PJICxD-zI;zf*J$vbk{mcw(ls2sXC4R6%yW$g@2SUwJ@;JQ
`91eIaOR$CJb2GB4xBj#GbctM7(DIX)bQndj=@jjYoZq10hcd7Qwf%E0nMVXvH3NX+~75p)C_BX!cd%U#<;<2#;6@%v(rn~O$;}9
O$-gqc$(9s8~+{H<9{pMXO3kJ&adIzfxUFXw9j2;*haR@z5d*T^Z)tZ|L6b9fBuhu)lqshZuQb9mg5PmZ`25nq>~~#nbFUyE5dRN
4Z6k;G&47>Dm#}$nH%^R1N5StVGHB4hOCIovNg1LGB|=^q!dy(PGGuEdQsu31%pr5_r)@F(tR|2{9x<cYezp&G<fVcI9GU7F<D`D
!4R$}r%5M;`f(K=uFzJ|YO1{z3@b2Y6k%M&aNetsh7}X$i>MEQhEJcQp|#Yw5!&expa}CajOU#7PMz~7C*q+f4SXxuP5R`WZ30t%
)%WED!9`})$H1zTX9_*&RTye9oS^sWRTvfvg8@G7H88Wn=*U^yEqdvsIS{m>&{}%Tuu}C0If+;9#z}41Fh#dd`8^CoiA~h{!Q{!y
Xx(;^=xl-!J#sX31nm#AY~)Dn36DrHw-rx#OZ2xi1w>3V8P%r%ogK|0%Kh=gnAKab4(|wtmPEr$2!<R?o1GJpCotFS07^*V*nx>U
E5T5N^|rnZDi#wxj20!84hJzLA<agWp7a`6(r63y<C=~sC~>+_f=Ruy3kpG_njG5n<Iwz1AD@86Z-s%PSD=578CD;^2;)R5#`rRo
G>*ry$TMfQ0GPEjI6Q#~1p92tv!OY2!ws!aNrR0tvNl3=wU)VZ(WlO^InWS3-UmZg#Y#t;VK$=<Gp#-w?V5<6lP7qcD0_m=*?B1F
1BkH9O1PwHIWEpL!IU(ZG4^dd7<hS@Y()q+C)hz1z(Q=Cj+E2{!(?#s@&wZf>SlgigLVVMIq5Ugn(z3g`kpYoPz57?TmxIXr?1x;
1GZ@FL7#0hXdqaV_5=e5zV)n1@C>cgsL#eJE5aW9xCT=+7lHCU>9g7}(Uq(uSFWo2$2I7Mc=D8#V2Ot|n&sIl-SY4ys$K(g7wgEP
UmKmXpqIjgR>HAJYZ@)RW9+Kh*lNOX4^!m>WIDB>D=Mk5g3&v)0uo+?epMd?tpnEb)L+Z7n;*AU&ETnP`1sVeh(dd}ioRm<8awsR
)b|860F!|er6+U3CL2|+!Kb9Vf|ld^qt&Djf=Q)gM%23$?t*e{F9b6v%#8l=WZYuI;;&C7Xqi}&e*N0$6F*n=8jQkdAZB)Yf@(|L
k5N)N7?q^YhVPNNog#6Ot@E4ZVI9Pg#O0Z-={#XOz{svo-8*BBLf89@5b){pM_t3_WiVv^xCSdtOyyCZ0MAQP;sY?o34=ryLi@hQ
HuNJ*?i^#%(JGj*Z_s(WRyDnbx!RFth|!A&)qO@KJk)_TnUyp~(4_Kl4LS%$9eHSm+mwuo`yl%a(-U+M*ijfle57m7^kSsxFQn4@
vv5KXGHBqy4i*CI3sya>NhOJ!7cqYjj72=M`uH_0;saw%efhK{N6@!H6>$G2DWEgL!0@UBUx2Iis06caWGIo4@w0!mY6kl!7Wp67
pbZw(saC*fFkcuErep>lNJhP8qTdX<S1Z8;h5<h4o6d?+qU4VX<u^-s*^ghFwi1u>Y$I6Qn+2bGf|^FB3rPtEURW}%D#7x|JpYBj
BEY+1$)zM=5XV%m&&B~XqqaY;L4!wqe}Ks;@#}R`Y$zI9jvuNk5Ze>jcyVS0XwCsELHjm$@c1jvz!7UsZFL++68E^!t(2hWVyRp{
2)CxvVBD@JV-%WG`fM<MA}wqEHOvNBcF&;CRx92a-&6snkXeF_Dvrz*`k~igc{DH>eLQsIZaT(leSp?Dv4oFD!{oxfj;I7PBARHO
9|S8w%;Zf0Y@Y$MRbK~VQ7|)H$xJr5YE2IeHxq5@gJcf5<>MQmMkl^a(`UntIy<RegT-bspC={U+Mr3RgpY<#p>N9V&VY`npNB4<
yhaEffa6EeX23%o{9v}p#gWQkKpQCCIk0qUS*m)P2NbLs1&yK0*~Z+LBt!fQiK|WYSOMJU#(*=uAOp-b9(ar<Ai-M0m#bco0TXlQ
k<L`mJAIO)7i4(JD>%T@kJ_^cGH^c|i%Kou$1P5ep>WBHg<)0@!I~;KV4lIkaORJn;)X(GGxh*K25aZz3Jg8dBq{_<Hk70Q<|FMb
1)X=OA2+9_f=#m?%*u6=UcucwbXKjBgeDSbYYITui9FvEkZ}n&k^~gAEE<{$xQR0K1sS=8dk+OLm@vHR3#QKV!SMkwgwOo(P^eh5
yj*$4v%>z=hebm`{Z{=Yw1kpu)bId(^Gh%Ug}iyuhs~%Ax+yED-9{2$++c2ms*R0nObl5cSJ(}{Zv7~axN_Lq^f1#4xXYDA!Q=>%
xN@$pVa+73VA5d!<zY|c00*WrrdKfGF52weAs5g&htl-86->}H&;lD{EIoLRA)SH=kLO|3qz^E8{-OdV6$2Yq)mcGdpfc@F59rjB
>QG=h0a8ro0qc*xJkfvd<B_oHh}o=u4|v$Y1(|@!6ZVg1#iD}?^AC_mn5H}8L7kWu>{~d%(~rTn?7-lr3VNji?vmTs<pFn8OVFo+
0aRDF@Bni!rc(VWEH+@UO|23tHsC9LT){2<kUszhXKUxae43AgD@JSLQBf-jcnWAs3=bODd0zl+Bp0n(EL1v!;=2ME4ypF2fSt;;
Y&@XbTyFXvM~}w=bmI8cGiab#6yq)Jlgv>BccBK213V`PCQS9#_DOaU9L=cp<y??+D_Fp!pHEhhBdp-aZsq|NZ?<VBpqkG?QGnrZ
TJv;(r@y6TeOwF`4E)fa;>j<j2EBRVrpM5y<)JUedA)#AKlm#t$mo0d<Duw5GJ`%7&w9D#CFK(po|@i)hfJyK4cZD4(_i8tZ{*pS
04&&A7*zmwd4h$%dw}&ihGBh+jy`NB>H@H^$YvOMFf-RgTD2IW%!KsC8I#rccvuYc+;jf`)Ran5!3<^?={+zf=TxIKH9AUVDsBis
6A#=a_o`QnljMw=6kw^@Yy2q3>X-+m0x&wGtyKkBIAYN<6ks96=A!^3L0|3v29?_ow$Sx}26_(q8Wr|y8uQ}{8hC|bTprL)9OdH*
x{4%y+6ohB=xbN*I@>Of2e3i#(LbKmwjVy~qq3`pkDtN>z>U)nz$l+t^?TEGuYNpj;|aJ~kOJsH^YPkPyTgzRANQtvq)o>jpoh=?
@qYLZ#uR`26xC~D(}vKvDQG%p4$#RaeSAFndSSt$jj&@$l)oOTTacDkIx4Wy3v4QQe7A0;IP*D-aY%7DZ>u8ZbJCk6`*JQpVPnbf
V6lbe5VsdxInNh+mB-<sGDfKA%Q35=&qsM4tdSCxx}?0Ku_k>^PDHp!o`>zRS=+nI8F&zE!SBj5Pe6veFKj&y`|_NO+{r1(dvWiQ
9wfdPc5JkU?aH}*VH>KhoPjH&=<iI1YI9reF6XW!cW0%Xhqzg*2j-N0F)2sm#M~&ai=lmRlgO73G!yPqNjb)lj4@ZraZ}h|@;o%F
F{sOZ?U1i&bB5)Y=u;`>SS#h}TMx#wKv&};<&QhNQ%^ivh<7=vzSGTlDoD%bRA4e)<pXqzA;b^BbKfyV(vgD`-el^{BfSALM-LA;
<JJBF=#o3Eo85rN&w=OR0vJ?QKOQ&1PQ>GCUD1mj%dQW=<C>wGmD~ow#FL8xG~s3kEFRDgv(^tl|Lnwtya&^EPxT&n^<Hfc#se&t
xIR{Z#Zv9%;|eU6c<v&ga))w$JXNLFaMWL_Tp8D|U*cM6el$d$sZdl+0D~c5m+9v~v&EXde*nBiX&>K-+azey`WjE{hA)RP%9GOR
HAheIuLoG*XRa+34F2(P1^OQ**HIPla4ZD50`?4sSzFq9FznE-2%vXhF*D19(HrL>0VWmMKg!3z6l>$f4S2wYkEmB<jtR5rYoJM|
nMPB93u4vsYI`~#_pV$7%p#TEcu<5dt`CK|aRxg>bfA|=U$LqH^I*1Rr2~UIpd;$n7!%*(qw&!HpsWod4|u9HsytPvm>5izsbF#!
c}nF{VxX@jiw9hO=Z||Ze5KoVj|a1u|FD2u%Cu7}Up~!+RBv&FbUm2#kJHXUorb=SVLjkYO8dA1R{i+AV(_7|0t?m1AMZiGIC}gl
ph;od{T`sdM$!Exm=PUKyDTN&Y#FB@*VKmgevCXlFf>9zr`K%MpF#z~3e~QOcEkAJt{=+I0b<i~`ah)naf^YWEonQ%m*7cC8VWL{
-*Q$!2ezz@!~zGBiI97M(FHw0?}7CMCYz{F6|uy^LQC%vDJEsdfF5Ajt9H2W0KKwdXX{VV`KEldg~7N+*aTBSXN~Bf%cE2nS9(F?
@w~a+-1F8G058R8vnA-n&xn?ogW8QenucxDKS0WKZ2kb49zv~AL5Z*dtv(#!d41_0S8x|4h7Zu_)2+4wb(+HHT8#M}>$#5~npi4!
wQB~JPGQV1fO?v?N8|yfjoHJ;6`3CEYU*)^6g8642f%9SLmM3rL@ncw&ouFJxup+)5wy_ZQGjh1rjL6}2ABl-O!$vXfAyk(GiFsQ
9+NUiY9CkFVmb8>FjI?atkdI|Yqp_)24&GEJ-Jhw7@H(ui?%y}`GMwzJ}%!H-|${U-b>bxxUPRm&Ha`}=Pv)?AyICEQlx%(oqa0e
sRV6`At<x+7M?IDf{l=1*<)VtsL)j))Ac}6=iQ<SC^}R*oR7?NEJ3gdFc{9M4^N>UI(wC*2y+Ui_+X0kH=^Fu;8C6udKT6;KI(}v
oUm9-dc-44-Ge94`o>fVrxo(?fcO}}mT}P|>SZ(w(o@2z55t-~U*ynIvq{T%f@SZZqMDGD8NJ-X2jPZmqpyo6nfnKk2OdHOyCu7<
Ck5*Vn2kw)4Rah1ptP;PUZxfRH#voH>Y_Wg5Ik^>JlIz<=*oy8P)N__MfL$s5`>#Dnh+)iqmP6P267I&=E^}pt0bZ$Wd#i8N*JPq
&_N5IyC)^6YM!%qB`q-0xHl!k)Jioy0`<;&$aIYrl4_|u5L1G#jK-byK4`hH$4$P}lW9tMNv@&06j$o8D#-;F!N;#*QIF4w1<X)F
OByE3RKgWUp{kGrbi0BDll1{2{aR23T?v~YBl-jkp5x7-mn1q%MUzwZgu$Wpqdx5vs?p6*31#*om$X7A29~mh^qXXA2GDm{36|h_
d_DE*h~wkCnTBFQ;}=qb{oKblpfm%|!xWSyX`vO$<5C9i>!ZE1j@*R4Z`?kgKC=h6Ww2Ug+?o(fP7ICdKC?%qzYg7f70_QU#3+e9
8h1JIXdFQu!Qj#886+t`Ob-BGntjw0bF5j3JshE*I@a-3iG5Hu0uL}z&|gx(fH7n}PD!K_S04IfSgKfrp1uvWVPRKH1z1L8u7N)Y
7mq!DTvIU!z@jfo&;q!n_VH_+C3xZ{0JBbKn2VCheasQ{$1qCLLAq-VFlz%h&-6YR9%@=jX`W>B4;b}>@DRsZlqXye(!y3!xjRxn
Kr=tls-Jpx9`c0n@c@ITCn0=XL${isZGiiXtzsFGl<;g3k6e|&xa3(_{vh;09y2PTqd@s+IJOJZc>XWsCDP}}32<@Aa$W&0o-{j=
t(2m6<dqiaok!>G+V8<}?Y}bY1Y3fGtQ0#p84T<U!{y$&lL9%i9h$G?I{-F9F_cIN{R!xG<@53cQ;OjhynvlX=t|5(uNJCsbze@Q
BFse1C+soT3(77?`LO-i>=XHzk8CP-g#$b5(4FDum37DgMzLY-mwf7<<9#jQ@xFFBfp|7dCv8a<WLgw>$l{X%QC0x!rZ5$BR5?9G
T(%&(bYWRCvVum@5LAgvBV+>HR6Y}c!3`hKrx)Vs9%lX!75rSqF|lEd%edmDIycQ-8uq7vL656ce4--8T^F8BOF7ym53YOyBZhiL
Q;6_jd)B(lMsydgoFoMdbPRJ8aVd`~#~?F_1#ssDMzPO@bP_bV^6jSUawJvEGZY^g0!~V&JQ(*oelqwpHX_Bu1>n`_*iwDErAE)f
%A*?rkB_j+!}Q7y<p6$x{@~FkXljL;Cp^U#u=7dXnVYCsJJB<{0vJWv@-5XyJwa+I+>Xc|Ob*9rS3U_8N3u*OTLqZ+GdDt9b|?<|
WAy<Kb~3BhDK%JDezZ=*(T;(9ImKKU$>7pVaf+b#yaJ4BSejsHa|x(yk3G}%Pry!>)dv;U;#`91)H}tKW8&}t%cw>-nLC$NT(eN5
i@bnNWi8g!JIU3{W!smZj9eI2xi|}}W7>Ls(0|5*jx`MGw%+-&%&(Y!K10E*TwJm%&&HE*jF>-P-CoW8TR@~oPi-#sR<s$DXE#;A
cCfv2a=jgFJz!X!?LuMk`A2ULSWpHqOrhyuOc#K~bEYrCmEP;EndQNtR9LpWUj^e3CZm<)gKGOVbN=%HBUOT7RDGtfBk||~qca1~
1agYhRl{$`+fi7+u<*C!la6hPFJBJ3g070F+%$O3k>)QGT4ne)W70fmnP(@=4RNP0dnHwKfMJo1z809J|7>Nw6pGQ~u=L}}v<KVY
(`7<?<!8GAEWM0*By@mmp~}C6pT`l@1I&mW%m40^s?mU915FChcx`7EO&CKnmPg}uDRt#^C`AocpPlWMGtPmA&R==HaAo&+`{oH4
d?9|OJJH)K{hR}n`!^NS@+-GTS^|QxSz@?XaSG;+Rff+OcbozR?DTf;tR63~KwplTk}(C@r=ByLjSW`-cl<atT=_hbNg7rQfAGLO
;<#gRC$US7K~?z7z8tn+W!t=yd|a9M9AGA{0DJDr@sTX*FH;cFmp@KoE_)tr$d1-A73@@h?~EYHHp|cevX+m)BlqkR@#SRe{S*ak
54BgCkhg={T}&S_9*Eu9Lz3+e(dSFbVL%URA^8M=X4OW%f`CWR?@Bk4ECP~VS4F^}KP-&^mrIa)uslz%0$?HIwtVS#9+H>)oh!F-
w>P_>Fgl{y`o`Sv3irMUDm|4cwYh+;1-m6QNfZWOU#QUQi0bYDonE0_mo6|koWRZ~6rx-WXt~TW`hadIB~7||$CXoo8~y0uVP#5W
s*%=zK6c#EXB0ibpnK_Rujme_@|9cB1TJZPF2E_r^0H()Q`yYFJmz?OOoybBv-!gQ22zYljRErAz_cTqyZ|Ll*eCG%+!*3v<O0+K
7`&k3TVlTam1icLK#K%un1Rq;ma;Fmrz-cBSx!^yCs1jvovCds^9x!9T@Zh+chs}7TVuTB>=S>Ucc_qHIb=9$p&2cyV+`S@Z^37p
+~sBZ!Jp?{pgZ^i6iCFk|9Rd~!E4~BiV4`@Q^ud?9X;WPC7r?8)}FUxY%WYlRAAwxPc4fd;1&k^JOL(Ww6FT}yh{{=K%-?EDhvfb
+5J+@8-Z<*;d|W0UOlGRwh#Ar2w;-_UK{HOJU2gTq3S3m&0htYe>$u<fc9s8J9YcrVfAWv=v1Rx@y&0)yDLLZvQ=H8YMFqY5cHiP
=k1UufPz%?)p6N6xeP=lcP*!xJF&Pgjb2f7G;(^)SF)XC%fm=dHUZ3D2#crR*><?;!zRVhbq^{lk?mucL`eH}3)|1bgf|s%4LF#m
=}s+*QhLRGl<z#K@3cMUpoj%MeST1vXqya`8VkT$s2o3B`J|*9R$M-LDOaYQQQ8W2s?~P_Aag^^bk0iu;H%&fv4Z@iOu>?MP$y6T
okb@#f3MU)Z;fmZ7^KZf10d7Ain(7F=nQoa(dSg<W<GnqmSe3(fyq0`5M2QSrE+WZNm#l0kBPENIiqv=_di(S!>;0%#aMveT=YZo
0E=P@c21wr^<>q!(iL$Cs5}P6P>X)bQIW~<mct*9?6^tc!Op|sQozy|j)80nDA|*#BH|Jm9mhTo8W&uXb$F*Z;zF9+jZ!|CU5>Ho
_(?1wutsU)@l}iHX8*vPp&LDYjDDVHk;)#)1D>)|!!i17Nw4I(ceW(1uNl*TE3p2w@PlPyAIB^YC<tqka+Y7Iaf@o*g9~qlssfZh
bIV=dZ<y07O<)hO@}`0W6E8*dce=V>zF)5R=i%j&F<JO;VrY*CR7>IK_F0->z0z4C4+W2(43^<MW2<ZUx5aqk4DHM5CQ7RneUk@l
_*MH5Jb{jtTE!l4>Si3PPY`wTv3S5mI!A4Q%!7dT+?;apg~3q*C=d&~%IBKmA{}#MQLx>BV3g1p%G^-T*I(-G^RFd9rh5UM$BK9M
@#y93Bj`B$c=U4i5p<k=JbF3%2s+L_9=)7>1RZA|k6z9`f{wF~N5|Pm$Z_`Z=;iDq=s5d$^m6tQbew%0dO7<D+0H(m9A_UP+u6sH
<Lo13JNtNYoPC6BXCF_FvyYJN?BmIC_7Sq3eLOkNK0>y$k0;yNN5FRW@q{)lT0+zZn9Kw_y7oYBs5bgwCM6vIKWZRx4$EAZC^3hk
@o@<it}Hawfk;D@(!>I&tit#fC7gU{rz@fE)cE)S7-l-HZf%~4x^O%xmvZ{Wa))0@<KYRFSA}rai&g7Cafc$0sEr0Ko!jyB%@I;2
S6%7j*I-C=JBSiOCtR%Bm2kC-p|5_BjCrHel|%@md;-^&Lg?>~AxG<g3&>o#>=Xj~gHp>MghymNhEl?#?G@ba31%{j77@}I&R0Li
a!P0=O3;2>v(vzM!o7pZuwW&Rn;fRLKe}7AJe-@HC&x`r$aa$xvfbo_Y&SVij+>m2?ItH=yU7XJZgN7lo17yrH#s5OO-{&mlM}Mt
<b*tKavmHvIU(CkPRQdXCt$nDd2-z3glsoCA=^z($aa$xvfbo7Ic{=7wws)g?ItH=yUBTS+~kBjZgK*)o1BpCCg;iE8kIXON~jQR
$GSo)W57Q?HI<GqNPT?jLGS-;aW0N<e>N^5Q%`u_+rKWUmha)~lEJ-v)0(+Su|2L7rUF`rxrL8Qip7M_s)UX<sI;VHm}A3`>SRV2
EYD0?z!S6_bUCf)pCWy%AEeXou7<7z^DY-TdJS_kFgJj{PhyyJuTh_k?m1L3*V^G}b)qpNgxelepKnSMk1R+0AeFv0rUm2)+SI5P
n(qlyhPCnW1dQ{hQnl6&<Dhv$p<j-H!rb=OH!YM_;Z~OrZUR#1MQij)3?St@F@TUKF@S)b7{HUA7(l>I3?O7D1`x6n0|?oP0X#X0
0fg+t077<R03kaufF~z0fRLRSK*&xEAY>;75V8{kIPyviAY>;75V8{k2-%4NJUNL0gzUrsLUv*RA-}``Qoa)dc(M}%2-t}MgzUrs
LUv*RAv-aECnqt0kk+w0E7sZi-xBv-i2-;xlYT><BaITpYpw2xiNOsU@@~QdCmviDC78&$#od(P8JHusE5Sqe+-(4L1XCD~&885W
kztAJ`}D$tJnnf3;W@W?ZVMT<%Tcu6hKYA9bJ7v2cNCKw@WfoQ>d^NYrr+^(iRpLLkIyqrz$1Koo=L+b){oCK>G%m-PhW@99!w-C
uhV#oxpXEx!2*h_?xBQfzQ#-n7_`2k%{@VzqPVnP6KNdN|5OPV{d81R!fCu^{W?5SGW{Zb9ZdeSu?Gv`d=xDt+k>6B*^?7;AY_Le
2-zVALY|NV0Z+(*2Pfn}$PPIWvO^ApJRt`HcF2K}C*(lL4ml9ALk@&IAqN6>$bpa@a^T4cIS{f#4utHG10g%)K*<wwAY_Le2zf#d
1niIlAv@$i$PPIW@`M~X@CrE)vO^Ap?2rQ`Pso9g9daOKha7lvvTeZD_@lu&OZS;G9C>BV@Z@C9aO9Oa!;_Oa!;_Oa!;>d-hA%&v
GaNaYGdwt%Gdww&Gdww&GaPwk&hX@9&hX@9&hX@9&hX@9&T!<FIm45aIm45aIm45aIm45aIpZep%o(1X%o(1X%o(1X%o&cnGG};l
GG};lGG}<QGiP{kGG{olGiUhnlR3kaojJn+o|dMZKi(28X8gAQX0=3%a|Q6eLSlsMkQmHw+*hNb!5tDKfal4HLx%^nrcJ@r0}QFb
bhSO090crDZh*$ZjjFC7V+oWvdwYPjVYY>l2ZM>4g8mei9Xz=G0Eq(H98W#q+R&_c4;W%;v!Dl9l?^-0aDXeQrFG~5)@04Z{5`0h
`4#jYOg!G=N0rnNminzPXNJex^>b8u;96P<4=BGF!^agS;61dF(Cvx)0tzx4Z2ABU42s&SXp{`wOY~s!kRmAPRG=`86c3oRyCtpL
4vW<i)e2x9)irkBU@-A$YagJYH>aqdX$OE|j^}5_7<T8(5YTDHGmg)L*%%2R<<uaX^tlp{r|G9C;CY?}*?Is&n9fTA=mgFvXJ1Ss
6zdlSg`)65Ujki*DSP!TIK0I+^qJNo@#CkM^&m1QjsVzl7+|J?K2xB|tp}9dsiqv^0ac;&z0qTqezt(tm=NgWia{Cos#l=LG!tJJ
K<htGeOL@q(U#f*It~1u70`_R`hMs#wk4^c*!GcrrcRwa6A<uVFa$Dar8Ay`$=MYoCI~7YS1=P3Q%gJWid*zx$1TDjHzl!_@6bUH
7{Sf}AA<R3+rk!@V&QNxuNS<)&JKfz&OBYrD=_n9hY|2(hY|2(hY|2(hY|2(hf(m$4kO^n4kO^n4kO^n4kO^n4&%Yj4kO^n4kO^n
4kO^n4kO^n4x`|g9Y(;D9Y(;D9Y(;D9Y(+}JB*b7vcvfDogGHNlO0CDlO0CDlO0CEFFTBYCp(OQl^sTkpX@LKp6oCJp6oCJe%WDM
`H3&}fWbfsi*ADUM<>Eo?@&$;o^&r*8_+R`!=uFxa^XrxP60b+lHz)FL+o|MOwuo$0d5MgI;<Al?ZM=hhK+4EuwAt_^@_?aP_(!)
y-fW0A?{4Xs#nm1n4SU(64QY-{VB%fF}aI^p7^}_uvFo!_L1&#9;efgRX}Opne`U13Jc{y6%1<UwJHE>L2k?F%}3%1FoV}U;E7Zo
`d#^r=*ueQW6qSjUNE`05{f?U%v6g{`m|UEGiFJ@#-!Y2&-yiB4)P@5mk-7=Ca%E+6h?{kp`e++Y*oN;yIS-L?%Yt`SOG@u5VQxJ
cv}y4ye&ZI)_tw{ik|i5JK>RlC*hHRC*hHRmGH<HKM9Yd{7HBu;7NES;7NES;7NGo!A^K2;7NES;7NES;7NGo!A^K2;7NES;7NES
;7NES;7NGo!A^K2;7NES;7NES;Fs`7%2&c8S9}s433w7733w7733w77d9V{633w7733w7733w7733w77d9VYuc{)j7qaNoSs4c);
*=$AV0Fy-b_5m1dU<za&OuAE25YPb_t1EUu0BW!=W55B%qb6I)IbborHaj>lXCJ0<=0K%6JiY+89JwVUpmEo$=u=hp=G^q=bWf`@
=;K;oP0<>`a4~7NDd?zM`UwbN9C{sk1!ZcB$pU(i@nLh<?}T~ZG%6H~l$Q{T1E}*zcWwoVd18XzV-(xO(N8{@Eu}@R5(}0#;X?-|
ThCeoIe^wP^@nI?G4r|t42O7)k1H^dQtbH#ugH8~z9aJi3N7}rLR)y8(&I8#Z?J>Jc}_>a>#zbRcI35`KM7d`JQ-O$*eO{AJULke
JV{vuJXu*h*lAe=Jb76JJc(HZJegSpJgHec*tuB*Jjq!EJlR<UJn30Hc=EGI`IDeUz>}dxz>}gyz>}lJgPo*Bz>}p#z>}s$z>}v%
z>}!OgPo~Gz>}&)z>}**z>}=SgPpBKz>}^;z%LZvm7f520lxru25fWo9xEjBgpv#B^gTDD>H=7T!vxH>MsNVbB>s#7@cAY^aumR}
FLdPcfa#BWOGUxpZm_NWZop5GO_9-q!SIKwKV^sc-E0L1MyB__K5nHC->7;IMqcwoPymBi;!OIu<{2=f-h;#H&oXtuq}8%s!39IE
AGJFyeRtQ|o%B9lyM_)h@kJ@}f|cnJmlUT5wD<HiYGhnP4n@ICoHV2y^DaFEyMk$fUh)>SP^gVF6wpd)ANMF2b7>bVm{<+8sP}l{
q<#60ZuVfOUlH)6U-4k4UlH)6Uvc21UlH)6U-4k4UlH)6U-95czar&N`V|j$`V|3B`V|j$`V|4c^eeu6r(Y59q+ju1r(Y59q+ju1
r(Y59q+ju1r(Y59q+ju1r(Y59q+fC1q+b#6q+ju1r(Y59q+ju1r(Y59q+jviNxvfHPx=)PcBr%iCsf+aS|^OzgAy{gCbNPBo1>_8
ff1T11lz|?!DP**aq9u2*<w?`Q=O933Z!farFo_T=19yVDVWS`s28vU{6+-_GS4=<zF)Hp+Wq4S>fU|W3Y<@<^3oM#dPJ*D&P)|N
#n2k*Ohd3{tsBrc@7E3;FnLk6YzFf})EPg1iazP4nC=0rvmT>@nG&@o^gYm`DcSe|8ug#m*c%Mwji#u3gBfC*scJDso)TJDfF@Nx
Zapn3xOaIA3ODdbxhQx7;RQUA@E+_)c()2WaqR*aU9%<v2PkD!Y`5J3OmhqaS74H~YqfO&S{M1(&u)--{uZVJ2IxoI4|AYWlIZJ-
#vtI;ZEirTzi4^Guh9KTL8Q>u)H<a5_zXo~qnYzt))%)>j^B`UgF!Evr0>@l1fH^fj=sW~^yXNIB<e;fpmAEOJ{9b4h9rFa6i+zT
cC-WdwxLF?D<0p}uQ#_-=={-o2KSzl)(DkfgQ+Qd&?~o0KYocRj(X86CR^v4mmM(Iji67<L^&n-*KqZqnhaz73kg_YE1KY1%1e_W
u=lP>(xGG`Ys}6o2rHSu1~3(&i}IW)PW{1(IV@XBEkR73$ZXAAZaBnTX^kf`Ly)CKqN{*j#i?{M0$8qM%qg8C<r<9W>`^f(;p&jh
w+Sgc!OXMCD{<U|nPxk0jxc!_{*M-pBV1R-k)uBJV0>1ifQ%=TPV(qLLa2&K<usb3j?iHdZFtK2q|`AGm|nXBrVP~W)X0%C*Eg3J
O;mluH%Rh2i3&Xo&e30^pXKBRg%BF6!F;K1z#P?#A*@oLSfXQ5h$@xaaKo7j$=W=!2`y1PQV6AUxq_GaWIQ{5Z0aQ^idD#tViod4
u?pBxtU`7at0yOlRmc;?Dqu&k3fWPtj+`h~0XvFS$c|zavZGjq>?l@GP86$<9mOhSN3jaoQLI9C6sspEidD#tVimHZScU8;R!>e8
tB@VVDr85o3fWPtLUt6ZCnt(k$c|zavZGjq>?l@GP86#rudF9GG4(s1A@Z7Ntt?Y7EKs|=2ddaNAy{WKxGw57TrE*wRY{|E+@QpY
kjY?)n3cdd;5FPgaD<Km%;TxgHYn4;un{3JD+1Hw>8~-OtWpiglSb+IV(L&ru+qs4a1_GKeA#j(3TZq?9oFY=lF%8V34;n@08TV_
IY+1sYl0n0D5Nnh>6jz*4TSZQ^r?%*K_#u7R!zXccK$r!h+NGX(~)NVK7QP%StOLLT^)hJFnKJlb<pXsTf;|P)1iXi5z^jxctR5?
XdO`TH<`|#BNTe4oJpHXTH+DrkUF4{H%!%$KgdZ+;>auYh$lP(EM@}5LSNqa12Ep1J2FQlT%(|g6d{e$hD?I1q;b0=q$#A+ZX506
8jSE%uCZa~Ce#UK_S2?>N2d8#Z5M$NO?8x@zlPVOyObG~7a5i<k}_aQ7*E{S)OZtWa&+#<C_!aXx=fyWBnHQfS)&prfa&Su*G$5@
g_@Mm-=UVS*A#l+b3v@6Gsw`keI3CtWhvYB8YZuzN59nQXiS2hdYei*Hygj60IO1_w9NVh%x~W<v6KUp1E)v)2ceC+cF`PpoH+C&
pi8AR^vReW0n3<Ph7x88Vd@<rba1NKT$Vf;3@ZrwXzyG*7}1#lFsHT%Mk9QpF2FQK>s;geO(y0fjv+!AcZgAZb@`jjj_G$yy$1iB
5^%Qaab#Mi!qq@8!aa^!+R&%w+G;NE7f(3m*4p)bhWWwgqW2lh$HrKHA&jX;xB939%b<`(adi;?@MNffUu(YsrLTUU?E)0dZzVPb
lqnc%)V~0R6rQN-%@d<wTGF4QtP<vTy#j5IW4k^s4e|aPqi?{(<~`^YXvwMM+7)nTG<@6xh6kEN(<;F`P(x2|PJzqWgI<BpS8~^T
(~qvttoPn=J|65ipP1;a%)lEL=i|YS^YP$`^Ks=T&c}lt=i|YS^YLKE`8e>z`S{`;=i|YS^YLKE`FOD7d>lA&J|65i9}jk%j|V%>
$AJ^)<H0Y^#~1H79}jk%j|V%>$AJ^)<H3&e@nFaKc(CJqJlJtQ4xBh24|bf72RqKkgB|DNz=`wmV8{7*u;YAg@X9vkz{xfSi<g@#
_=g4tGh|w{gaeb?63ZfRfWaecFm#~O@4Qq678SU@#|^MLs<q2gWyU$fh!_eA6Mn20yg}muL{190+*>2q4I(3KKQ3S&w_{~rj@g#J
p$e$eX9q7H@Pybr=^RLrDS7nPDN~0oeq2y3_m#dj)4m0BX7hkY|Fh{&;pXu-&p5!U%~>mo(hIqLTtF?0kn}Z*Ii?M*5N=juDf4kf
VKn^5XDyh3n14h8l{nMK*T6C;OuYjWg5+f`JHXwAJoOITfQ)OG;0DY#8|?tcft~aYU}9opnhh5L=fRGE^I%87d9WkkJlGL%9_$D>
0Z#;+2Rj1JgB=0q!H$6QU`N0?a3bJ5*b#6Z><Bmyb_ARUI|5F?69MPJj)3!EN5FZoBj7xEBH(=a69MPSPXwF?I|9yw9RcUTj(`*J
M8J8lBj7yvMZo#u9RcUTj)3!EN5FaTM8MtUCt;!hs)v~S8TtZMj_b;E#xxeCnKP#cTtF3@-5uc8VYQ*n0gC%CbLR#FPm|11&x349
o%9}qu@^Dv<MPzgvK$KF5%D^(y1_Kpo1u?u&bZO02L~t^Q`*N*F&{y*W#|Q{3QbY(qJWWZ%T9NInda8<mIICQFJJedFi;;-yWB8N
!(2u^$lQCiN!)?Tfv@OO#ZE!E{Be)T#CSumNL&?%ITV<ybFT_myD4e;pjT?vUt*vNrTrA3axs_cL(%7#xw{lFePs*!Q1lCB1_l8;
L8k}Q{^Gh#08@_iwZP2vZ)R@&xj;}4b|9z+I}p@?6A0?TFA&rh??6xwb|9z&ClJ(w9SG{d4g~dJ2ZDO=1cJKq6A0?T4g~dJ2ZDOA
13?`)fuJ7jKu`~MAgBjVAgC|jfuIhYKu`~MAgBjB5Y&Sm2<pKT2zr;l0zp04fuJ7jKu`~MAgBW;5Y&Sm2<pKO1a)AiQT2c`AWT!M
_4#M9DZdEO!Kj`!C|rPEX(6pPasw)suVdL8G+Gd8-TVejYTSnc=GLJ{mx9Ty@1~DS??{H7Dd1-4I!U+zeZ0e3@;gA8qnzYD8231s
;7$Rvh4eMiT_Ex-wAQI$Qqe8wJ!l;EH08}_HV>1k<<)YZ6amb)-g40^N{y@(y@C#7smHE>TN*(>2ijU@#MB4CQZfxK?}2XbF)6@G
JS>~;2JAO%y$ZN=YFWWt0zq2ovtmqWz9}#(9Tu^(f0REdYCYJQXazi(XtA`(To#32R@9xTRRE)zmamNijHzAb$PFU5?~;8D2XgD{
DA<+Lu3Anz4lqt-IZoYxhu6UZAUuFkJkv+HS<LO@m#9T){;(c!_hs#d-GFY{_2U*WMi`Z-x5(V&v_L-(Fy1n>MF6Z-YHDdsSwKiB
`ctLZ-m88LQ<*lGMhED0mDf(31KG6t^d6YP=}oQW6!;rmU%XL%G7oJCJmjfss&T+JF8aq6uq{?By$6$9qeZKV(vA$;Rlo)A+B9*1
8qx8iZ|rQo4xDVe9;AZzE>$WQUzGz=QeZmia%($5L9f(X!wSN)Y87IF>)c4vD+X#RYklyXGL>a3-vAadhRG=(oLOp_V^bO%of(<X
O76{l2F5o^IhLdhsM8B@W9GTnTXZVE4Q<bv9u~2GT!Dd;nvimHDyHVF->6^>)J;6ugUswyYZZHg!Y-Dy9TdjKF}u8g#>{LV!)?LB
h+kH(pjampH42#3vc3Cq&SSyy`FX&Nu+(%ctc=ac<`?Y%R!vwOY0sz(AYpL2fSqR3gPj~xKxJcVTFyP(k7<TE-zi9_?>Bj(m38#Q
+JX6_i{5+kOeBw}VD#Sx<W=4{A%~$K1NH{93F(kd&xSPDR-XeHY?%gI0Ymma#t`~PF>`xUz&+N{ivo-xG3Y$Xte~9|2?DTsK+o4v
#8lF0(kUp^Yz;#J*XXl;fXQh~-;W0sA7cU!VyK836;L{{tNqZJWROuw0$?2R%u_!T7Dt#HJ}xLGqxo?GEy@1zF)$;hkae1ARIh5G
e}G?>RA0Umk~(k_k~%Bz<lppQ=ij`RS?}bP4xHqb*Y-y;9gAMpQT7eGC9L;*mTt#dVhK|H?}rk+)4|`_9UXZkcl6}sc68*G+R>Af
+0l_#Vn<I-UPnh>X&pT|SsfjDC3W=V<aBi8q;&M)WOQ`omC(_Xlh4tSS2{;ePBzDzyplP3uyZ*&a8fyXuroP2a1uFsu=6-NaMCz>
u(LQiaFRHBuyZ&%a8fvWuroM1a1uCru=6)Mu+umC@}0f$20RvTJk#~>$7At~?o#<sjoFNIOXJQ!Ctzow^W<cp6S6bV3E3IwgzOA-
o}3JHLUsl^Av*(|kez`}$j(6L$SVV#kez`}$j(3~WM`lg@?@a%;AEf^vNO;Lc{0!m*cs?NIT`4L><n~5b_O~jI|H4Noq^7ilYvgi
&Oj$*XP^_ZGthZ*GSCTmGSCUw8R&%U40N9CpdJr!?^sMKJWuAq>Lwn`PzFkT3?{O0;6yT@%l{=NwO~qUW<27Cam*jYbTk{y2FydI
&^6OMd21S-89cGH(2e#W78^Vh!5X?Oe|S@gN8=Sz>5hU$8Luha+AjH*;9>*@RJ!t44hi(?Ke{T+TAd%bC#Wk<GefUAj^G&8nX{9#
$Io$^hv?jWaD=l`oAmVssT7SGm=b=@$=n%C_G>pe!unWH{!zdW*6Ys!xYGnoQOIE4G47kgu=pF*8l>~G_2hWjVok?GP<-D0b7f5o
m~2r<ql#jrP8OE5X!n%bUp~8&-us=7LP9L<0@p&gAM6g3!T%}Z56+!U04200%?yn0=3;J%=1sJn=ZvE%n6TvO@Q)QW7MEz(DP3NW
Qa()oA_J7a#yFht^F+kA<XN}?`a*E|3osa8#)Gk+>m8RoH3^_~h0<y}d1yYjkC`i{&Jlw*QC_JgQ1LeA%*9l1)KHXiw5z}w4$~~d
W$=yL?UN>e+WC>M)~I&D97y({Oc)De6vmT)jxiKZ2+;mGWt23R_gCNo5X&F|kG^&34ESUoo$~X+3Y25~0E~U%HU!2!tRGMZy)8!}
X5I+-13Vr?XeJic(wD++rUrv806iGA`02`7hGj2-O}rl0f~Q9+9vs!}G73}5agO;prZCeyENu@sb67YkJ}~Q=r!5BX!B!BDfX0^g
53CW!YI78`VxA9o9z%K185TEKA+!F`O2?wp03FGhD#inj<=reA%z+qKs8SwpxnlwBcic3=wSTqG*t&BM@c=bK-zk(g`Vsz|wz!WI
>A^1L_zyc^N8MQnc3pDj+~2|Q6hFYE;0BCnJT*gJF#fgW?-1#inX-aMvl%N*z7qAJmIpye*#cQTpb`K^<M|H;IC=;0wCX<H7r@Ms
43xw&in7q$8Z*$C0<rPt9!yKljTcOVXB`y(x%~kIbn26^t};(L2ZobzYfO8vHKs9f(GQ2-u?AAY@W`wk0tS6LI;tcOX1-cc7;k3;
4=@jQ69~em=hh~k<0sopbBF0w1Pt4K#m!6O`h(krzcY5)q8Nn*P)3weHML9=1}RG>zpovk(LJ!47B!78STlEBxY>1|9DA@Ogt5~6
<B3gK)ec(*!yD&$0nb@8S~nHJYFRyViw^tpN=1J<p4L{lT%z{SIv-~KH*R5hfYpDlbc(_M`?JH>l~I6gf*wQ)rfuS4RKQ0>17H%%
xXy0r>%oIn4;U`YlX-xGY8c};iynzs54J=shF&UvEk~AV<|POFySP}pfpuSp>GUz#;W}-lm548{081#m8?R`X{wZzy2$j;gykrIR
wYAPPrum8d@+i<0taP~*Knn%^23O2XA$S;U?LG_jfWf{@AOq0;OiVGC1)4=^MFIQt6hkHK^)bv2e~E(n@+}Gq8{*G2%6`YK^yc6m
nUr_BN8w>xfCZE&32WPJw16s)lmyVqY;<=(!)N|YSYuXB<8e@*$Cq<wlE;^r$xYiUhxM#;WQMjD56%g2i-XRrSo`L63QL(+Oqc>-
gTh3HN!XGd4^pai9c*T1kHtbl0B&cSZ|Jg&a-l@vI;Nx-FqiWRm|P<gv_Hm%^_~`})dDbCZksS``_WE9v08}$9j$_TXX|M(+)=4_
8o;-vm+}u-XgP~J9i*3Jmz|u_5eZ<R+RV;eU^0vzjg|mL1P=~>N2&~qomP%PF+LYC*AdqV0P~Mde9t5C^UhKhDD)(s>)t$yF@u+&
Gw1GVn%qF55Eb4obH|W-k4t5iTN{&|o*+{SZ2lgKCutmt2)Ij+PO?Db$^-qIfC*SJoc+#osXdL}ioxDK0G9s?pq?TXu?a9W@2bV(
qH}^Zz`gDA`xuSAj~k~1OiGIOwE%sGI@?rc-?eze-_da3=5sQ@%u6%=ehOU`3%+O|bD{JrMuX;t8jE>)_Eb96Sm+&Wpjrgu?+zF!
xC?6l^IWlYCIN;S1~D4oyfu4#q<u4!wz7QiP&xd{DO=7RRs;C@CH>xRnupf|=u!650!Cd_p7<M}Lv=0BX*J^!*1g$uYU#Inussx=
0@8gZjRs(vnxn7pO?T@N>@9A<@XkV04$X}F^%$t_v!-C0v1KU0lTzda^+@NN_PaONES$xXfJf07b`xtBLql7q-e@76CY}Il9ni#U
)tvP6Y96-pNa-10Jg5cAL9iC;W};^1(eCAziU6Kd=fW!n56#i;@=tM>XMya*9&`qpV6tz`S|<8r`<<UBR%R0LDAmFyhP_qls&CFL
lrx%A-WamM!Lgy!GbB2cb>5!%MYEPOJ2Az9Teox4VZrV^hqrvKu!%gNFBbKP0Gj<Xtm7BJ*bCcv3fQW;7+!eZz|OEv=qa;8i&Ma$
wsXeE9vLl`ZE@-Fa#)G>9v)0?<M8W^P7PDqqU%h*vSG8KIe>P8*`A+ua^DEU?i$p%B@A1Z1E&L9>=%9c&x8b5L$C!s<sn=-SBU7^
oJX*PiWH$NX?X#(VhVG<JXy$jOaEXLpod_ds~K=fiM2FrS`RW48&d<ghiao^t3TmhON@!e=>bD?2Xi#^Flh8M_3H8`pu;--wgvEr
2-EsM7&@``<W#gC7c(#=r;CCSO`i||MmwIhtv<>1X`=9e0Dj9tX(J3)RN9NRuW~LD`4)HawB&y<v(fSYEcJM*3ou}sKK~AwlnUMZ
U_Jj)kPMUNDyQ*1M-zbmGO6@`Fix3YLtRzQ^)DBpSwNzYDHGMg*88Jd`R~@5v9t{F_2s=&ffvt|J7wo#K$PYAka;GHv0nfyj1oVn
M-15Xw4ayKt}oxN5?HJKF=KLHMu4rcxvmp{*FocAIqY>#*8P_3b>-XTqF3|k8F6(;F3H(&q#TAc`VdwYXpt~(=Nzj)a;e@K6{TQp
cH<rDq(e0I@_#M~j2H|_0Tw2Oo_bhP;<IpFS$}>6i4JH(0P`tKZm6K|^PnEnSz3VlS=><ZfIjjZzW%{7`;U8ceHlyKn+_&m;=ywS
56c7wF%M)P`CU^Z^X1GILD3hKciZvBXtK0)!>ml-s=#(-@hJwkL=w-*my|9(UT65E2Q!bvO$vZ&M=ouq+bh6<;}wAFrcoKz<jFk5
c$yM@c}nz&!40OFUsw;U-(k~>JPY<9(~3al0@ObWK+V<T84E>WM=57E<xJ(XJ|{ykxOg|fbRuZUNdWz;Ise0$`(rFXTb+v=3b1T(
3lA9mO<yOhkTAe7CS|Fb1`6+`BIVmdVnm*R2A&Atdb}Q(m@|F-upXg)CHMB0GAvswC1V9}zmRw6ricu?Y86v~oU2O@s4!`=M*?DD
bi)TobkeIIAk)*MMg>@BO&$vg;L3$+wF;=*7d`-2BB&MxbOY*I%&pt@b%)6`?NzUsCj0OO=nudZsenXtA$(kcio)uwDJWE=Oz8tm
3Q>JrK@F_-@tHVz@yJdA%r`31D4-N@NFVp0ydJj<9hls^WxXh%v=3J`0(huNi%5Xw?MVFtz>1<0umD)41Ai&tY*VyJ)3q~mDXRdT
wQ^h11M1#VA5Op)@Wm5Y5NGWDCxc3%9eyYWwy5d#Q|?(l9FfAmAZiK|f#yeuQAAB0dW)Jm^cFRB=q+mM&|B2hp|_~1LvK-2hu)&5
4!uQ9Z}bv1b>Jmx>c~sf)RC8{sUt5@Q%7E+rjEQsO&xiOnmY0lHNDAO)YOresHr1I)YO5OsHr0_QBy}=qNa|#L`@xeiJCfcL``q-
7BzL`C2H!(OVrenm#C>DFHuuRj;N^vFHuuZj;N_8Th!EpBWmi&5jAz>C2H!)7B%(Yh?;tGL``q<5;gVUh?;tGL`^+8qNbi4QBy}=
qNbi4QBzNjsHrDM)YOwBYU;>K)YOwBYU;@mHTC3(nmY0lHTC3(ntF0XO+7iHrk)&8Q%7E+rk)&8Q%{blsV7I&)RC8{sV6O2M31&N
2BY+3H8B4uSKj+7=lGe*y8lh6q8MXRFtA`4ZS~!Y@aPrGu&E$3#bQ}K^d{9lTFOeWWI$`1AJ;I<KeVLJ%y3?|TzyYQkEb-^$2Ckf
lfGVu`h6){t|v!mIB~AhYZ#b<b<66#H{rHBzO_CZrD*9X`*F?WvCFR&zDYGTrr1hWf{Be@_#f9$7buvzlPBzK7!l;zn3<sBOH{qa
BKt$puZ>p6d@Z3=B@D>YnubZxYhm&iA@t%L77gZs#p_zyW>0G36gsp5OgR<{(GS8kBE#N<Fv@VEeQ4FZ)PNm%sR4U()PNm%sR4U(
)PNm%sR29kQUmtnr~y0jQUmtnr~%*Ptp@DLQ3H15r3UQDQ3H15r3UQDQ3H15r3UQDQ3H15r3UQDQ3H15r3UQDQ3H15r3UQDQ3H15
r3UQDQ3H15r3UQCOAXkQqXvAFw;He~M-AAKmm07qM-AAKmm07m>?X5(4A#94+EX8`mx35n+tPuGiWm$k%^!q2T%p&GU+dYNH>7-8
$`oy(o%?kBq6#tvV=T_r6Lc(YIqN6Du!aRnX?hzh$}zI^p;a?d<-&P>TvI5R__Km<LMQBC5?7u~CgUnPP<5^z$4Z0k36Di=`$I^r
)L!_gP=2$7m;LxPI<9gV?g{mfX*B7OOp%O%K~x(X6XrCA^;9LyW=G`<A#~}bByv`gCU?u!YN0wU6&&lwHQfY!KLDfS^4IIwN>$q$
j{+Oh%IPE9iRy19bOGi^ULhHtRN6*73<haD?qlGJR|58AD*-$3QUdnmC;>b2QUdnmC;>b2QUdnmC;>b2QUZ45r3CEBQ37`4r3CEB
Q37`4r3CEBQ38IGO9|M6tpx1AQ3Cd0D*-!jlz=_hO27^rC14M>60ieD3D|?J1nj_30`_1l0XuM%fIZkszz!TGU=JQ8U{`*WfIZks
z&D_a6cse2)~P;=p?TfA@p!6?<%@25MeAX&@?p9t$(1KAD{_$EVHB%L;z~Kwan<#1S9!0L1FceSarHC$a-KZ)DnC!%UQFupnDiaW
YeVoZ=RuiC$=&62&S3sEDNi+j)IzdIi&mr@YjvtJN;zsXFH`d>=Yd0y`uI6p@-g}SY=VeIe}}?~IY{+n>i+6uQdcU^qUGFOP5N<p
<o5Mi7)EQZQ*K)shhP$huAFDmUGK|*GIhN#-2-c#@>QtsH}a51#RXC{nFCkOJ;>Ij+L%kVMS1)q=zEtRJzrP8<$PWFR`Ye`Tg=y$
Z!O=e{3Ye<%D0lQE8jxCu6*nG-sM}y*A+i1zOHzS_`33~;p@t`gzsIx6?|Rs7VvfDTff(pZ~0zVzSVp0@+02s%C~l}D}SVWUGY}#
y~~equPfiWy{>%A_PX+|+Uv@<XzyMAX!g3&E!peJw_>j=--5kY`AdD*m2dG~SH87(UHO*Yb>&-m*OhPKU0?p_?z-|VyX(rg>aHu_
qPwnqYwq6VM{?JdZ^d0#z6Ez(`PSQY<y&somp^K|u6&E_y7H~H>&my(t}B0(c3tr!w0jpHon2SHWp-WpR@rssTV&UlKN`EPd`s-Q
@}I)4E8POSu6*n3y7Dcr>&hQ>-MhF{TY1^TPb_&*w=0}%RH|jJQTzgvo>6U0(l=NcUWW&;*|>_)d%!lxIjp_S8!!T}^wr>QfT5o@
u>f-jh|9*j0hiHf)yD<09U)JBT;@t(*rfnivCKvE0qQ7u9dzEHVu{qg-h+`3VXgXaK!Y#OkH>9|`3kx|?oWdxD`@DpV<;HZ)?GWt
4lrEI6dfIy^vY>jp9%{^o>TbphIJENmXZRz2fc*_;4SEPH5E`KG;{@6jnfZU%iExHygpQ>U%0mDmRFu={Ux5lg%P#<iKO#jN74zf
G{fx!@QgYQeW)eGqMx-f+G>ocPsNxx`dTWW!(Gu^41S5G4V{_X+0C@dvDoJ3idHR!6Mp*#cRA&qf9uf;%)r!GSzizJ!4Xe?YGM)%
>p0E<bk~wU8pt%+@G2Fuba8$o{|z!-%hSgdwNskm<BC2yjRXOab=yAf5h>NO4wM|=j8x;tPca5?XrJkvrGh2lb|6{!NXZJ)V5+wd
Kocd555VYZeI}Sip{$+b8_<J-9t;Yyt#{-K^IM!nN4A%OE^HNgik4EHg02Hp6r%r`01P^ebf^N%J9hQ`8w`3Orm8o$Aiz~67ocla
<{qa2?r(-%<>qufW45&-AoHkp8NxSU<o7Z#?{XNDZRK-wfL`<664yDvFvz8N@4#e5t?kekU>FFsU$Ye3nPzK40E7Cu=n#;(uUtYA
P&(rfy573dc`)h)jS0zX(0dP_=&qgH8_>H2e^n16w;35gFMuK2rmo=uzQceCIR#+63*EGP9Vi^U!_b>o?&z-#@EdTki09RtcRUgL
zutU@J~^=CjHLVtG`hOqJ9tOHU{<9u1YmrgF?y@U!hPs7k@Oz1SompHz(Klw{1VpS7K-Bm1xm4YoC>mOI(}Ti`EvQbIDmJfZiRpx
0*s)d<utU!%(ECIMnFfcLbNH|V|?5KzmsRz3c<VO`P)6YLFV$ceOytw1yuE^(9O7at?yB0qm!3DRgHrZ5?WQ2eqSG7gE849>w9yj
d#0clP+90VSU3Q4ZuI$aMWMMmKCb9gJ(_xRiaw=}uVnf#A%6hAM=pBr9mVCr6ME&!(Z*?wr>P*Vm~;h|J*j+vo_IL<0jOLw^dl8+
XyuQt!M4doURF@4-`PI^16xOxx}~L@!$&JDiBSyo<8it9jK|fwqRJDx)Cb_P>(G&kD|SrpxhTMt)n@#-f{}2wegFnqByX@<02>y*
K|76ElJ&P;a085<Ouwq2F_S>~xPo@d$8b^bJM^5=r>e9{qy7@({966`CB{n4kA}#zQPVB(fX=OXc||)wkJR2j05#6r$9LLscpmI<
I|09VyZ5feJJiaTKap0~xzQyb>HrTeV)PCG@9-NBp75K?k1*M3asMrvZh#Jh#=ac2EU(8{5z<f4j1)gXGal@q839kwjDRO-M!*v^
Bj5>|5%2`fDEI}<2zY{K1gxMLDSm=x1Ux}A9_*kQ0Z-73fG221z!Nkh;0c;h@C%v|@C3~Wc!FjGJV7%8o}d{4Ptc45Cul~%6Eq{>
37Qe`1kEV;1<eR}f@TCfK{EoLpcw&A(2NIkvQF6surerE8<u(imq6*~Z+C;E-iuyHBXv>?Bj0~YY)ni4<zJBLea8Xcu`!OkLSr0x
MaDSt3XE~&6&K^kD=fy5S5%B6ub>!5UNJE@IUzBw{6xe!Z~|f+IPowJoNyQiPBe@ICm6<o6AR<O35B`AD-y<m6A0tLj)QUKCk)1c
69wbI34(Fp#K1UkLSP)&5ioc8D*(oU6aV7C34d|mM87z2f?piiu`hSIr9UckMfc!He_mnqFXw$J-_H9&9_M`l+j-xU?Yu8wJMRnG
&ig{P^S+Snyzj|z-WRf+_l0cdeIeU<-;?9KFJwFK3)#;5Lbmh1knOzh$jf<O$adZrvYq#ZZ0CJXj`O~d?Yu8!JMRnmIqysPcHZ}7
JMRnF&ig{P^S+Snyf0)s?|X8b_Z_i32^6hS!mUS+m+=;-pxZcJHILDn64XG!R6dkUYNn5>*D#6*^SzcAy64-t?}_=D(}EJhV^50L
34v7*uq60+GHR>M98Au`5wuJUYG1#`R3=P3D8wA>TIVG0N#<l-!Uw4wj7rjHV-yuN7OId=RXC=GQ9>6UN^U7(J1~!BA-z$%x9fc{
p-_44qpn9{o--2)@uW}$j!I2JD5e$42Vj6er89yjR0!_e8C60-3>pne7+TWkk|1O-<yV-}3^97qaex^Zg-}M`(gg{@OAbrkBxEoN
PLPM@3Y7cgQOR-k_vASHdxB1i(I{r86BA6kp(U)PqmnJs{8ogy#FHH`y=%VcEeT_ushGQ&yubq*p3L)dYr;fR)??0&5Af(3Uz#v)
;b8%f7wB6R<}D-a%9+lDH@Q_|-kQK3L?-_jUM?msC8&`?R4`!|+AUt9FmGQZ0d}OGom$Kh-}S{70hBnEyd`1YQn~`Ts4X0L-;yx&
V;F5xJ6k}d*<^YuFHxAd)N>g1;L4BA?WGB0NA0oO$*Tujwe}K)c}vX-c%)`8QJD8ZqX4FlVt$vmD$HBc)t5h#u9qszTW(drb1-?y
!o=0Z5?96^U|HKNEaQ@ec`KEAu(e7rU6{9AsDR1bPSmovm0`AIr<6aEolY3$$YXl2<uRQw%n`d3Kv!;4ZSmzy;W<8jsWI%=)G{3C
%m^Ka0tRW!@o|q?IZo(3DkDL7wkv=xfB4D@(EAd1{RGgB47R5N`l5~UaRojBtb8r6Oyi=(oY#B$xB*6pFviETQYh@JKA0^mhmW74
D=Dh>15hLmy<Y*UseU{ylfap~ngX6UeY|$V!eZp`ac>SY!Srn$;Py)Yct4C}OeFR3Q-izCO&daETo!e<Jm?&1KRzCPahX?50s3VA
dZ?{->A_aD^k5(DI=z@92`S)_gmii_Ow7TqA>~^F5w;xX1D=uGqI(`}(LFR$X0f4T^1Y`oU}^bP1%*NXlz8%hu3^knD}bBjG{-&Q
7{cu!1sMYgCQ=2JJ)B?G1I7~1s82N+96;?@2e6186!|U+iiPSX1&xlA`sSFbxos8o9z631u+kMU8W~?jK`}AXsepO^7=|ifE-!Wg
{NgicCBkf>_f-D?wb!My<N>Boiq{IrOanptNC28o>sq;3FV(<wqXOuBI_t+TQK`6Td12$>0!ILSWn=#U99U`A2;j~$w-*IG(uocn
-9Z75?%<$|aI#qFTbWM)R!NqDNdVIw(l^ZmJ`r6R6i^O!j-kMuMtf5*7`arXoRO$DD)@40wbEHn0KJsb*Dv9zroIDxBlVSM3_Otf
0NLVd^mpi5#5^<#I``?aeh4OMx3gmhIyGYHTBx8<e7a->oWdExB!B`y^Wz?-e^d1fb!LH^QH$x8%_XdW&g=^9;||Q(W%6+jBxcU}
dZxrglB4TAnDC?1XH38dC45x~-K!J#j0JFmJ%3#AC^ver6&eN5=hjpY9bg8Z`t>myU%e-3nii(f7$72mG4E!hJAiM*9{B+*qFIXZ
Em}7LMGv?U7WDPT3TD#|Mpv2m^;3iM2o@(r!Q}pnv?-VdHXG{&{CcL`Ab=}N>dSjj0`q%?u7Jl_X8k#Uk&E#(T2AR}dX0F%q*qM8
qk!8*O+V6LuxkAnH?ibnwwRBfVwy?%s7pERmJsw7lX6`j!ysj>xGgAvG1&ZkAAkqWW?4Hx*?+nWD45I-ukUA>&q~qvIESv+Y~`j@
Ia?k5UpiZTZxIArtupC`$>Ms{c?30Vr~kc8z=O)1SIsHGcuBpL57L?VA#ok=3FFa=ZGJjJ2MiiZMF|!RJXh*U>=2IP`9cPTW#~-o
32uWq%k-W-!GglhK7Dy*sNnb_Tv}w?l=FnUi<OPXlWftE6jT$!%zf1VRziURMgk}q__<O(-m?VDPBruzv_*?RSHLqo9#bk|>KcpW
6Jj|u+sChQJb@wqQ8|^O6fJ#JXk`jmdIu_DHkH79w?Zat6Nb_X!T2|7!6Pau6pXM<Q%@L(Q9f##yRUR>)!Q(Jfje3sgxgfbPRAWV
17P}tk6y*3s5JGpsx4z+irR8gs61Xxa+?%Gj7(pmpz?(3qqTD{l)>~fD#4n9gO&bT{t3i%CG@l~JtR-)p~ZD}R#NF2s+E?w%(LWZ
N*E$e2P7fPnU0|&={20x=#{0{(7TG+9rd9*MoGpl=(C}#p;u4syi80>{U9mlAv(s-pjS}Sa0WYLzX{XDR%RTUO7JnOWjyzUEr0?w
RY@x)4m-MWgwYe+{nKAdoY|R$R|p3-uCer~GZ#$Mi5F5R=8&p3!)(5egHi3C;9pZIvd9zIo;+281Vko?YPR|R-qL>iKlt+F|KQ2?
fAHY=KR9yyA3Qkz51t(V2TzXwgD1!T!I78$gD1!T!IR_v;K}iSaOCCx;K}iS@Z|VEcyjz7JURXkH+lO%cyjz7JURXko*e%NM_&F9
o*e%NPmceCCy)PwFF*bdjvW67503wXC&&N6ljHy3$?<=1<mLb12p0uhVk_V|UReF}oD<n8I#su-eSjNS8o}B03M!monOg-|D(5+*
d{X11Wna#$R+ed7KxA-x9`Z{gB^$Mx0A|cCHZ|PkmU+kWh<ISGj#00urU*ET0IUs}x<h}8`QUrd3n))Pp9cY^1vsMo64S3@7VGlf
^hsn|I=RQ>_QlGq;y`B7u{o-O$uw`;5X@y^&Z3}p2KQ?@7bbHV5jW_TD<$Z?2i1{7&?_e6pX7UY2H!LCI0@jv$6Sk#8(>NaA(pHF
JtmGB1?17GNY(`Gbk+{MoF3jssJGL@O)wwQDR{71dGaW@U8k#8%4$zc_OCJCTu7q#EHws%Q01gBBb^ZLwWgK!!;vuxNA)U%E(z!m
Lw}8%$ylufeYRQ|IL2YXgHAC`8-qQWCe%0e8dzyOLH~H@X70!oP!Yo1k(T&R2)Ar_jv<7*QK6ZCvnPpKbu`F5D0Ez<yp51fPY&}u
@nk0Ri_x0qM%JX7w31BIwtRd8)F_V<n?4&44Jf9l*GvmpEJ?4KOz6OwRS6$$w2wFCejpX&^z$(BI<FC85lWO5ElMchLg7~>m2!>R
KrI{V;O4lHBXa0T<`Eaq_Aajl0-gXBYP<;H83~?XD&gj1nD%uXLFd3U;<M>c{*d9Vcmn-3TNn4`wc!YCc+7nE4IJtG*o<)!LhB*&
B-j(4j!`C7>!4CXW^$8P2;J-_clU%aBF6IDdBUR|dUfa%FgG;Afj$T`NXL(drqB*O8MJbE4$^;v(M@{fDw7(NLNa}JEU%g;SkESA
i&H{LyKLTej!>aA*-@a7gwZX9kB?2EP19di(zwZ);>WK|?jR?wW*nhFL9=i{A@p+Z=GNy)<*MML6-=`(qrT@f_0|@<cllwG-bR^R
Dd$QO%Tw?16Y(08S>6O}XS>Vg#{>~O-S(yen7y<WZkHd*%fU9XJU_1ZQJuTI7v8dS0v_Et0gv#UfJb>wz#~29z|o!)@QBX|c+}?v
Jo0lMJo<A|{u7{+@<)MAz#~B?;L)J-;1Qvd@<)YEz#~H^;L)KI@Cea)u$AZpJW_N5ep+-={)o|eu+``UJaTjb9z8k%k070ZN0H8h
pCp|WKbmv`9#J|0k1Cx9+jmsJ&v*24>p^*6PF6`lVJ6`EaRsdKbt>oq5C2+|a)y6%@>h^2J^l3-qoIkErng{RK=66WA`{I}M7QfL
sPBMjTpx<N(Q$OW1#E<nichf>8FycJlAaZ$!4$VmL8TJ%m<o8j!^MvP1~TyA$Af5RV^i<J#NDk;y+>pmLk@b6XzFc2?~yEuL2H*9
d~|xyd!$w<36m5sgds=02RHh|jCv1PjWKF7ESZvPF@1o+gqPZ)>Bq~!LA?c@m70E9{^-_uQ1N9g<-q0I7A;RI^Booe)HrGMl6iZ!
y`7sKINr_IDW{2fVSuDwx(D1Lq73qVej1rZvYI=ufJ!6MW{q6`I)h|?4#Nr440BH_po>W~2N32|o(zp%f<@GRE_6q`0agoCAz(i%
^e-}@?<E?<tpREQ2;e|(FIXB!Uo<1<N$ktFCvjz<X~6nzISga|9z66=FeyyL$**R58nph)$bLMDJ$O8crTp<E_F#Jwd$2u;J=mVa
9&Ary2aYGP2iud_gY8M|!S*EfV0#h^_<0ih@}DQMFW#QS9&Ary54I<<2iud_f#XT+!S*Ef;PE8(<=c~3z~f2m!S*EfV0#jKusw-A
*q+25Y)@hjwkNRz+mqOrZ%<+mwkNTG$CLO5CwaXGPx5+<9e<T}Nh+(nTaM|X0M?)7O7nn6ZKl8_0E=C8{;q%rADy#?2ZP>(_I@`g
oZ-wN+5=N4`1q;9(LQ}VE|-|NOrMHPaJknwP%U63e*kVpj-hYPo!iNfHUWd#_=3Km`EPR>=gVpCuNLh92jMpK{diKzEn)?eiTG#^
IKX{N=Gjod<EH#kRlQmoK7A^tU<s}1i(}n7xRoRTvl;ilwGIcRdob)OXw;<*`c(ApjOF9z7M9sQ8at-s#2HONrF*BeDxMk!TLJm<
5x8szXk3HR*d0IZBhK&i#rB{Vij3hcTCq%o<;gF<o#s8*PV*jYr+E*y)4T`UY2Jb3H1EN7n)hHk&3mw&<~`U>^EY@o&3mw&<~`U>
^B!!cc?XWuya(H9-h=Hl@4<GO_h38CJ8+!lJ=jk39&D$154O|11IKCJgU4y!mv5(e54O|12anUdD?d*29&D$154O|12is}hgY7i$
0ME)O@2h}@Ix|vYbfC3{S#SB@cjj=IS`Mq4n@&@}EHnVEQC)z(sELl;0wP^41}z&0@F|8Z(p@=&xAVsx*qdUVdO@Qv;4FGYU;2=G
YwGhfTirS^x%rYf65pV6--QXKe0ijGO^-ScFx6zr^$0M*8ajq~K-E@!4ynP80W+GasRvAt)@?R(fU2!!wW%9WwKbY)e}fTtVqi0-
1JT6BtGxN3YHM7r@CKQd0yF=3Kt~u(%K|9d8d6e#v7T`i`coLzOm@eY(=&E_0IcY_-4>*c%*ZTJ+*S4<Vcm;`q=GG^<iSsZ+;u-U
M*O^h|L_0yfA~NBU;l@H`;VCZ`!2xD<do>N&h2lmk?9si$-DN;tXr*nS0RaK7HgXit7MRt=E~PtqInLuayB$;PG$N0!S+~((O9Wr
W~vIP!%OK~kiz^rGtwAf3O1e+<9VtlmZX`Au~P{K+th7ES_TM=k3}ZE%P3)=gwS6ug|%>EY#_zt;xE<H=*zv^fyU^H$XJQmD2a^v
%D=2iv_Ng8>;R?z*4S-l+0_32W$NJ%*;sXhvetiVP^WwUc=Dc5w5t?fPWQe+kC4&0IZ=4bvUb&4q+oLqfKS2=0$kDaU*YLoEGuIH
j0Db$0w!}>H;ym8Q|PevUm$$rkq?JYSKgT^&CW0ex0=uZb6o=YovB0lP&c5v9S_r|g88#bNBe{E2-C4G{cH+LaP)NL6uz|)Z<_p8
oa@^SN-S4f<2gV@(`dVov;2i&ZZs>hoQtUx6|e))Q5j$`P6pHMQhw&iSnM=J9H84p=Pohq7l!+wYV+FO;XXdSw*_!coLD1ZF2x+e
U4iu5Fqw8A0sI(r^!#T=b4JSe1iwWdmExzAoBhZ07JOX#ThdN^v}YNJ6$Nn3TeyIpahg1p#W3&(nIELz#l@WIDW`fBGioXoO1xsk
rF$4->oL}Gs4A9N_69QQ{g?m0hrO64(<9`vf*t6J6;m?#<s0-$k2@1gr(6dUXe?Eb*Ldg&`tUSgF_2-Yu*OmasZ4HXSs{HnhB$K`
`UgMA<veq!EPWt!oX#Y^LZ}y=g9*x(#$gOUn16yPG;i4GJfU|n&kONnm2MY}yQ3@9C*6+u`GruY!+sB>a3qT}S2rv>f>|5m1rPIu
FsXp;=z<Iz<>K$Cmhy90?NZ~>6Z$OJfiNCrjf^d=p&ZK|%4;Sidyq#paqWa<bYA%i8=ax3uj~Ld4zr1ec8+}9hAj8s@4+7YW3SBa
0`q=}rUdFdTDlVtnmIq>I}eL4;aUI6&c}#}K@D{W_B?_fMZhfz1Jp!LrmpD#H7f?!ANVJ09IWY=QVu_6YN{SQGY=M890;+#p1<s9
q1$Gj0D9O_bapnnm!aOvI>-%-5KJF{8;0DwO(CptFg*v9Hn0r=g`J4<Qz;ZCSzx5%I$o=l0iIm|X9YVP#Xvy?YWzbty$QgjoCf~E
iW`I6d}`gIR6Ccu9u$mtd}M%5fX2Cgsx#vw41NK_q)sOuH`xL1>I#&M;np1H9|4isR`8AhmA(z}mqVxHXSp$O7ju`ga}kA`nAw;|
zh+`zzGq^Xw*+{=a?ivbFu=h=OC6vlG2NyJ29w8dcXB0|nW#AK(0V{2P5PMplk6B|JfC7u>b{&2q+GB7G=N!BPrvgY%&Zy1g$ILg
N^d1hXIy+T>&wb3f}Uh@KOWG#3Tsh<%9MsoVs%**zWlK$OvacecKLV0#NA|S@(XC$1l|5Ymts84|Btq}QQ4kHwlh!VJ%POVPnLB8
a}<G1nAw5A%w|X?ki$=1<=c|AmYbwEOm{<npRUKZ|759Ds#+Cx#|@&}#HSbEy@HE6Iok=StX*QE_bcsz>L{@;1|D-}i(!gbyZyR1
v8Wk=>W#F=2OrD2c;Yce#aqN(n(Z+iv%j@FIEnOG_#p(P&u262q|)sbroObNqI<lFKU<7Y2W1?WI-5}nx*4?*+Imr6^OoCTgXh3u
WuRpt)cC0wp_oJKJ*G8c^ANgsfI>PELGewJ`WNr=yz70WvPTT_3eHT_jFm*#?Ibc1C^*}23a%`17lT?%(CE4{0NwRID9jLFzJoB}
78a*_3{gZb++y7*pS6_cm3D@Ew2%M9TO?r{#gMxY2-<Vhvr~ZLXQtl8eF2bXo()a|kHHxapH%g;mG&zUvfd>a6jaK4#+(@7B-DaE
qPs*0G5hFm3y7JLSmrapzWgQP|CVJT3J|B5HirSpiZq%Jf<Mk*JH;?+wbn3Q=)Tc@u_}r|xy}Z&f^IO!@QC<RT-o;9IJ>eAfrE?i
`#5zBLd;kDZLFi|PpH7*052}-q0tR860jWi{t+tE#M?T^nqx7o?J)`wShd~HE=JfeO7I&Rh(}#XwvGvdv6w`wdpn5DcOtV4VCIob
x}$_f*!%5<=qm+n?<<Aq=C}Ze$olQC5FFKZ2k0BdaQ-KLF{9gJy1aK8P|-%j*}%1?&n>{owQuGAC6v~(o`<$K%7Moe91}DNknyYM
Z<B!s8}q*b#M#11jSquijKt7i852B>+?{~vD+jk2;L3ro-YWS!(Yu8(8U<xR#fuK!uuut+Df5y_L0?ksVMC?L@&g*dJv>?g72!gJ
IAT@C(wu;ac^PJ)Qa3y1qhrB94NLp{72BY2TYU1;euQDi#z3?;(%PQ>f3S_tc<i9<=)#|W;?d;?8e{0aPZRUw#jdV`9RWlXLc=U0
lbrAW23J->-VIPdqLRgUY>Y9KSS~+hrF2?W12Ljy@vQ(SArkSA*RPDiSuz7$0kMw@-p?aOA`&dxou(fT=b*s!;UMmU@Ztam(jT#u
+~(D<fU*9KTLq9d`)tRQg$k1jV%|7Xur8iKstR8BR~9A)0k2^lD2UH;AyqU0_G$d!EjE=|TZl6_K*tdYlA~l;;PVj_WKY?rHBc7n
XGRA-O36UNdJkbSqvJcGg9<peOhk=G5(83vis+}@py7C29mF(Fv9~z+NnqcJ=l|YiShIY^=75AQ5{Tm30PTFXA9ji$guQDZ=AK-P
#Z_mq#Pfbp=$B`-oPiY^2KkN{cZu$KDnXrDMmE-s23VW!!~n;O&v>AE&+O-(nH4c}7^r;c4RHKL|9s!?3LTX8*a%sUw?bG!bk`g}
*-*|JjMjd#Fo?xi3<&`2z<cu}7I0`<I=HAE%I6Wb(MEy8dru_HB6k0zIi@@IILe>60P<T9P`yFSN<@JKD5(ij?svr85R2BfD!?fb
BT3knF=vJa%KEGQ)O;xT5`%&Q)N(hbllVyfG9~`{GegLci`n={;$tKRVgD)T<ciSRDPO@99zBjs+Vy88u<3#Uvl&SBjF_GRoOj8V
d)SHBc41`|1B3~&%#5!Pfe7r{dzXeXy?Fo2UeL6-Kd_8ArI$)G8KEZ|i)C-9b1<{tTQ|fo6Le<aw)5gy#4tfozF)TtOM2T<r9(h0
J5nFu3Q(zFxaT?@a1xOg?IkN4hOKs&(}>%N#Z8#(2EqnmHVIJJ^SXYwaWMu~;$9TQ5QUdMuJ%MjHJ)bsZ4ME*6p#B1yN_(ByP2xL
?4)TsMUyB~6YZFNjV}F@vmr_1bZ}-Aehh)p(+HW4cXi)%3{MO8h5<5jDVZ1`?7o&k439bu8$g?Z#$+7R;Gc4lvO&JpPo0L4d=k+G
P~Zcn3E+rjONPJQ+fO93#gu9whUmC??mVoMR&wJYLHvH$9bvyJh;<MKc=Xs92~Kt&?y)2DK(mg50_Jo!?@J5?C9B1(vk!Ly>cb72
_n&m(PM+u`<6udviMOaE#z#b&YkRw$C*SJaK0K?F+j;VZ8mVl5qmUZ|b36>xtebdAg}nTlN=R>Dk1xo6$Byo||71aMqp<C%07Gg+
iYkoyOmSN8$lB-*%(gN88Axwyj2bZylCTvM+cCQX74(g$xTo7mv#;}xlYz&(*HDROrN2I9%dZP51#M^1y;0UZI^*r5xj}TzgTh#s
0Tw|!`oJ+~u=I(ccAMQ<0*H=`g<(uK1|F|fBen<+!0j>{4k81D?Z-eJp!{X#{B7?HFO7l6OA|&HAYQ@j`k31(KGar{h+@I>7x9br
9(RW;!NB86XsPIgZp$&RwGEtjIKxngk2rIJf4e(lA*o=y^K9ZA*NF#*6}@Z}2^bqiZMpq1x<(N&tVsipH5mgnwmu$*d4M<Y4Di!W
O&d&apo3G4jsNWaQkXw1;<vT^6fFu-_iSOzq>xR)1K5KU)V~N`$bsXIrdcS<B&2VlQ#Ch0UG`0PWM=Z-LlH8@n&<~vP5inQ%3s?X
3NoRBx_!}e?nQpN6WgMLtt)l=1cZHDnA`ykTRo<hd4N#R-T&)CZB=@1y|vj{%4fNH0o?<S^wVENk(PBH2o!X`wt(T+UY83G3?a0W
Ls;7%hj6r?>9M(Yh{)f$B^C`lKGSt+xh)nW(){%*puqf@Ra%$m-6S8h>kd_>5C!Tp3c3#}!1b5dr9(bB0b|jwpfB1HRKkQi)TmbQ
7}fGi!>SQ5teWXI-rwj1<Qx6xBVQ(u){;@z%p~oDAfTCB4U<nROi}cNYDv$Ml1iZlQi3M0)-Ak47DMzpBQ;lrSDPGLsHC737_+2-
E8{t0YMDJ-S=WUecve(O2>wK!OT1pw?y!-th#4gI*}XOG8!H*M(&XTpMkyiD7AI<KuNmn(%9Hael?Y<^i1m<zc+w?HUr*jIQr#=%
$+mVGIT(qzJmls7!u)2SrZBycYek~~DbvXX_O{g&bX#q5fxQP-1xRAuPMWt1?7g9^Adf!PH}>9XR?v5vCl}azr&&SYX`WnQSV+-Z
WB78=x1c8%7-d7wOinos^eyPg1x8YIMOX}HlYn@gI1|e30(-|xDd^_w<N_nTlp%>VtO7)%R?;UX7Z_QS2Yby$+YkIIVS#M32kgBC
t>CecCkI$2<CQd}9Gtw`n0zM(*n0=sz!TjyIl$gq(+c|5^yC10Z%!-d+tZT+?6p0u?R|TC@_)UjaRq%EpB!UvdtO1`g`PZP@0c?K
zwPPCF-Ce~x}L&PP|&xhU#_wB&Z=BkqEF5E;&;|1v&Zbcz)<j5B9p@mON6?oCq5_vncj&g%H%LxGvARSvEJTdFo;e+JJQ&i4x^l)
HUo`>Wt5dCPue@6&H(8?XnRhsG&ZLR-^axv?FVJqW2rrR(%zPqfydICd~EDOBl(FGf`Mmy`sHPNuf(J|RyH;4waLZy-kDaw-q}e)
*yLiP3Jn?J=h6(sx`BO`Hv8V*JJSZ9u*1pu#?Ca!u2iW|(8AgwLsp${!yr}A4bs^wH@2pwoqg7VaP#bz8ynNo-uI=&E4QSBhRR6>
o_%TY$}Q2)Vp52a-#{!Qvk<p<<;Ggsz_V5suiQ#8&lupFf#2q|_~cOjs|)eT2A<t%@yU%%Xam1ZXmQDn1%QEP6MFK=y*Hr^Je$zx
!Wd12c$+t&4LrVsSUCPgpXSg_XamnC^top3*W<S%IyRdP5H1tnNq{5HNW})(Y*tW9{4WfXFkw=l<>!<hd(8^^W^+6M1jgdA)p@sB
z#ct^rA%B@j6^Yz{rZ33Y?kJ}*BqA4Uz8xWdv5^M=lHf`h*!|}nqwp+`J967v-3qkcfOpYt5?L{+q|V5Gaovlq-4)aL<7&x@p%y7
y*}N%?+{!2Nd|q)=V!UUt9JXT#@4ZcXB8SR@GsJ2%MbJ&Vgt_(aokya)D0>2dxy9oyTkhy(07PqSRnOaU)sDutnJVKaJ*Xbal#h3
=51gD&o=N`StrLNdyi6M8(6^D295?yf_lhiueLvXy|Fa^n@WXio%ecA<TeWx<IB9ItDtY`#?bvY<Av{`WjNssJWjaiJxnWz70f%g
3i{6N+3<E>VbL7(2Cag=L0gwKvon7Ed2G-M7#p<l{W5Pp9ewP>D(L&LbtRXj)n8D>*ltzOw_EFqvm4dLGH<IY=-aAc&SA&KBi-ly
Qw4nom3pxo#`W#V96P8A`VK19E9pnuZ&R{wlq%>OrLnZfL-*_I-E$+&&u(a(l2LzO+q|_Y?a$6;tlIx(H2M98#$Kg@zE>HKErz?e
uzPQP>^vIy?L5Z!z~*6CH0!)wXyCVBNCnFHK4Xm8=iNL7eK(H^lm{R5J>ZOeGX;I$te)&VU1!F9y}eiyFfZ2f&u21hM+{HpJbx9?
_bg(1Tt?zkBK-~5;<kku&d$mC6JNzq&;EvxjC_e{8INvQ50Inkww92vT^2T$@X!hwPLv=Oqqv>oH=f&v+c=gzVG`H2%!^}f@7qTK
%56i-W{`jpU#uX;3#3l-i1wFl!k=y3BTEfDk)_yzn98vf5r69p#sFvF8Q`XKygn;!?*RkTZM?Uz4LqHGdWP>VtRTkaC2RJ)-_qou
eYH!^KK~s_I@5H3mU~QaCuN!q#6U_e%{k8pcnK&VRkIwl5CmM~6GZUyJtJhf-wQ!W#&IPvQ^h(04cGUaFntX|US3EgEhp>?!Oi!4
L5j+PBExYycyd>!`658r6qU7yw2wrTX}Wm(^b~ZT-ZWjjQa-djW`Gs(t!chU@wbM~Vbk{RQ+rPsZ%3H4KcD(EU%Z`H3VLedG+$70
m&kPVpA^KCyTZ<G^MvspH3SULl7jA8nx>L>R)PVx^RfWXdn$Q5Y!vh?gJ~*xyIBl8Zk9^+a7<|Rx9i+p9SZt(bWGNSW5*y;<|ugu
-4{`7j0qHNy9b)F?l<s+s#AI>0FQfKV=L%k;Z$>|>Bznpw9)??;miugf)?fZN*%sm0CQjPDd-En_%#3Gx%^pJV-z>=EQu66!L(sN
r@3|B?Za?a&<*#vvcFW0_=Wfln@rjtqb$CKSTJJ7-<xUCr6^ptJLrbX`<EvB<PBsL|KBPyC8PM%7qcb?b<ugb0@z54c@<68cW0au
8kLMKtEoHABl1k%<L*peDTq^7UGL)K8HlT(=LSw)bsAs=i~;uDRo^Lc3RV=GPwA=Ch$)~CneYDi4wW(Rc<-kUISqg_h~bscq4oiy
|KNz6`_XHQ+}a<9_0&~g`AOFPa}A@aix9(a+#hzCfyXXGS2rfHJ16};G8uSArg*hTFaO+TKTn=CK3OI)J`f(aoImGOcV{Vhaw?*K
gtc`&Ylq>!QPABt@npk<;CJ_VND?rd4+^^TVUl-vuQ&}nE6%sP!`n=h_HHFkKlC19CeTNir;y#hN5tZt@K5QwlQJ45C6NTh3Mk88
A!9+-KcZOmS8Oic{=ufOf)qchh*k=yM^5*<ftCd}E<0k|;<L$MPX%ZOUHOy+;Cvx?(LjsOH-((%_MM)R>O<1LQw@vxS;5IZNGjS1
Km#>;m)%8b$5EZp0Q>iZ4;m<iIDdPzajEpoRolzL7BbpH(jEh97;T4LQX%Q+Jp3IImC5?muC>I>ysdtzCj}etTCD=2Z-iyC*xN?f
uu#d!Kv>KRN_z@w%5iS?ON7)>Ce!XBrpgtsuU&1t>M)h?PzZ?Gih@I%1DuI1i`oi66ZYEuNwLvRSqZ(WShYvLJnE`PY$$<}^xF(n
X62*m3rDzxl3><DC~US-PC{P?;y){eDDC8N7mZDBJI8_U*k&KVR${p4E87gj@KRzfGk}ar7H>8XYxd20NV*GItk@5s?uUwqfh!K6
yrrFiIP!xud<89oWo!UJWHOe%R2rK>7(E;H`BuH!Jrh~kAv17pJ4(m;lJ<>|rufJX1C`x{&0Z3YN1RU8eu^m#e}$c#=^tH12QAey
n|4pi;KuV<>@%Yp7~_b2G{j%CezNxzwt6fZ<FVKg^-KXun>1dLVKaD%gDAjQjsLV+TxJRpHA0QSdgfafk{gO^&NM=9CAb`wgoM4E
x@bnI?S>WZ*M<&VOJybnC&hr5uODmMau9ZHWLr^1ruv1EJ&YDYL!8hl_mqTFLIs}<*O!ugX)EIJr<0u}bP60RDH$EL`BkTQ3zayH
#N^o)#9W<F&|yo#GbN};uc<(+Bn$_}Jb%_`_^pWZ8!5zW*Xj=xO@J7?oBvo$Kd}(HJ|0_Xgf^vAwGiq89^`mCL2e^ntG~G1gxpe;
R|#>rD<uP!@C`<nU;KV3n-~*x`yf4dQV1?ULN3<BNvxkxZ$4((rUm~iI`3JXS;%l3PQp!d2FOfC?4p70HJmh^=A;oNjn&CQ3W^Yd
RoEc?Am~xzk#rLF{7IOAlZ$bcg^-f4`We%!pNFlca;@GT-QYsb!3p|57j}x0eMzY^5?7SOtWqf~<AkW!hTyjmHhCM?y%EY3Ey(;S
IkK8t45CgD6<^roG;&gYuC4wI(1@i>j=yWlL*^i1fIXQNJq#n!t7B-p{DGG1$aT8k&WVgZS$|G;4Ct>H8jIs4i%L4FDKxx0A;~99
<=r1nd^a1eDF=8;_m56csa<+3ALmE&4@oE|BT`ohy?{M1d7*Dt{3Mn3cEuaGT8zaXN5o_t&p5Nq1ng{Nezb>0b(wq{AV#xz`?~>j
6p%G`fGRUV7zRp~<NWw3YC#j;qG0El5K>_P(fQ`Tv>zD~;OE}!LQ%lO0WO=?{KgN;W93U%K$yw0`_&$VMJ&ay>R@vhQCbCsGy}?;
7}$xgZGH}PtJ4c>;3Cy*wRY<JVre?So+DV+KtZ$o<Chqr*-SA&hVtTfN3lr~XB>phe=HwwiIP9mUUR^BPk@91s(RquQ80F+3_MZn
Q|jiL_09K#I(7oaj&Y`LqO{cR9L0EkF+QJ{f%xk%QfhS&-F(TZRsmbd>;7@XRT#~!os&~E$H7hp?&`l3mPt#|0s~n_G@tqmc0${i
>>>gXAwK*RnDpy)`6<}_L@3)qL$&|o6ft%#S>)M376SB_fhtMv0UBsbpUod(N$1@40d`_fSHIeV^38hsIbs%w4!8S_Q~!P2`~V7b
V6r<%6LR<WdZPaHao;i1v60{hRJ;)A{2Ra();`{MCHZtY{Fzq@Lw%fr1@yHqcH2Xn&%m?sFeNp=k{P6ZBr{~*a@_28Z#R!USp|Jh
R??P{XpGT_iC4jSoaxvy5DV1&TDAS!$=d!nMc9S$VVnl|lwvXd0akR{zmAAyYkV@*0f{ZtF)(nf4ALJzRj4^s{r+%Iq?EaXMxFPM
lUHnFY)%CvGf>{#K*O!(>E(s!%4_?0Pt>=@7Im;uJ+^%ufj<wiVFU4EH!4{h$cc3MxT-TAFuR!s&^fQGKV3>V6bf$}XzZhJejiv5
@jdxZ;YQiMx=-0~&VL=TBj36DBjG7t_3*ySNpjEGz!S2dpl8V_VBuJ9P)Od7A+62vOa`757D@LXqJ;{cj1jW^sgu##EF7rqk8YqO
`;WW^15c1aCi_#3?XG0?5=U0h#gX4R{da^vcU}w-`MftjAjL9r3{w!p8%5(CRNU0d#}TAi=W=ug`N6ED^BF*(lB&4|&Um0~=ovsj
B-e-nQVxlr76Z{$wp<G+hzU8yrOUxZ65i!t%hl2DKSgn)z4*D~?(nki4sgMrAGbm1>~<A@BC*^!GoshP5k28tK8`>_9B-U~=-_OC
8aRkIFYN=w3L!eK|I~qhye$4^QLn)1XP}TuN;JQLuy@G?we}JVn!0`*5d9#F4JwF-(Mn1zD0nhT4E!=mQtyKG@13MQ5=RWM-dHgW
1vC~Mxz<s@f`e^G11vbwx=_%zEN`hGR)mbX*!&78$FP^(0hL&e^8;KZtNs}vhqB;eHLz!B+y}rHv+W-M7sba#5s!IMhTQ<WF5Bt9
L^xD*g~LI7lx^ESeyW`nHADjx(aOCY0|yq#?&n}noXUa@$o%onvt@QY#n%lGe^UL2V!c;W>qgrt6O}fxfWm5(y%hs&g`~Ge0fmRR
FTk3f2wVkcR;2gtIg~FI^iVSeJ=AOxiFu_8Sv!#oZFRtI)0T#i0;=PZ25tZYJ6B)|P`Eyk=1~xK8+mXJ3h!zAI0uu~x_$f<x!3#0
xv>?<fHV+a3~5yc!s4g4mmk4Ezvg77Al8^y$*)X6nB<g<vi2D0d4~?zpe2LPKs;J<rX9pTV3a#xe-Bj*1L#`c1Jw+o>kx?HH%>E^
UmZ{lu$_m49ali}ClY2M)pY!-h^-+a(LwZ`u&n$B*}Tds$_B!=Sjm<%5D)#XY9XL2stOpHW(F>-Xz!qe)n#=}0~r;#l*0krPgf3Z
0%8zb{dF8!zBAp43dpuS4!@|C>UwD$3fR);?7u{jQ{uWD>@kMz<#dpnKFx10(?HVGq2MZLBRPo2M3(#qSV>kdez`l2;_Ks4?dbpQ
)$e1^s6zj2C?-*e*>XU8`*`XHJNaezBM#!pa#5pzsIZiXQh>d+E+0n_FH?NzA#k;P4H&8EkmW}VgxwJfua6^Q_C4>JUqIY=Sd$+|
JQ<G)P6n8okEH#@zws+LGjbjku&p1{-Rgiykb9UGuv4tLT@FYVub8F^$bQ|weyZX8&5wBo*Yc}{W`F>kEO(<IPO;wekO0iX+(c6l
1OAy_NCk~j=9{0RVc@qMlmui9Ony-UO2#(&Rk5|Ue>_9-GKe`;Ktd_1f*%0&nX+sS_Dmu;9F%+K+d;+tT`mWWfX0uXiY04&g~#e(
qa0vs4q_fEA3t=mrS=8T6i!!%f_7$XvbM7aa9rNg%NEP2?b!X7dZfOBo=IyUdUPXFT><6@ih>Rb*<l}-d!mZFmD2%L=E~*w!3VQ`
d^Fg;<?E5hP+zu>FMzdYA)CiRn3HHrIEcZJh#v!_i+_C@=q?mijS5aei!o>&5bkue%|T;J!P{5-->bi-GgkZrLfNy8;jZ8_^NT`-
fPFOwBs`wpc?f+kNHsZ#`7D6nU(Ef5a7zcN5Ptf7#MfPx+XfX7A5)e)G;oo&-yCF)bb8hmobk$UbA1MNi8&S(VFORXvw)%VY#{FN
+OCfyE(+_~jc1JD`SA_J>Znl}*>0nv$WwM74T<JikB@#>V{IL_n@<BZD=dE;kdmrj=jMZ@qLBlFs!kv6E8BT{^=Xb`Byo=A1E3U?
n-c;~$}O%Rk1BVk51*SViVObH#K^W&-tq&)2SX_?1B^%K`f;&gJzzNc`)&)7WS9R`LsGBS4}jjo?j8DCV#(1Kw|G#Ih<Vh<Ftp`y
CRGRQ2`$&*0HvqupE8Pe+m>5^3M!$DK4Ff0b_HEiT0z&87F%y9L@S`$P|B<sNFQ%24oE0SrCtT4)cW!Fd>mJ44qBXfU(GPZVhkJ9
*8^Bi%U-^Yz*pt#Jmjh<F74;OWd+a6L3}SubHke$GK|0vkTsdt4}kj2zW8k%q!O2p1LC70W5q!98g{O|oe<p9S8a_b^|rW^hvG75
WPSWp-Eb`U11Xt8_0e-qA`5q4SA?mB(t|r9TFhoU_wJw|*WwGOFno~?_&5byNVPd2M)PYO+iD6}SMLd3*L(tZ+R}F3cH0Ylq%HkB
s!+~_BN>!dHoi!u7qqcPTyn){h#;A;DZ+eJM4%*A+~z+>ZSm!Z@#b=LQpgI+&=B@otbb51HH6M%N`@Lb@kNt5UmdX)IB{<qs%RwP
AN9*frMYPIvYhdL;)||f$oNqW5jNy+{9HswUWB;YeWBJDhvA_za^_%u`7wljAv*R!YU-O-|FsS8XT0Xq30p_G|E&at$;NWS2_cBZ
yF`pp)TJXFS_wvM^vr#Ag5$Roe-SZ-<1o5QnhK#z;Bj~_kIC#rN&5UC897#~llc31*_Zc{6_qO-W=@d6qYk5ym!PkbmwE~%TFE-S
bAxvxpV%iXPFPyecbt&siZ{kdJnAdvm*%8Vx3m@iwKeXQ@zj5fH7Wvzs}mx*j#M#GauKML>d-<6Lyz&qFM#T^VN6m9Rtb9y@$5d1
xkxnH%4Q_Pj^b|o0(Ro~e_d1v+sEs<`Af(YE(-7{AXte9<QH(Tfy~2k!VYpv-5DipA#eD~jbJhmAz-A?abk}2UyG#>k-Q)8x*$!t
WHDSNS4Al8a&ofePvo_e{fG%a>(MHSwE@YT{@hNo+RI1BAxro;_w9ph*suf>8;NJI@cAeinl1*qri&Cl#`Q>`*;Snoe;gy&$1%ir
vz~Giy#_5+|26hwDI#B-q|h$ja3jpn82C=&CM(90k?5T)!?q8C1YphHri3CJn08JOv}AfTax9t1x%*Wktaqk#u#s}a1atVMg|$Q}
>*@qmo`Z-VCtF7Ie>{Scax&}T7f@o+w~>_Vg!BkD>y4aih8$Ht=8V@J&*tOW7zuJ;-pR$D(%Sr(Ffuoi68)IEBfJ^QIVWu2*5%`6
*DTb!e01K6NZBxhE+-pVD!49;gk5sSD;Vi2^Fm0>V~@wr6B80{^2$U;Me&tT(k22+N=9~7RuqrdwXG@ILE`KZ)0~5s4w;l1A8A)g
M%tB>4WG)BPb3VpSh%uBYh+6+o7!GkP&_8@u%zZxEdxDOYbq!{$;>P1GV@bKaZ*&G7t{m4vXYUak~PI|ft)*ABCE|}#|wy)6mlK4
ruYcZHxO%^w*P94FYPIijO<R~dpFRF3rR`w7}H~}Uc9}=iNjo5?~3A?`+SK6oPePLH<uLO@Ng2L@8Hpr&ywQXBUe8nqqQAT!g#z^
P#hsrir#5^7n09<;%Hy|${lrWD+O#j#B;NH;*7^gp{xd;*y}7O9`kK2O-q)~;1PY1YT`pL-oVM|x=TIrcfInd`3ddTa^kOQ<pSc<
jy`zaRl^DIydU4IV!42rI^uh!hWcDJe3UYm_EE}Qs)mok<O*U6U?R?{;TfZPi^RMOlh2?l-AL8&QL$XwN5yighR3_Tq+a>d{Hj(y
mkjTc@CJGrb4rGzwRrdYQLS9sd$sbpVEC(Axq@D;yr$%OJ$?f3qguIuQLTKg89pT8wV3!QV@}cVofKWsDpN4(m`m00t_iPTR5GV(
IL@M7#NrL~Qs#5j@F5m&pw}{&s^O0=ytemJ=2|qo>%uGO!bTJgXVG{oCk?%LY42gx@0#Ir9rL*z4|*7_bII_jjJbkGMP5sWk22;0
x>&rH3}2a94{k!hsBkW|#7Bj50i(kCyJ+~UjQP}jGIzySnnlCOUOKggxqvPrFIB@|#m%Lh_$Y2JRl~c$oq`o#!cOIGDI4C^<rO@o
&nX&SvKrQ`E^naMKA($*ze=1dcuJg8Gkm#=9FL+?Q)~3cFs`pv%Y_epKCL4@s-9CoiG7w^3XcfgJjTGNdM@R{drdk8qv|=;lc@4_
tLMF{o(t$z&*ysKe4#tmj<r8J^inVURrFi{cF=*WO_oifwA)>2_f-vDL9d2B*9+hBg%a1Ng~YoMeO5+_kG{4;>Y*$6#hq%o@R-il
QAufuf4i$=@0szK6`vQ38Ip1KU)*WSRGvJ5(naU5vO4avyHGjN7_o->#g-DHPVMg{Q&p~?R@#n19)0;f0{`e)erHCGgUZ88nv45#
{C=rYUWMx0$i|g}<bfYR!ezaWh+m1RVfzK0He|_Lg4R%B`rSi(4r|tR!ZZuB?iX>&W+R1_mObazc9#o|51&N}C4RzOjFB@Q#;<5R
nj%+LVL$$6sLoSOe#aTRoC%21-L~TiISoi*o*3C<2Cct3%s9YejLYX;Qtz|<u655a1d2mvQH6pG(l6w6B^JCSASz(J%WGgS^Tau#
W^(g&{cey@N!G{!5*^~>{Q>ersIwCQdBf{EezB-LL5epm7YPk~7{6H53$I*Fa4>kTzfjbRPx{LCN-*GEvW}Z0`>rIQu*WTRzoQd*
l2$<}E%FrhTWv0E5mXz?U4MQ*5pevS`XtCcFP4%AF@CJSb6+t*UB_LOt02&_|BlFA^4cB{&vTyxPNl~E5bVoxU2A&j=dub4SS%qD
rKRkLlAnP`Tr|sdk)3zV;-b>t>o8~``yL&upx0r@VqF_Axy^ML6!dC<TH(GIXfQxtJDc88$UgdcL$aedcq%tYA^Q=>sG!F&N+J6Z
$Ebik4HV9`ko_p?kVUzu>U0Z3qN^B>q?`u2u3}c@iaR>4eJ<)?AR~8LvwHQt+=GEfHdgD^_h2*yj81pixVc{aC<LLPhp$P!dI~{=
0avvu{ip+>;ADEu%5)Upsxfx|iZ}EE5ej;N2&q?}vwvpE8+a;5NWJ<YtgeOZdw~coO~0~iz;rS2RF2S^_2iE1S;w5hS;zWx#4s!=
zPKC?o{|z$ntqg&P{4Ri`MbMt7HV<#urO*(NDcZ?Yr?=qog|9HQy>d1*n7YjF<A<_^5;}-epH&6i_rH7F6vzo6MkJ%fFjFUG3D=V
E<hnA<?(nkv01J8E`uy3<+}{BwO6K!>sM-iVY0n-lVjMy8LbuNM>Pv+e`NQwL={%Zwa>EqQi`fFOEmHU6!iKRS&9nH(K?sEkb+YL
sIZLsm4WB+-G*>X-5Y{3O#!PmcImb16P+g~2LlXH6-BtL`c$6*X9ONeZ6^w8ME_o`8dTU}@fEWzA+?=GY33~9L@eC>O^nja3J8WO
NN`CBr%|{-N;QpY9SW|PP!BvZQmSbLP$}qDYNhs4BhM;EqTK)i@i{<d?IoV!CLvb}$TMCJ9?4vk3GwcDi021*#JjU7(;0)>{fQ0D
T>~fUt7X%wOpWQA&|+(^aRjxw-Zh!tQ7{wmD42h~fXP%^oFEt+rD#VuqUu2Ii8<P{N@Al9fuaMiK5~DTp~AW;mVL!YrEJl{3o;a@
Qi{^}nULa%3HLY*Wvs|{rUaT0gjW&Iv#VQKDrF9&5q2$OAi3<iSM2jGwRx4CCEXhS?84|;*ZoKV2_XokBD~m?Y$QkB`3?fu6ANRc
*#&H<lNP+AMsl}o&j?&0ls$;<+jb)*zPOFT7)ENmp$m-(BdEWU(rq`2dMZ1H{s^*yZ+yUhKRc3`?BzL$pNsBOyoaRtbX@jn&y6^u
gP2WwJuwThjgT5vLKsZ0JD*U<C_gRawR>)a6%RvskP|;Dt~C)LHPQu0jdTH0BVB;hNEaYgG6YDCJOZQ!x&Wz>E<mbe2#^}-0;EQ|
0I88KK&oU2kQ(U%q(-^`sgW)~s$>X|8tDS0M!Ep0kuE@LqzjNL=>nt%x&Wz>E<kFe3y>-q0;EQ|0I88KKx(85kSZAhq(-^`sgW)~
D&$q9UCAiY9;V>E-*5}qkIi!hF<WghZIUjeB-UFOPI&|ISO{<Mv&2jhy(SeIXM&ke^vhD6>`Tf(UrtI+3GL&UFjn)MH-e8m9?<Sr
z@{@AFdu{w@1U}WkqZxF3XcfcQZgW?I3+QTBY?R&!PgsW)sJ7hcCw>Zzn|zH^qc*3!s4{0WRDU`TVJUrs)P`%EAuCW9Ege5<`+%c
Ps0u4BnFmBWR4R?u$JN^Ldr@C-?@E|{Y-bRKLQs01U`O{iyhw8f9&L0o|&qlBtCcoef-C8m_+yZcs8Scmy(x6?@V5?B1%TANZ6hD
r7*9g0-lml0WTJ&L^s8c9-=3zpzDbW7<!@#9z9WQ?|PyNx}K<jp(m=K>xnApdZG%to~VGKC#vAl6V>*vC#s<9i7M!Nq5_7VsDiF1
s-WwMD(HHm0*0Qbg03g3pzDb$c=SZ2edviQ=z5|G9z9WQ?|PyN9z9WMA9|t+x}K<lt|zLX>xl{&dZIIU>4_?M^hEg+_R{On+l;#)
0#N|^eK7_#KxH$%{9=6&_s{C12A=wMYkY~U{mwh;AXXkR0+KFifK9hn6BHh4Dd!w=V_+x2@}oVgYi!K{d0z{0dIDHq?d#^}Zfqwl
=LaAIIHTtkv?Ui23d(|5bQmoTjtmrA9pF;fi3C(YG(<)`3RvlG$TS!@V*QWwkAaizkgYmkG&~P`h$V&uq~Jfm!N9t14(iGj@c~eg
FCPH8hm8zU17v?~AD6q=y|t{@si1{<$IPLC>O^e8I3Q&>gA5hKw3>yc6chq3kJZmXIdydO9F$nIe)W>VuE6#I*lnn6%o%vfGb-re
UkbViB1(IA9Lle5<Aw}PTOHhDNY)&d?p<$HLHnt*DcC6cLr|50SU>N}>eqxW<C)1d3aApfEtdhF?A{i?sx&3f;#Y-RHde|XfL-A2
<IYo>iuy<f@Hza3m>HDZL-{zOl237b03ztFkGH`>{JM5O2VHloA17zcM)?K@VLdJ9{V`AAL}2f@{LbT<P(jPjK{CL$eu1k{-_OrM
+)?{_wG<%Rx15Ir#3Gk?9&4}E4J>}O7b3Q2@r$}}NE3Wy;7BEY?>)T|sRB}&@yjY0F^XX_?0>Uj;T=J^Y&f&X`cc3qdy)&IAcoLo
%^oTs(_Ztb&mg9P<2NP=h{m#gT-8cBr}gl2tXEvqn&aLKSj!Rd=wL4>_4+wtZ5WG5qU#l08_{Y0NQhJ-b;kiEim$_eYG=!|ew;i8
l7*@r4jS3vrvrqr%WabgpnB3hFbFuaz@uMPD%xbsw}6;}&(=PkE(IL+>MyV`UZH(p;9~u?d+#BUt=uDt0K!?;G@%5Px~D_H0EIr6
kE@ElOWd*_L2a}cef){^a9IJPP_Ka}_%%SykKzuO9kHGYda&mj3#Pw3w>xTuTBZjg(+<#q%Tq}EQNvuxs}(@*){@_o0Q}sU^(SCm
aT|P`BR<U~zb0uuNx54;eh7Eh-4kZOXL;N<fdCAcEypSW<s!1~<EID$%p3**IH}uhkO<h=v-$WbTr8B}aqz^f8laAO=Cuew)vc9}
s|tgz?wPxy;LO-HKY0u~m@0mb_%P!Zs~<tU`*j=a0!Zb~Qtt{bLX?|7tCQ%$=D&2N3|#SFqW<BDZj=EQ#VEljVA)T`qyr|v`q4>x
jIV+o<7?oNkq&SYk9OR9%Uwp=+8-Hd1CNZffk#H#z#}6qV8}=tcx0pvJTlS-9vNu`T}Il#BO`6#k&!m=$Ve;bGSUWqGSb%m$VeM_
WTX{z8EFHLjI@DAM%ut5BW>W3kyg-UqzybW(gq$GX#<apw1O@pZJ;kyr2UbRHt@(uE9f%P2A<Gy0X>dd+n+e<=&0mw^U=*w(FPdP
iH=clE$MK-9Bfo|@lz1%)H0h>K_y`?N3a>Rg|%Uhc>;*DNudb^)CR~zYz6VimwV8g09vC|^lA=R>y_i<h(cEP_Hjf^XWPB5nE~F(
B_%TypaQZVA0SrPB#k)8EXC8_6TaUiW#bIQ<KPo?P{K}V)$b#t;4=SP0Gp@#ZD9)_8gnThN0gQsI}R?q{>5GtRXY$b_WMXB!h2*D
a1t2ey@XQdgvk5lA}&VqrUS|VFCTZ_<Bb(OvB1(!@#Zkr{XHGTEfCykfXa6F7c1?k#T@<!!!E6S%zo|zL+I<L$d9AH8wjIx%?)k^
6dBG0F9l@X`P&P7rxNsJ*Th1SgjG8=aXT9>d<V?RAD=+MIdgp6MTXXvw%FS%q_o!Cmo$S?FuXrbezN0!`G;9*%J*LWQ>@Hx$pQhG
h7`+CaH8G2F2&ok*o@!!$pbvSc|+cE^KO0;qD?Njfv{tdxU>gF-Q&{k)xZpJlx?ToHP7`t55I?A(_X-cRW<Oa4I22V4QhK=8#M5!
4Jznrg9aY8K?9H4pn^wj(ApohK?PlH(7>ZMXy8#BRM6E14LoXt3cA{$fk$mn!B1__njf`61CQFEg041b;87b?(A5SFJZggm9<@OM
Lv7H&qc*6Zs|^}>)CLVaYJ&>8+Mt0)ZBRiE`c=>aat%BIxnkyx&{qXrZP37@HfZ2c8#HjM4O;V~HfZ2c8&uHM1`RxFg9d(TgVz42
4H|gV1`RxFg9^IZpn*qi(7>ZMXyB(dXzh>Mpn^wj(ApohK?9H4pn*qi(7>ZMXy8#BRM6E14LoXt1|GFR1CQFEfuGu-wLfZu3cA{$
fk$o7z@s*(;EBtg{15N=>j`-L^>zKzB7`exe&kUd8h@?m6@RVh6@RVh6@RU0#9u3U#a}BL@z+XT@z;W0@z+X5{I!x1f30N1Un?2$
*GfkGwUQBktz^Vs3mNg(3P$|3k`aHcWW--98S&RjM*Ovs5r3^@#9u2J@z+9L@z+X5{I!x1f30N1Un?2$*GfkGwUQBktz^Vs3wf)T
DH-ZzN``uwlA&HE<fUGwWT=-Z8R}(9hI*NhmwK6!p<bqBsFx`j>SaP+>SaoXdYO{0UZ!BEmkD{Pmnj+QWlDy6nUbMirevs>33;iP
DH-ZzN``uwlA&HE<fUGwWT=-Z8R}(9hI*NhmwK6!p<bqBsFx`j>SZ%wJ3XDOrxW7i7b=6S@gGX0)EmSw(e4lcX^;0`j@&Vsz=@s~
tG%WGd5U=cI4A`Wu+1!@fKW7IpDzO!<)XLMP99@Gm{?n}BVusmW>32+v|dvjSV5TB_|S{BBNvJ$hXO9Q-aZNe)SkUcvm+|I<FS}<
(AX~hxN)Rghy~U5MzOxtPaP&-%=PwG<4u$EeBu5P5M$nNhjRui+70Z_8@L*?@1f_eRJJA$Ss!`y=6%1v_qq9Gv$WVt#fyrA&R#|3
E2O4|9g$^=!$7tpa&tTbC<UAc2F`8!OaLDsj`hnxNh#oB_x;k;o4~cO#d+OE*@_I^nK{}7P@^7_Tb~MOWy8(LM*XdJ&xAs9E9}UD
dnT#Uu&=A1=RgZA44LMn<OX)VjHDRY_4^QJf|gx7{XXfW6pmh<AmOl~u%HA@rAp~3Cl?_F%i@<7%Qb3;eSnNRSq}r$6gijkvWG@G
F!s>qpkyk^ZfA+{|6rTuSe;Og9ABJ~EQfsElaLVPu-kd~G1TcpfYPrZtbn-a<FfZjvT?<4;>R2m{&|MsiDXe1_IHfLXwRg&`qN?M
c(u)64pu<PYzils*jNKbNa@AI_Gj=?gB0>ogM1Ux1#&MnZ**fxL_EYV!GNcEI#|j6%`JKbaar4K+0B5`;f&%AD$-6lZ_WTU8{z{T
To*Nt92_i&ZVOF7W9|EKgKWBO8P6*K(TA2BMhZw9BgsiYB~>E#Y!p<~tO>9Zz#5mNDF>Ahgv*a$4O`NEq<~dl^=Gv%2UQ>22WasX
?fJ3JU@b^w`Xj+wS&3$HaN_=3?5b8=K1-_8D~MGag&GZ@r&4pvPr-GsUJdYCZ`ZMc_}aGgvI{tgi@I%c0gW8Kk4G{DNCjLdjHLrf
0a8cXedh=7Ef#hnS*oDnk3BB~@z*gG-<^5}JG<3)Pn-b?r|bT4#D&r47nO=!%XT=}iAY)fm%<Qj*Y7>ept8Mv_s|Jofy6>-cd#K~
=%*mVFP@{Hg2JOE3r#3!n4%x2I5w2{mk)5HSf96_=XK|4C}>1@HGhQck?h;`0oZQ5R=?VUUfz28Il_VqBVzX(KbH)>^mg3P%NNKj
(%s){SQl8~)*g1!!j6c84Hd|HsG32{TUYyd-?dU>;qYf((HZ$TMOWGt@JgBy(3NwEH%fV`Th_Mg;9C26#$a*xgBf76XXx<^7!G#U
Lk`%YJdWMLNeSqyI0)M``t4yL9yx>L>L3PB1Wz55odr&HQ0smNb_>|hI6Lp|IfED}+U;`^kg_BD#}O4V+~SV}b>sMI9H1z*){lo6
79OJ5eji~FL^s_1>Bf+UP?6tYSpO%ou?~o5y{bRNqY%h(`N`vo+D6?`1*jsIwtRpM*VOs}P^Zd$F$HL0w%xCa;v=Z^7+^KMeDsC$
NZ~5Kjq}V15ASayrECU6mD#|f%8VxzaJ2nSRVu{br9~+qKD3{?Euhj#H*df8dMCgsXgkw`pPLC~znyLZVnK!AmV=FYXE`qlAd~O5
Ap}rpsD9iyoeJ-UgZ%tU`2ZOl@o{pzA-5x6K-hHg3Hl?6yXL#~pE^?0Z}%fu{2klsSCwD$+CGjz6*W^U6wniw_5m^lb@{leFum_e
L<%Y;a94l2ti8)^v<hf3BH#Y$8IX5-ULTzSJ(2CJ`^1+SGvL<|doDfwk?<7J@^cU;!71qgiO{9lBYCBiDfp$7X>(60Q_xe&1dNn2
1wExqK~E`D&{N6;jFd73J*7-RPbpK-Q_2L4lrjZ9rA$FjDO1o>$`tgJG65r{OhHd6Q_xe&6!erb0VAbMK~E`D&{N73^pr9IBc)71
PbpLIq?BoUPbm{HQpyzclrjZ9rA$FjDHAYK%GUk7r9yW}DO1o>$`tgJG6g-QOhHd66EITB6!erb1wExqK~E_YFjC4C^pr9MJ*7-R
Pbm{HQpyzclrjZ9rA$FjDO1o>$^?v*G6g-QOhHd6Q_xe&1dNn21y4$uw)d1W1wExqz(^@m&{N73^pr9MJ*7;*NGVg$Q_2+dl(HF&
dI|<&Xh&7vLCpW<Uc?B9(GVGC1Np_4-G7Q{nax%QN2X$L4)``pX%4a&!|6YTKKog!|I|iJl%M@JgEP0wP6y=J-FsFuKp_F)P6vC6
*Z5Ddh@h^AgDY2E*3KT~Z@niVtmFOkaUm?w3~%-J=%PQ@xq#Nr?euXkMljL_PJgjs*CDX&FSf*2wtjs5?D*}+=^x;Qm@xZ$4vy5s
_7{6nZKN*#s7^x5>*8+%rPFrrTnmU#bIWR{3gXi&w@-Bjy{-qr_{=43le!)TS|i}Vk7ziC?;RTf2M;CJLjovv;b({wu!m`&Wu9af
r&Pe=DH8(}oQ(J%?H4=$ivxso_uDWQ5TC%u#ZtYnUAN;#z?B+i_M8a*B$=l=NY~Wi=g7(^<?E;7fnOQ$s{o~?yCckiiUlZ+IlzCI
v6%|kzRM3>+R44!H@}TzrSRy-FQI~d$D}G?t*|X0M_eQee!M^SOj3!@z)lY6>E~c&b7qw=1r?9LN8h3JL>RjMsCpfl2}~)+3Z9f>
ZSN_^3VO=1f}V0LV5A%?_@x|cb5A)|&{K{DjFe*qJ>^(IPdQf5Q;r3Ulw$=w<yb*aIabh9jurHjV*w-OSV2!YR?t(974(#20VCyD
K~FhW&{K{T^ps-(J>^*2d&;qbo^q_9ryL6yDaQ(W%CUl;ay)}k^2b0U7B45v<M_*y-lWQofjIkm2hYu*r2>9V$^tGnM;#!LN~%L~
(6U~mwUc;3>1_ijRn_04n!(x70rMlm=EniOIw11o-2CK-bp2wD1hg}HL-QkIskIZTYv4rO`gVf~I5Q&Ie~N|M9jmV3LeYKoJHK!s
-o7LOxOuCef@%WW;m>ei*s8uG4+Y#V2S0*j>!oa~1NIxX#eXWknfTWH8HQyMA9A_;h!_uvZL^2V_BBz+)d7pl+s>RpJlV7DUx2uo
rCMJPTas#r{&n=iDAs;tNrUPjW`bistydk?jw`Fb*cflo;wpAgI6HDf(?Mn!dRI8eF0RcVZWad0l2Qh!E%6%<CvdD8ui`&-Q2yjN
F9#HFY9Cj{X4UH7KrEDrIbZ#v!gxU}($9UK1SoHQ1Uj<Y)iwtxP%j_%SE<>s`LKYXZU8?w0)+eKedh?fIF`#FeW&GS@#0;fwS~Ad
dr~Er-Fs~gDrVJYx52`GSwDVhEeD_Z?x0c3?eHUFKx%FIXvYJx_~$q3#3*>GzF7OlW{Qv9c(B5zJ3fA?P;So$^^&DE?pS>R=ppax
2VlXmRtGWpp-X!@phJBE3T>?)H%{{R@zF&Hx>)ZxUuh?w?M`}_0g>q`m1<yH<7@IUp<q#k$?E6m1#%3W)IqKvM_d#}`)F_M4t^X!
Qs-IxBSXI$FS%cBSgU8uTi(&B(!4Am2h_q_`Z%C1yd?)LWB29bfl#pew`(DQa;)d|0odpKm``w#x8fsSA+U-_0|(T~xV)#2DnAN(
l^?P6Mui*$VaKx8a}dk6{WqCSU}f_AJ*pXOC@;HxO&nNb1Kk0t%uCxGkO6kO@mpiHxRPjVfMDY5_T34{D$JLkoXDWE_&P71B?=cG
cfL`(bv-@+UA>(S5TrO$OGN<_=ITa#7)Wb8uaAd_mi;g8TL22;<?D#Bx@+d4Drgig_9Y-``Y}O#yxJqCIV#LLK;QUI<P#9q6H>Si
;*!EV^%r$yD%wXEO+Ayc`cIXOT7!$<U<O{aj{{<04O_@>{3*Vq?Y#h!0Bn(RYxcgqeU$Z~oZhbcBJX-X(>@hBpV4oBaTGHc8JzC`
iz!p{4J=c0EB|bw=2SwIL{0pGJ8H3pwj;I4qpv#3gb)fz8rn%@3Zr-PA3PTHKhTMBbW*68MUWvZlvt;(ryms^a6j^24YA%w*XOK`
E`m7D<KqhJ9!r#i6h}uSl&w3`H;OKntjy?sR7@-9O1^=gD{OqCqZYp}yr*$k7F|_xW-|We#}Gk)^4JF<Jf3G|WMlN-4y`N;xw72k
W$%|KfC7B;U)vFwFWx0qGKlu9U7;lH*b<9wCt=xBS<xP84D}~TFw5qohSeRjkpEhIlrfL9X<;OF!I{#O#NWruzPy*L)RD*La)J{U
tJ%m_({x?D_iS7;i^pFT-xw=moV>GE*;6Ez%L#)eeaA_xOLheMom6y{+R>aKHC0;iUt3qU7f5S1a%=~My;mnJQ7ORV<YMD?U7V00
5aWqo0Gcng)anl>F8GXjtbH64<|=v>n~@zY=|&vA5sI$-x~LFT;#Rf?jHFE5<xk+iRlVNhix70;csNc7MTv>dPjjFYN6?@XBp>kY
8^M*->iW@hVi`!ChL3k$*uz>VGHN7j)G(4SCnxa%J0fL9_M;TaNIPNOfZ(W;_!QRi(Q$~*I4B6>WJ805QV~Yt87zE0O4wanS!g*p
smp^}*i;02%C|Ps^R12ad}|{;-&)DYw>HxAt&Q}2Ya>11TFJ<_Hq!I0jr4qLBR$_*$;h`h((|p2Jo(lJdcL)ik#B9J=UW@;`PN2y
zO|8_Z>?nHTN~;5)<$~1wUM50tz_g|8|nGhMtZ)rk)Cg@WaL{L>G{@1dcL)ho^P!rX7WJWWmo+w7dO?Hr?3{{F}bC$WE9DoYR{A1
T$z@S%gHF8MKyG!vtn@g6{%tY$yTcoc6u%rWK%KktWK0VF3V;F?-A-;?Jnm{eey%oVTFvWR|CDC&{XL=6G+QO36$a_&Vwy_+{M0I
EOobX=V?+(A**pIVHuasfVti`8IROI&t-#=eAk5QWX12?5HFH%IFWb0;Z*XQ%)Yqiun>!bE3J=fF8NJ5UJN%20k8_<-E4OmYf642
M|-wAzm1ce>j$7x9BDLD$!~JccFgvp7$69IuUYb&bQBav%A6Nw;K>WiTHw+D>(TDitS}iVsOx~FUMekTE%12Pu~6%|OGLA2JNbbm
fX$`AGgXH~+;cO~GjFmKILp=bPO!m#N)LsCc;HK;hW)z|_=+|r1z5N}0lgy5R3d!E2q2DUDF(6_2N54rjqq1;kF;ZjEsThFiSQKj
x_+4~xJE8(-&qapQXu@7=5c=n3XmVf#WNKMf7jwM5K~x2FNO_BUf#9+s^MI0PEU<2y|JXXxtMt7Gq8VCs)H={7E{_(W&9m?uAo;%
$tvUIFWr5A6hAS5(jHotQ<d?RqUcCKQb}4sk8RKL<9ITc9xi^dWAC75C}+LPk4IN7_Zzwcv(LlYQ3GA6&79T8&of?q`GqYLS4UB5
0l26uTT1aX|1y+>DLID@8#q%Cdn#o93(+N)Lz=PgR_bl<?Jx3NYkR_1<9Fka43rpmDD-(3IFFh6*YE3zblmmP-eL(z*`ukx`AV&C
#N)zDQh<rJkzhDgI44#UON@sk?Y+W4RzAm-d*5A}4ad&K3fNb=`Y}~LC(w@qbOg0(J4PEar&$u6jQI8o+PfGTo3{4|ys04iJJ3!+
%OIl|fU;8hLD0<l1huWqINFYmaf~F}Ttb~ttuQ)v_8JY4@EHGcmr$?uE`$9px1gYxTPQICwXAXb3yMM*lJIl|C}onO8Q}WM_QUoA
+%@V}22lO0%TuQvsmt}agP-Cgl)p0&lRb{?Ujg^9i1uau1v6baz8i>nCGI@Tpse7|rtUA&hb2LnAaiq=3?~VJTGpL6fk=V3Q*|y*
eOGm-%Kctufqesyz`m4wU#RLD_Fq##oCY@9uiSfB_vJ3$J|b!iJP|cg?j19N3<+x{I+TE@xH2Mov+pCq9-TT~#i{KnqlUzS6o*Fy
h{?^`=~r1JIcvk?oI1}r#K!<iF4%}t8y?Y~6;TEUC*d*cuQq)2#PtVO#A7RE<`u-_t|!lLE)I_hPs1DSpc2qluemz>O8{Qm9|8Cn
{_&aOUAu#9HY(MHv1OoPUc_J!H};p3n7^(+B;yrah^WR{0vr@fjm5?tOOt6xb+>ljDN(m)j6;>A$K(1%%<x>>=^zF`f@{y3+fOx%
_ok#dqOxI)D2Ro^!7T<jbCGh?yS*~h#grrMM=CIf2^~Fwu{XY+Itzg-=)o`XX~dr`VJ-clVp>LD?*^hjks%+~6c!Sh4abttk3owW
^)m2?jmNJsh#}NC#n;3-iuUpwJPyXog9Km$d<g9E)rA3ce>!>0)v=Bt!$Lva9fE`{Kw&I?IyqsPv6PI3fB`f<*@dcW3VVgc_={Kx
Ta5>8fa<Xs!B=CvNqOuCU@agwt^j8@E6xB{Zf}QCe#e=_NP%(XfFv38Z)2JI_ulF}esLzztFC6Cpq+o<;fqQBFaNmRV^rKKuK2Kq
6p(Qq7Z6vq=bGf#&kMQ-3z{<0-eW*2))1@FTDzb*`yd8L?T%SGt|^9`Xh-CAiW;$YVndK5h)0)c3fujb3QMo7*J*%CukkensAPH&
IWUJpD7dm<$riU=@<B%j+i!sQCS#5Q-1G~jL1Hu}$|xSrI`8lcAY`&0D3aB4$q=XWx~0)cR%F!HcBVFJjKunqob*<g8=!|7cK>D|
hGxe3xTdq^2GLR^hCo3q72^fQ;;Ys$HhD|Ob^`)&!vZpJvj2^kbbROl)(1DZu)*l)0;mU_>(>}z*ukc5)h)D607?w11_-R9T3mp_
rv6p$*EAH^4Lq?BHHIC8QGZ_mj?L&HVdE&E%4OJzf5J#6%puNr{C3zIMQb+$F<9VRjAz)ctk00E$W$mtwvKN}0ZBnI`TdEW#l8X=
)wh25dJyBeJIE?|@t(p$|4RhP?;E%nnpiw*`${np+E;|1&{ezlvJdiXaos9l<9(0o4RD||T<@Li__K1bo|5JoHYqz|VV$S6)qY!1
L!(<k*XTCzXmlHRG`bDk8r|0XXmlHRG`baZjcx;vMz?{VMz^&;8r=pSjcx;vMz?~l(QV+-=r-_ZbQ}0-bX)tQ(XHUo=(hGpquaov
(QV+-=r-_ZbQ^dyx)pSdZUc`-w}D5a+rXpIZQ!TTZS9Xnw}P(GZQ#-9Ht<AvOyC{iF@cW=kL91%;@%2FRSEm&4%Q&eZeMV;7)k|y
d?bb_=ZwpU@Ha*5;$BC}4=XA=6J&;^D~jnUt}#<X6cJg>hPYp0ywjL=N(NXd3JdGlmsImrL{iRqhj%JsyN;avVu&3>k^+hOQFLVB
3LDXeVmhHx+4gZ%7zlI#LhA)lNFt-W{o+r=CeDwCix>kn=s#WwF?Ou9cRv#$HzebKyngJccu4KzSrB{A=KJDzRcl7;EbGU)+J$5M
_;_1*XIdCr)qjxcWoVvP|G`+kqNI^hnTpy<;cZL|Me%F&-NR3nK|D2=1%}QI)urR3f5wbSYVzW*m@?w2gj1Xlak8w%k6H0p99v6L
(|=alO-RW*iR&;ztX(c@jWmRuQfW-cMwyR0QccNmq+nuof)?+3oF9ZD>zU*#U}v$IIgARJ%Gb>CQ*x3qi?7`Xp#hYfG7{rW?h*N~
VVIHve>fpb_d5MSBT_~tqk(wIXeu`c8yk-){;33S!+CtXw3ziWG14!&kQljsT=7W^5uw;lqQ^w1TD%9GVTG4-t$v!Arb!=K`~jr;
Y1{nAGVzmKHYX?B?EB#tUCCg-)t!V~3_nZTJ_svIc3z#7=;n7393>e|kOB2G31gDUAhWrJtjr$U>Q}(yXDwH)6Oh5UBX@K;L1<~u
e0d=|sl3a+`xOwv#qOG)=g5Fq|2|^U&)_2eKG@zyEaZcbx3HgA^&7=Avw6SCH6Ytj{#!MM$dutVauGyTj*qjjIyhp8bJB8K-v^sm
tWbTSEOrP1T&3Q1&V;Nn29zx;Tq!y4q(6IWOx$aX;q7ozacFJ+*7hB5VVFn$YdhPc<!5P4goRrc^K!xjcZZ@2!JR`2qu(j<*ldva
(_uNj9v?4mugJJA_3&e2Eq-N+qmgT4r?L9Ay#k_?;1*q$;@5^Vn52}$&J!baT=ae}AB0$nFwE>39Jw>Y=A{!7OJi`cXPqB)^x$G|
`zUE?u0DyzJb@-R5oSu_v%-b%r-@fxF_ZjuDE1dm!RKB4;}_e>e$0g*{bQ<*5dvY=^YklgN0_Czs+N*WEX>kaGbvcNc#^HZmo>NA
+s85NA}kp-sU&7_MEbr6qt}_$6NT)!@~_oTv$OBm4)1K`V8^uKmNJ4h*ADLl1?fAK5}Ffq#meb+1OklcGkx3+Wh>FWcEI{|%j&{H
*vBK7(N05QoyCW|6Bkga`|@$XLC)~8A5JJ~iTt$_q^Ha3qwz^~%-l?Lf`4G$yc34C#&Y1O)d?~HTk)BKIXCX~@L`|lh4;)mZv0U0
<Q^XcZG?66Df!$9Z7;<wMpR2yHaPqlAXJquE+=8-@FDtJ$W7&?d6y=W0J#<KQ8?ye9yveGa}Zrexl1RFEb8ig`YgGoE#-p{>=JXl
{~85;$<X!pLt<9^o*T4bsUXd~?H?q*camOrC)6o=Ry#AfP)WUf&?SEs_q0#3=>PBMU3**!o*A-!mApdll#I|j0vi5Sgyb)+L@|?B
!3hPU;DnG@!3ia!;DnG@!3iO+f)h$c!3iO+f)h%5!3hDcf)h$c!3iO+f)h$c!3iOw;Dmx+a6-VV;KWQ`1t%1Yf)hes1t*k@f)hes
1t*k@f)hes1t*k@f)hes1t*k@f)hes1t)~O3Qi~)1t)~O3Qi~)1t)~O3Qi~)1t;Dlt4FZ1)z<@v9?+`ZXO@*9Ij>X)J6j+h?Ib7N
GqnKH9xnYfC^vz_?b6<q1u9y-bFLL2kx9;hfr?1y<u|?);hJfT3Q)Cg{!9Cjo0fiV#$U3^9kA)pn%_9-n_FrWDLB}I+5Kt{Vga&L
or0L0*Q`k@AX*!G<_>mZWt*QPwSm{g?<2<6Eeq&LJ2Ta}u6{s_?o=!AbH{uc7V5_@5&e>4V+z>mTm0^#`(N=*`x#h?hMDcZL`q6s
KE8lTY<8w~3&=FI+xnish)y=}L?;v2K<UBU1PnlKCJHGEwip?rPv2KHft3gN(TvU0(iJrWa)Evm!`zP0Cp*y!D1>m-`|f6Nk<GaI
DTpA;WF!N~f8X}Z3}P{`{uW&`IOFppf5rh-rc;wf0D11W_gLD`iejjrf)MUo)k{I{@o#=^qE^~^_z^LDuH=j;;2xI!+^d6jB01uK
{N<k$X$Bigc)uZG1{5S%PCtTuz_#4O&J5D#Dh>`DQj5R97;E_gKJEi65%a-8ocWp6CqPln<@~shtVwoU#laIqE`T5@g4OMa5&TVD
29cuYEnqidybZ)kU^_qB(+!y)tN{F)x6LpE^b%1Mb+Cs$opO5$DA(8W>k!bEOkz_I-GD%eoEHVK3`#9E1#DaH`N{>Lv3T2fGguiv
mz<OZ5LUh)evVkUvIMCPnBMON)eK^eJ8qp%1qYVGx;fxOJI@c$NJRet=mUifSsbvpzI|Noj>2(PHCKSf)7__Mz%~z2;tmQS$J+;}
=YDHd35a*wZXs#~Se3VLL_k5p{iBx@BCEC!Ku~<W7wiI_%mM);Pe1|5#xXTt4k&$9tcS+`F;><OaP3*_$-tg9h3nyfE%KCZ5O5q<
CMO#xlxS$)tzvap+j)N6c)YwTv(pWnB-{Hlj8zGf*ZKisTDkUO{S6l;yAytn7-P13?`&>ILj4xXQjpcVo85Q~V~@>xyT6K<Q*C}x
m6ZMS@JB_KC7Wlf15#Q)9#uujd%O2x1(0EN&yF*|<9wHyQ_wPT(9cnjqBuX!LAYi~(RBp`B`!W9Rx0CcsduD++|RQ4)4hn8+WbYm
q`4JzX>J8wnp;7a<`yudxfOJ2ZUtSMTS1rRR?wxn1q^9!1znn3L6_!M(51Nr3~6o!U7A}#m*!URNOMd3kmgp<rMVS6(%jnKrMVS!
X>I{Snp;7a=2p<9xfOJ2ZUIA@TS1rRR?wxn6?AEC0YjQwL6_!M(51O&Fj8#{uvEWy4(b7DcMR-He^|kzKdkLte^^1+A6C%yhXoA%
VFf?^VQudE!wS0ouz;aItf1=;E9m;e3cCKVfT2IEpz9AS==#G7y8f_&u0Jeb=npIC`ojvk{;-0sKP+JA4=d>U!wS0ou!62XETHQT
YkSupR?zi_6?FY!0YiUSLDwHv(DjFBK!g)jChdqPDQf!qCiP(jU42-<P#;#%)rV*BQXf|Es1Hl~P#+dB)Q1&x^<e=+eON(P9~Lmw
hZS`7VF5#ZSin#pR?yXl1q}6J1zmkuz)&An@Td<<`%oXA!ApHuL02CZFw}<?boF5YLw#65S05HI)Q1HO^<f2FeOSOyA6C%ShXoAv
;ThntU9a0EE#M*!aVrjR``_`HGsv_LvsrIl;#jNu4IaoItp2DF2BysN$0?}oWlP!2*;+`tbg<<Pf&bFRpniD&j8_qZ+g?rwEWPiL
X91{(mHh);xXZkQ#=R}1{C|Lz)O-K>j~t?}k4J^`tM1kBW6zv-AH?F36Lh$J{1ol&<EbBn0F~X3Kq<(*FaV-a&((X?L7m!l`8a|&
yi)vf3F&LC_?yLzwrw9bhzPJREm9@=tSLTdAVqzyk0YLJJOw?sPC?JDo4kH+$zpBqlEn(TWU+!SS*)N-7AxqI#R|G)v4A02te{I4
E9jEN3c6&mf=9Ag+q-13fFW6|pi34j=#s?>x@56}E?KPLku28sE?F#KNER#TlEn(TWU+!rvRK=@WU+!SSu9{k7AxqI#R|G)v4SpH
tl*I>*7h!0te{I4&tN1dD(DG{(-zh%=}z0JO0#M(%PYOj+OL**!*itlJCDu4lgSqLeap;>J1djTcx1eafwJJs$(MALTZm&5sn$2J
M4of|fB$K*)+yt67Hd`X5^FUy#99@-#99@-#99pvu~tPdu~tJvtX0uVtkuvEYgP0TYc({)S{1#-S{1#-S`7`cRzWYZRwG@kRml)*
HPXdel?<^~BVDXj$q;Kb@`$x67-FqThFGhSF4n4Kh_xE&Vy#MsSgVmP)~aNPwHoPStxASis}RCkGfTfZDRo7e?r?&?mAGspTRJN!
i)n;Jpq9zuO3HHOV%`8LZwNR!iA4!!oF5Y(@tQIWP7YQr#Dy7&sraDssgt-Y>i_!fAco1;@IhkPyCI+BB=ubvA4<Z;Lx3d}0EF;t
;)^`|*9goZ<@)28f~;iquapcOqSH>l>XZE1Yd`$gh<IhE<>MG4{mHy{LJ3xUV@|>bMKs6XLM5^3`uG^>IAk6Ar+_axmhH8E{2I~#
m_J4ccSJ|gk6|-AjHAoXgCCt4|8f$~Y%Tk4SIsOG)^PDpduMl%ddzhet(cM!l#C<<BRvU0$w)#l(vuLBj3fjjJqba{NJ3CDk`Rpa
Bm^Zr3Bf>5LQpc25RCLB1SLHQ!9Y(!P%@GbjPxV~A+IC^B_j#JNKZmgGLjIC^dtl&Jqf`;PeM>Kk`RpaBm^ZR3BgEDLQpc25R~*J
1Oq(@LCHu$P}0KA%_`#pp6rB42xiJoFw(OVjP&dTBRxAo$;eJH(z6qc^y~y9Jv%|k$WAcQvlEQ;>;xk{J3-0FPB7B56O8oi1S35=
!AQ?eP%^R;jP&dTBRxC8NY74CGO`nl^y~y9Jv+fj&rVP>vJ;H->;xk{JHbfLPEazk6O8oi1S35=LC7mRLCMHYcxx$5$q6$EbA?Fy
oZ)8>AN7Jf?3F4@42)|Ng<l1Y?U|g~W`L3<3LFmNso+{I24WSLp|u7sG91|j5)i9t5-h8oV<U_nlS7(gz$EU}f9P7sGxz)6bA@}c
%n`uO4J!i!g_SR^BL%3uHB$2x#M_HUyVw!<_Ltk>6A*Jn81ai;E~*qKvA71}MYVhEn*k2?Sd`cSq`ik#u=oK)A+h8)a2+XcWVaF5
xgt1cM^KcgZXd5NEJlO`S9?@vy-=>*4OF`APUMLK<gE8<w^38p-CuZo6jZwNQ=_wv<HW#)Q{}+1BVedizrkCqdQv8Pr#BdQ(i;@?
^acaJ^ag8x(i;ps=?w~cdV_%{y}`hf-eBNKZ&1+F8w~u?8?60FZ!qwrHyC)*8x-{P1_MuegMlZ#!N8N=prEHW7<kef3_R%#27c)c
+TPO}3_R%#27c)c*8Ze782F_(XnRj@Fz}=|7<kef3_R%#3VM2jfjCLqz2~%eu*4HgT7I;jDGPNtAnJ<rb^$RXvP5BsRIn2wz8nr1
gV78&5X09&Jq-m^rC`bFfX(X46rg~WFB?e)Dss#p_pxEF=J%=qA&=|w``C`u<?wTCHO|uf{`e$UM937NQc9+xgM*?%<>QE$1aNUW
xYA7VtBt{#WCFk1V@GUg_a}02b3_gph++F&KVD$TSNqYPcV7Gy*=yJ051no5TNqOTi~F2s1fWhq<g)`-@u^3u068kcH4HR#w*1*5
W83bB{?fA~%_a=?o!}A$PtAZy&hjnvuiz2-pVTZ##UPD!VW?N|==s0pEZ4upbkfsLZGXi1Co#*FJzPu#CLaMk4`ULuB#b}Ikecfr
0bM_T60-~t<H33%dat0X;ZI_gZwY$?kA(dsX89JLHxLhyHQ_8~nST>&-;;9)=vwlVnB`mOUBCz;p42SgLhK4+3?@Fj-fEU{vg@v{
&?wZrq-7=mS>_Y}#iVA5R5@z;VFEgMG|WZLawvuyi0-zu)IOZ_EJqxgf?pikq-Qx)t>@;hX`Rx1(U;G?%<9ep;&UOoHU_mYw9;Ze
Z;jrr?riN1HPF=oS}Y`{I3U=PJU|18NtgC<1nyRnISd@^*PI_GkJU#dLC^q-lI!;IQ?U?bDQ@lbD5UQVgdNVqGO!b_zOH@*5$S8H
H!2|N9p8?D=<jSsS^JR_rQi3CpixR@Dqw7GA5SU<)L5-t9~VW<A`(dq;16a$UBQ7cCM$3QYpP*?96=y*c0&btLaE(lAot%to;p=Y
*@SmM<U!0O4l30=KAu%f7|Z(g4e-!Y=w1O91s{ll5$2|#tANMY`j_yM^#{7FwgQ~<vBp{*APRMNL;*Vrv5ZCvsCIx*fB}@(_phI7
1WxDoG=qz<ymj>>E<!QUx;GG~Snn@Q09G&Sc>~d<W48G?d8_fMZGH}96WMTbkYZTb;RKWnSMaN1slR_bLzEOzEL4CrIno&)fbvge
*&OUypX6{*ZfBbV(uc0)a?lV%{P-y>{*~<=0~^6utvQG<t$h5@iB0$gNUUSQYXI$s-JeIyP8T}=4zeca?!VNv+7&!OZr1)NtY16z
I|!1ivoyH@LIuexFn}GBBE<?Sab^fZD`?1zG(UM(?KqYXfUHK2_X?s{ohjq1fI3vv9yD-e^n+jSp4krP=3vY1Ja10}u=)M%RHGpU
$v_OO#F#iB{dwK|+_)sr(6sigT$HnLK<ab(XlJ{je7wG+Qcd>bd7w-}KCywa;-@+NfiQ`)CUii23JU}S#6YEhw*sUAj*lmGE+iCw
^n~bDTdXXt8FQ2<eFFrn?bpW{Dt7PYx7X$F6?E}>0Tg6x2rn35d~B&DEnuT$=EvKpxVg!MchKTSs=Xz=r(v2Nb{oh5uBojp?Q!3T
`&v6b8tPsch;jbPFnI+yx#JlcxE560QG8TD4T?;VQ?PC9)qMa)!Z4Wqrw(+NoA<R?L{pU3zW{OrE`oZrJx0Mwl`R96=EVm#%7n!%
?!A!QMglqPqFUCX_m>e9)k=nk9}qVk6W_-#F+yg^69orOhUVQii&>COVc-r`@f&Z*Xs(M7^#lR0q$?YUwemu$&(uCiqrZVgR9^Mp
5mEVGbQ4jD(;_pS4Y5U+MRgqQS@Eq=I#E#^6pwDB<c*@j(vkd7BV@71+fHAkAmpzx`29>cd22f}Y-mOqco^2kWmnEF8O3^bySkN{
;@j=q6hgh?m^CiDZZx}*dODrN10qk%pWRyVN02XK1TEZ@15>h*r;-+{0;=Igmuq$b8#y|Kx`0NqPA<Z?MsQoDrj?Ocs%PY#pQpwf
LQ}wh4PoEx_(mE@C|C7Iu;T^E;-E$d;G@`tlPy2u;ynZzd6e2tdu{}!#{9W^uTM#p_$G=y1Kjap)3fGP!b)RLi47s|*exNWqIP<<
2>7m2P+LK-r>&ru(-ttQX)EZ(v=#JP+6sCpZ2_Z_wt`+rTS2d*t)Q3D7BH%4E9gbE6+AVxwY`_n7BDJkE9eEZ74-Vq3VQi$1-*K<
fKfbKL9d;ypqI{8&?{#P7=^PH^t#y!df99Ry=u0AQ8ZgYubHi&m&{hsD`wB&RTf(T`-JhWR|8o_a$PqAOaxi?Q$ei6W6C{N1uGRW
h(0!OWUZKD?I*Eu%f~M@(sMJsWCm>C#|>U~we0q{au267U;(&i=`8^)3b)*qn?ZbK>viuL3qSxXR^)yJIyY;^;R>h-$Tz=_V?l-~
3%v>0$l%V94FU1UDXZc?g->tIog)E_g^l-~=s1WHRC|V0ZLLJ!8HjhfVDTA1WG+TZJK|i^j_`BGI(CiE%->TMliYG2Pe9m27_{~R
5i%zk)$Sw1J-5~z^aAh#M!4hD-lHAg`y_L;qmmKrsANPtDjCs^LSE61N=CG!k`e8wWJEg(c||)a8PSePMzo`n5$!1C744{GL^~=O
(T+++w4;&{?I`3G?Wkl#J1QB`j!H(fqmWm$qmmKrsANPtDjCs^LSE61N=CG!k`e8wWJEg(c||)a8PSePMzrHhSTy1MKJ6IlZ7~Y*
bSOW}-rp|{@)hnlljw!fN0v++d+$yX3Av)KgjxRHgq#B&m5hi-A+L}}B_rlh$q0H>GNK-Zyuu!pJaLcOJ^~+=jL1hJuh2&&Blc0r
2!2#Dq92uv@JAu9_(vrp08+__fK)O<Acc$=NChJZQpt#dR5HRKg}mY*m5e}0B_k42$q0oM@`{C2(t{xt^k_&0BOFr6h=&yN3W!wF
g`Jg*SV`I2A2E>zo|s4lJtoq?FDBC3pO{DkPfVnO9usNciHS7u#6%i+Vj>mvm`DS^m`H1XVj>MZF_8wIm`DXZCepwY6KUXyi8S!U
L@MYpkp`ZaNCQtyq=8>dq_+2%NCQtyq=8>dq_saWkp_M-k=ov4A`Lt-kp`ZaNCQtyq=Ft3so;ryl=hXu6a~^d9EQc)Qg6j)64a=`
X5f*6p2A^}f<7;bihh8`4zQMxCCgyNbC@AC0;2mbEH(_BVWzJ8#}OB55~sCu@_0#ygP0bNyD+N&G%=RV&yDgECEE<JkyjSFj)IM#
B|il#;V`WI6zta(a^MZbuumxl0|!PpdB6s!s#g7FP*c6ukGB+)A-+O?glxYdw(Vd?FJbkojp;VpPd^8{Y|Fm;jh`&bHb3BGRknPA
T$SzqUQrS}Kkl2j$C?|^3MiRYH0}#PLBIC#zH24@`|xMZM%49j3W|GO`{K79iwbt~>=dXd6`Z5*D6$o==uYkDRhrRC+O?K2?I&s*
%kJQc|L$c|aFA*povk_8@z)=_gIKZ<Jm7#}&$1l`R_gbWuWNu!xzhZnVwkw~FAcDrbZQk|B0giZijICdh~eW7<WPX}X5BxIKybAd
e<T~L|5_bTus;6x0pb=BH+68vD3~!w3NB2_!*7ssu0&)yKxgu*{t$_#Kr_HWSZ7-XCka4bsbsvCf(>u;`T-EtX`4U9g4A8x{i+a4
s2Lw503ZAE(HBl)`&;qbIN28Ofs}8+#&@gU-+K73f*$@m#frUT*scAMVK?x|uq)^?>;@hgb_0(LyMafBUBHlGH}J@?8+c^c4LmaJ
3c3utfk%ejz$3$M;E`ch&}G;SJTmMC9vOB6j|{tlF2io%kzqIR$gmrDWY`sS8FmAY47-6xhFw9IVK?x|up4+}*bO`~><YRJyMafB
-2lQUhlG(Kc+P&ihWa6EeiE2+Nwg80dSTLB8WHmjTfg@57iEL3{RE)-(ijxxb~aUxo$=_%U0MXnGCVvMYilkPrG4E|c;F*Dj;z@l
_cJT_8i>nbofY89E#mD5SU!gRQVihXCJy6Id<9`n*E{w;bxH|-WXu!LGNPQHD(Bw|oyvAcl{ZR=H<lC%dQ|yI*)1ke2_Dz>9y~5!
1dl7|!Q%>g@VJ5=Jg%Szk1OcG;|hB4xPm8mT-$r_xPl%$E?@+YE9k-F3VQIkf+u)f+k5c1f*w4spa+jD=)vO(dhob{9y~5!1dl7|
!Q%>g@VJ5=Jg%Szk1OcG;|hB4xPl%$uAm2xE9k-F0!Hxo48mmGSxMRvF`~!1mdfujAR_D@!;r*|&+Q|0T-tl&xU~1cacS>y<I>*4
#-+VSjnC~PXk6NR%(%4oka2165#!R{1IDGj$BWPHBV1hCd$hQ;_h4~pe`3X@xrd5R?XO62Y43sJ(%$35rM-uVOM8zJm-ZecKDUn;
acS=%;?n+$5SP{-ATI4aK3v+L@bI~LM2Aaz4-S|19veQllfrmAR-~Pvu8f#H+uz$%*d#PuK@SaA&_lx&^w4kxJv3av2n|=zL&FvH
&~ODkG+aRs4Hqy%!xcQC;o9Cq!xi+<a0NXyTtN>F7tlk)wY`UiD|kY~wY`UiE9jx&3VLX`fDsz5pofMl=%L{XdT6+U9vUuSgoZ2l
g@$W$4-Hq)L&FvH&~ODkG<*hR#l~c{GzWx4ZGMh0wCkFy6=`3y7Q^MIhy~nQGWuM=w#JGx-CPP#?Yh>FBf=Cta@8e(#qsfRKqei3
o%<jlsTThwJWc!QpG?IEyWfWG3<@EE*YW`>ySAr4k&`_7_2W_HR>Q}qK^5Hf@N23E1@^8F5c2_X7zScaXN%b{HjD{I5P#qCd1Gt%
Pc>XqwSEA6Jp_;nKzWdgk<CFS9Qa4Z6tFEHJv~f>SWqCiW`Jr^_40EdgSr(T>%(+mj9&exC_1~RcS=B6QW<=Aux(WN-5f+eXy_6f
C=|Nz7j+S4cBDsAK`g$v!`rF2ux#E*E_O1nrF<N5q@<lc+%xC(!=DJ+*fC-H{ZVeA6(3(N!my}f;D80wCn%&ee_U=2gA}=NYmaBe
Ub2C>*u6HN<nWO;f|MK(!&ff9sEghD_VLCM@?CGEMgY+bKDl3E!NsqAbX-DJst?^UaN{%gn}}5%E>dp~+Z~^v17ehOb9V-8wI7=g
o>|+Ky&MN9*4N_$oT#$;R5m276?94Kw~;sHU%cAy^o#31{mcLHfB*OY@h|`BfBcvK_RGEa|NhJW^RNH%-z@Rs&vp<k7b9oOUp?8k
VasI(2d<QubPzM&8n!^JE9wEj@e-XY-tPp;UqVgWLV?!(_?tD#k3xHmzmE4FUFh9@5{jSRf%DIip@4C+Y$rOTrL4(O{^BGf{_{Wn
TcvC(dl)hMmxT<j7^RjCz$R0CX)(f;I2~%c@df<Hf4e9w8fG!0&q*lLinFBvh?$7*Kb3EpDi;d+{l|Z6f7x~}sb*f!EJn8;++E{C
V3m|Rj(_uI?I#W|0`0?o!{lnrt{1_JB>~GA>goJxd5INK;{fYVh=YR7OXYisVXY(}G6^N$KkK?PW8rxSkgLywh_^qnawM6Fszn0g
;UWloUikTTHr<I8J_9sL(8m=X31Zn>@#g;t>pTl_<pBqq?(sv2^Rqy2Ypmza1Th>(SEC?x<(}}kaBf7^sewVoo-6m}*@sAQW^Kqg
^>q@46CXIgbfT$pv@H1>Ph?@Z$-6kQ(x{>vT`C?(i-ms*!ml-sh}oH>yEx6?)E7SX1QqvASYv;-?fT2k^`2rY7sA2RfQ+At`{wz_
G@gLY!o5dFKT?w=7G(h%vcWA^mRt0mQ~)}%{T8c@mk|p<B&NeIMCO7#4Hl^}3C1k)cgs~#wo^9ZBoum!`zH2zOW}M<<sx^w$1gPm
Gk&ry8v-9OSjG+h+2g(ma*l=oS>t1?Nae&b;xCCG8+U=P_(%nl`e)znGBQWj%-G`y3IWGbA?!ZfWqbn(8jDpHTl*1zMP%Z}$q#Y`
$Z6qoy>M5=>x}k7oC;C&@j%(@i{Gr-Ov>U#Ws~?saw{yK_;wQTOqJ)jq!xe0#yIy-|FSQ%FrCFmPN9mpJx*}tH(i%lCLB1k4;+E~
QsYBpqauzt!a$Fctpzdv<1bNz4D9iH@fmOUbfP_mABxPJF@l86kkN2EeKy`NVolhZ@!j9KW-DVC<7|9i#7)PiADv*0PEiu%J_PpU
1j=u?W0xrw3@8$9If9gXKwz!>=WMvMDdiW>^-K>E)?4`#3kE#4)C&xdA5t7o<ZgT;8*4jyd5r$oL20xU2`#wk4&2=JeiJnVp$}?0
;}MH<S02<_vdT=@5oq?{nT=uXeo$9RJfAq@aDc`su6WFp8Lu2sDajH;7LM_YM;PB)iVN5HE1V|r$lLt{+lHFab<u5zreajf$GM~*
V2QybzMJD<%Wug?RWev9J|2>+;v9gM)&(*>xwUZQjuXS({X|xb-*Qs9BSs27;*}>-uk=af@Vs5AN4;j}%+Rhs7lSRuB=ck4evc$Z
uXc}|WNb0q-H#+XPmIod(k%saeq9G6Ge$tV)Eag;qa8PX9R!v%M!T5*;u;y$?)#2T+wMUPhXn0+4`KbxCSLqeyuTbC@7vCz9}Ayh
+jAyae;t8xUrU^>QMiNVyBlOR$e4{#%ZhK6vF`2%S;2LQNhuaqJHJ!!@8ybDM7}b!V{VVEcQ+t>3IVjgSqD7Z?_R*ny{`ALvgb^d
y<k7_C8NiLlKcJi?rsoE8o)iQ97~RM_tVI_r%WSsk0S@iyBF+v@-s)r^~@t0VV7B-gge^tlkw3<Cm;ZOqdZWIwM?e>2F!XtkCH`G
7WRS5vE&$dKaabdA0rEuI%&^7fC7EAZ#dBk-`$p7U|+Lr*S?Vu!28*<3*??96+(9OqGPqrz<A#@aZOpC<YcsA+o>#6MB(kR=vC9}
|N1Zg`9J^bfBn~g`#=Bne_?>}(ZtJ*6%PM4nK+p*6zjftD(h^qOe9|9NmNaaf<&ybv&=GQwliK}wlk<;6O%Q|(U@_l%NkF47w|SG
a>s2+0lq(RIlTM$<gQ-@n|dBuurvDRLWI|Po2%`@#ZDQS_hdg=oR}#L{^byh^F60e7H9Oe4f!u_@NIEUQ}o;9jCV>3D~|Zt=G^X2
hWz8%=$xkFx6wJxxNoC#nsMJo=X+v(+nm$X`nEau7zLO!PkQv*=8UNnPyKouGcTL-J?Fkn&iGdTQcCAG2VW-Vfw_fwh86HOIj70^
ZCS>=kLQv)S^|zMUD8MH{Ju=im|x;GGfC9h<UHd3&W*y)$82*RjAo=qt+UA)s}cMc7-h4`8Lt{kzoyy#GC3y;;carpx*n^R;s&$H
8PgxWll3+rUnXbSvwUv6{cE-?6?DsT{;8K`S+=YpjlRQdT25E>HZ7<7c-xlKjlXTn=pHPJ_E^cxwq<<vOnfnIh;8|P=x@_<dP{H9
GG<{Mj+hm*X?ZYC#-q6_KfO%Lsf!HTa_UlV+wx%GCT=0E+LvuP+mJ8gaxyw!w&iT4zHH0s8++N7F_jWD$kDTHNpU*n)4Zm)ZOPOU
9g+=;*|?1131!1t#kQPA!nbWXt*qX*<$I0xHZ7+`-P^QW<1VPheBvB<o0ii^|F$isx#4YFhS@@iY6L1~+j0gk+j5?NUKXK%VG+(t
=C?&S&2f`O_y#YFa9XdwEy8Jq|F#GP44d$b;o%}-GMCIRn{b+wUpC?7c6i%_lcVBo6HfE~%O-rgLf$sv)c!IF-!7H6NjUjtUMAt>
<#}6vGk9BmY0O{0;*4+0Zw4>R?;t)d46S{({4P#L_GlVlFUwEBu>9V((%bNx+lS%zABa^X=BK4eI7~kU!}$9TIZx7oS@^uIKOtfM
{f9Mcy0)B+X7lgA{rCU+pa0YU()ODk@-p|c*~EMMm?k2o+{?zBO}Q6%4+*o4_x23E!EEEbjK8;yHyMAkjW>+H$!{|me{c89Wc<Cn
Fq7@~a<)vS-`l4$c^luZleg(N*=v*O_p;X}%kMp9OqO4}GsF)T2ye@8GQZxY-(+RIO~1+I@izUYN%w8~P4oKO_M2^^m+d#3Auro6
Eb71LMdyt5Ht{CE$^<G>tK{Uh+4g%oT;8T%d~YnLqw|#6^qU+mZ`&_yq|9%*{R=PK@2s&#CCm5PCfjdv#Jp|4$=~v}{p!B36ead?
w*6u#%BARXiMugoemWKL`m<3OkCN2^b>n8EaB{f3jl#FX<!uwb+utT(%&>pS=38r>O~M(xOv1@^^S1mHbkmPaUiL8eReXdq=!P5_
heT;D+d3O^Gk6(tlh^2N$j#to$;BsfM|Tlg{<h>M@UrBtJu6_vq<GDi+?C^R%(`VZ<fa4OhTP<^dfR0acpGL{PSg}2J7)W90&n~4
x=jHzX=eLta*Dm}uj^bhTqXTOZ~N=IClpc%XW!oBMteK=VkQau0r7%!cJ9SU9Aoc^e1e#AlYeb8<%WOlWyrOAl0o=pHsoRmjen+S
p%`+r<L&L*yE44E-R{G;YcFOWvWboy*ItGkRY3nT11w_5vAgk?I;zKP$VI1a6co4>#wX_<b0Yagr#km4lWn}DD$c#z^RVV;KY91w
&bqgEZ}Qf?-Fr;!8`ACS-n*A9ch1G+-rEDPS#Rz=La))&GWTBGEAdR}iJ#nilNayp-g~?8-tN8IRdI)R&hEW4WtPtW-`so5t<fLc
zZZ{#z(sTKz5Raa-h27`x_$Q(w)<c2t-j5)|J`lYf4H0ak9JM};qK@^+ywoHd!4T>&1q5fG9~`;2IW88hs3AN_IZ9m@9oBaxUKjP
b`RgH=xL8IPECf*US%gx_Vvd8-LxI|nmFfOxA%73+ZQnHx=nj%@69#J9}tmuO!MR9x0@UtORh)|xKu~S%Re{mqU~9FJTB>!U9`!^
^4>*zTaGcsRf4$4q<TAkb}AO2tAnZe_O|UA?sKNP+Pv?!XY@f9U7Y+^?~S^*i!A2KSV3$V6Eazvdn_7Od^eb&C8H=#JRti$l%Zwx
Crlr9gwc`<aPi%f))7nVumWRQvzJ}`H8EnuA|=ar#21DD&mFe$C#E2rDcFGlC~cmOrrBntb_XjT;{0N&XSs9bs%F|%j5kI`z`?d#
e1{i960xK6w&IyzLUfitVY0J6I#VI#sHudq6HFeX4V^sR9oG~#bxXaVFn%}6G}nCM)Ba?<RI;&;1C!()a~6#Id4H1S9E;s{%;s{r
S8au|>}S0)HJJ&x++!4`z@M1bs4$C!m281V|3Er1Uml}OMO!T<`N{Gw_gHkK@%!EaE%#WI*)}tHSypvLKoW%k99Su@(K3Ggf428E
&2k*ck$>eG&qG*MWmZ;|bdv2#Cmr@MH&I3dKyU`TAV32@W@KaY-#6T|y30KZ{Rj|zV<SzUq)7+g>sK8W8R6j(;YHK#iV&FEu~uIv
%yf+J7*Dpr5iNazx71jzD68k)3qgnGIYNWKY0%`a3Fs03HgFdfvdsnarBZoUfd!5TPn=6>w7%ONQG<Bd0XU*CPDtP^LBX4VE<0uq
251dgOT|m~I4f6(7|=ZqTCF_SSyoPQ+L#O&pyg<*Iu9Hz35j$9&{h_IHn-qv+O&3sVc}#H1K@HN*z=eQ*jn;7p!=N4L0OVet#CP!
udi**=SPWL^C>HlE3kFX!iDIXPHl87&;-s2fbcim|2{D3noVu=IOxu33D7FM=2H<!MZAf?C?#5qgVCi3(VXT}8$3(JP=P7e?X{pU
`4j;7mI7tC1Kqc*y|aGCY+VMX16&IRaf})0zNHQ)X~0d*K#zYYd6b-O91#B$EM!jS5v9b38zB4DTrT2Bx*UqLO?+@$mC&OfHf?Ik
Htx|6hDs%X(N82@#dEoF>`tdbdE1HLp-ox%py%D|G<+r(L?HT^(dy~B-`K;Su$P*F?v7T>4$!3V5p4zIBJN*GKzBzNfVILqU~d`|
v+j-1AFxvUA6F?J`P7{eLfQm~dc)FA#zpb!K{xHPj@?V4g(OTnepy74{N1~k!W<t5dR&Bb$}?C^Bf}^lo1c3c*}c@zPSTO?r6Q)t
0OKEYPDjqmD3}DXYfbcg#y~I(OLGkhgC8Uxkt4I%9<F8S09;X+c1oTZ{ZzCHW<caD48Mn!?qJ-bpLuCn=hB@Ng24oICl${pCFqQc
!lRb>xIL1edIYYL83zy=HVBRbh-XkS?VEXckBhc-O}YLa7{yl`K%*L)CRn@o!UNP})#NBMfT(CiC(4|~IwZN#>zIKa6`{*+3kw|Z
Ft}N54~x*#;v|Dm0}1G^3kh#{RlEwgR>zr{+r&zo>xAICkg!jW35eo-4*xoL0TDe^LH|Jlx`)D$<|H|qFaQ)?#fkW6JwHPaQv!s?
K$UYtI*9Y`qI!8ysgl+cwD>I<=q_qT(bDuz^iT!r^>FtX(Z2P>&8QLumhPd@h~jKaxGM}tn({HzvlWHwxHwQU2;Z}1MO6Z3%zFmM
V6;vTm&#aAKzBr~YivZE1wVwTJDCVF)s_N`mM|I*pOy*h((5vemTH@rjT?YyX+ST07JwD(fh(1z+Az-eG-FnV`FRhPkiFv;pGHtJ
ol=5}!Wi`vaBxkgF<UWLmF?pRP!dYTXL}fh)f3Kh?Qv8cw+zrlMUbD>YCVp^c&SHZY)YAJ-9usdT>|K#=E#g(_%?3cLq*n}0j6$P
PT=gDb7={Hm#Rym<tD~g_-ju9z0?W<KdJ7zm%<dEN91_M@G*IV;w}R{!dfc<%9J+#q#j`vh_~$=0alA^Xn92Nr|0ADy+9yh7=D`v
k}vRGGls{dbGR<hel-gRdvJx8oJSOeT?EoA)C{i%5K0;7;ng-RnZ4}3i+{77ci%Ovk7yPRn0l@^m6B-Csk^S3kJ|u7SN#jR&5tI4
&Wq;_!?AlkD1s>V{YU<ifbP5EStX{GnI6K4M;O?6G!<ir@g0@jLk(jFx`ztqpE%p@pfDxp<G9=weux}N2D*dV_$R2iv%4XTrMxZr
R8kn@lLyjDe%^ghfuD1cXpe@F+CHKl1u?gwl@366DeZKQhKFrLv$xAl_n-$;s6U`Xg~D!YOIglD^~WkvT~#2G9+LtnYpWH1>(nrU
`&Rw_W}RNk@m^g&q+O5H(4|zaGBi^|s=QF^-li7R^0rC*gvC~xQc3Li2l#};I26|-TAf^FhXx3Z?LSGif~qcbNuX*4P5CE$t||PM
irLa&4j&WpeU4sF1rV;+6Ul@L_PP@vcuSaGPndOOu~n_1EOy~7J3*!8EVc=FmBluth)M!`%(IeNR~FkU3d&-uNJUxfiDBl7&0k4e
s6`7Ut6d+%X7YhSt|@Ait#&!J>J(LuC}g#Xc7&|9wk;*Atx_XowaJ1^@MyY5A*;=;C|PaNBPFX<38`eY)tgLHsp=*rt4-QI_jm_<
dIE&SHU*Wk*j5EI-KL7Ml*M-7%3@o;p9wt;I9O~e%qd;%KzBHWg*kQcN>@7|bhW8Am1A~5IA)V`D$VPF(7aZ8-1;><alWGg!l~Mi
+5>fr1orbtJ;M0ox2z{1+&U(Wr}Gu7#US_FPC(hP9_#}Eo_HjMH39MBhS@|6)K0*R4*kd<PC&f1cqB`1A{`=y+Tf<n0EotQ&gUGk
Jxt|%4o<(-@eD-vJA*n+KsXH~9!og`k<Aa|`53ca+xg!Y458)QeF9pTW`r>rsEGH#1f2m)Zw=!<0}CSOa{A@rcQLK1u4e!v8L`6c
1mH%W&JUzP?X{j%%L4*z49&^s3r5?;@BRQ#_Gz{!Ae`NZ)nEx&<1W~kkDdTbQrgZB<RHEia8rCO#J7vDg=BU>NM`Ga7HZhf4{A86
wGTcw0SBL()Y=CLdsE--GHzi{6ClEG(|6w#ehagil-~#Qn1F+MOp@?}7fisx3ns1jLFOgkAoD&>MSk#Ut|C7;Ek8dvt()p{KflsS
NnCy<aMHODI9YUlrAizSs^o^~+|RG<!-_B$K_auZBcV^{x1{Jt>g?x7>YNql3<l$4oJHzKu9~&zM+W$@TJ${y{3tcL<$osU(fm(C
KFj~KN6+#<34t~Lv*_FMKMn9r;G{W(CWe-!SZ1g_P?{OKz*)7@Di+byFfR7+xe>FI=atmZ)yI+=Qi*_3id}4Y<c3yYm)y|G$tFwI
ny%)CE`^m8&;dyStrDv#paYTuS|wI<JqJ|ME2UVK;p#DL0;_zcme1pP)>gOlV<Mrb2n|}v=M@8m*frwkSh~u!26_yV8<Hu`W43cH
cEg}iKMp64@#dqSub4BBV$Yh-<2zfhF~-kPNx@X!y5{qW`FeByINP(nzASy7ij}R{Hjthg+&K2`4e8IVT#7V~eGammvp7)tL?=IQ
xYFvB&L<?23;D2gUPmraS@JpJB5c_5^YU!O<{s{q_VX~@W$II;?Hsu#gYcx)o=~coOFnKhw(8}N6B$X|QbYQ-;uv#Tv9BYabGyu(
OgS>*5woC|{A(MhW1}@BpI<U)J=W~j&Lz1u(Sl}k4oEg<q6L)_IUrJ^M+E2&fJMfTucS;D{m&zk^+V2}@*g{ww9qB)BJ%l2?YoG4
vMBzl@^Ml8O|?9tLsSP~G^&5NEu*(&^$<pAu4?Cp{Ks?=F2`4(Q#CV(z^PzDl3qVo^^XcEO#NdD3swJ^kV4fz4qVkgsYT#W|0Lj0
|G4r(n+hB_)IX`);E?|$;L!hUonXP_{FDYcplOhZH6#o2^F#e(jSh$Q$Bqx>k83+_H%1)Vp9CD*AJ=wBT9$w#Epu&$HD4$o+Mm>w
acF-MaLw>s^C1~t0;Ipg#2_O6Nx&igNgW|avX}r7|ENwxwLf~U(jRXv5$TTuy`Y83>@FZtO^^fHrJ~9bRRwwbis*teaM1;sv_ukH
Ki57ORhEb<C;^8mD0R*ps-OfMsvy^*Sg(x%NABz*6;TBx;7|p*Nac_PJ<`r2;uXox6L4hbsR8KF1(|q7WI=vz4MU<`QB{zgt1QSm
j8qn601NK%0H-u3$n-)Am|jTbE~XbUK=ne_-lTe=TYXO=gE6^~o~v5O`lM7XWPr+rR0U&lAq7k>WGz?Scd;t%fC`3GA7g@{1Y89}
CXi9VkOLwZ@_sK-3_a2arem8#G30<KhP-u56hjV(V#uU3stmGoRR-PcLNh>>L8_cFWspf~R2ifVZ7Kk=a}@yHY;-d~1wbO4aRHD4
Dge6KGnarv=cCFQmHFtos(fxX-x;7{9u?1+XvY9m?cD0)Gf~Z<+A-yfs&fobb&g4AOoXF=if~L+BO)9-R}qdXXFf)2<H{KZEi;(?
$Fw$|rKvIP%yGVlAWNMelg=1$OFN@d7(c%dkB>A+D&S(6Lp-ww0jM?jxoTllJR^!1JyyZXsR2_Cc2e`j*Z=zOzyFtCZomApU`cL#
*O3#w`f|YNiMVgjZo`-48P}Q4*f3@QdI<;glwtG)TJI|I^VYdbZcK^L&43xC%n(6jc;tu_F<NZygKpy|t=Pr;P#PRg-0^+r*c@L=
o5N+qBa8%d2oExn>Wn-C{(Er%wM)!GiKKnzf{_tl4bH(R#Tybvfw>Iv&JQz|kb<6?a8Yg;rx3Oh??o$p=va;Sc!q!p?P1)zvi89f
s0L2lYW)m@EigQsoav0o)!6%ve7s?O$Iv;`_?yF{L-368!*MOt+J}+FpN}nt3^OV5Df2$(7OT@nzM&L-R9XO2DJ0<tNaAf>V4ibl
S-HV%#vKSnN4V30(@f9;xNe9r0%#ziV4(@9D68Qo_i1Di1y^ikMJR<dk%QhacmflxH+YA5A|Tfr)j|=#AO(ut2v_lfXVB{~Sn#@l
v3<Z*g=LBC`hYa4JDGSKwc?)Jr%sGm3?BXsei=?ZF5I2o#okbu-wgJ8tNXk$?0Cc_N3RmUtap{5(uSoZk+e)Sr|^1XA31?7WO#k>
Dh-IPhd%li&x@q*1nY?3yL9<0SZQP=@n19y8HulD+GkE|5gsk!_aZ~)>iRPF5w}=|7k)ba3s?bI-;3yI#J0bQCcqs|ec}Wx1LDnz
HE!$+pE?g+IJG0*li?X{Y#(C_9t1z&p}+tl9vth^`RRCenE3G!9|a`BJno&g1<R_~X$u1wTI<7U3I}Nq*iBey0Ab1;TUNOVC*H#N
FJJ)?ti+W@V8ikZtW=7Z1XD#8YDbWWB4fd3^a75*Aqi`wx>5bddV&B}u07xzZvbo~E^vNHNL?ptW&+qaMPuu}azQZ#;on1rb%aF?
V7PE?#KpgYYK*@I#onR+8Ihfl(hXlw;kP)}rwgYFn2i~}14L1z9TaE9+Z>Tf0~J!?ox(u+v|*IyW_BEN*31M+)YKb;CoV%D<D4aH
cr9E^@#3!_pX%J#EAekD+z31%o2Ya`!`M|&BiWAuDR70ai2$@xvW3Vr^78P#4;5w>FCVYhLe{uo*B%9Wk!6nb13d^V(8W}m--I%K
muwB#1{{$eq-_P_a87Hheeo1(rL@cuxeL$3AuI#l_Dah{7&fu&5U+8(%Nz^{stdaa_g3Zj<l)cI+uV>Eho9RE4-HNgzLz!|?-Kuu
xaA7o$feK!i<lDBJc|inND35KGmSZ3&9OHz$6pb5dpyE$Qdmg~(wG4BXxOLr5N}+hb32X8dP41Y=1eP}X7YCdfVl;SNo8VWv~6a`
a73dm5&^vQGtD3R+;x|jg$u+>Khyl<et_qS-xsgT6i%m6f*9U#;h0Sn2`2O*qm0J)A_DHEi_)N6!%kqT86${U`K%BqP-?QJ^SEo{
PUMCd)ZIW0@u~;_%D4gVePraAIJEK^lK7AB9|e$^FB0;PK86q4wk;lZ01>oC__el9=40zz`0;iEu>CpSAM|_U-HQjhk+lzF>7Kvw
)td)C+X|*=1O4R33wGwl6^GG9@Z<xunlphFyT;?)ZhTWC|ErYAacM1H?R3s?1)FKx1OX?Of9-<=!8ha8MiCM{%;Q>jVcm+wR;vTx
H6lJlbk7F#1>#C7?jQ!jt$=3l1kC7}#@mh7^eJ9lcz&2r!4@*MtTzaJ`(+LyB)r*%Xt6OUsUz>rnekJ+7?`o2fEg9AaqW|wA_5wj
2}W)N7O|oDlL16rTU#)JFD|MD`=AQNdnh`F6^tifLGBcees6zYQ39o^5Bc+o_4OH8xM@7zZxnJPkc&q+Qtk(VWV~191Vqw`<;{f+
^LW?zeb0!x!js0UaROHS*(fhJ7B%8!;P=Gn3d-KafyUr!;xnXQ8^#S^Q)6t!ZR!c&w&n0(;lI#(AEE8odjC6$=MfQ&`FulcSuiAP
!{XI0$!tALiWecBBTPb6hc4-OSx`)YeSjqDGP%<^Hk7U#`}7CwM+<9QSh7M?3aQ}<h;V4Z=AB+RA2GeRP?;D3&WND;1W*-?)kWy-
M;kpZB<8i)9E?F<eh!vqfToCkIbH*BRSTmJhW{r3(kAq`!(FeSm{Ad9z!0ATGbRmSz<}I-VP`+MEl%xNc$=3kZnFeHxyyH|clL)b
nyK$ycsVbXUFiy}{c?_^3!VK7KKWeduAwX-OC!WR0Sh!;5#>HCc%M;6+<L40y2V$)@6>>qgTeZLfU9EYvDM0Z3cSy90%qK*pzoGO
HhA9frEa)G;v(c%k$?t5o%$}^EklpeHhAl}SwP8VApHD>9b^v+E}eJ<Xg3?Y<2ZuabYL%KjS+bUfLn*xUoSwRtQQAoprM9@XN&77
{?K*UC4dVE6Z{Sbkj!E4^vc$LRv5=+uQOFF|En2@w>DxttQlW$ft9fbmE+hKrf-<ckb!XQSj8OxF0j(0&5^lF9YB<wfElVQRO@-O
MHsO5(oy^s;RNgH9H|IbyYXs+!hP==pRl)%`@9ptYZNooc;}VCTdy1ysP4HxJ^^cF%;+Y^5ETx(DZOx1uvZfO=NSMU&uzH84&$ol
_u3=*u<<Pe;eQIY#B;~-)OpHYIEn}WV*WD#XUfIdybTBNY`t(4?<Ln-<@458rPYxeE|<$}*@hw{mRcFWP#Via0iX)B?AuisG<VU@
35ctAx@;`Q_>r+UjWak#c98)F$1^q!@$!UxYwLxk0zD5(ycxg(q>(Gsun2I(7N)%dg`INTm1aQW?)b`;hqyc|sDfUBija1pu+xF=
D!6|bmuKXI+hwTkfYscvs0^So#f7lAJR`X7hJye#Jot>o+zv26t=t-n%X3=y(NH}OEhv?ofQUmQJ4Rt094<oOsaLHc-bCn-0mhqP
)gM+|pA)#~y~%x<5vXh#V7v(#a{#zOOYOG9c(V+Y3^~AnbFL6j4=f$kHtyZ;70b=TtWH4067jK64~HIPDGXg%09#QTm@~i_a>1I*
4R>fHxdW@oJyeXiamxTh#jy*hhi82`V(BF?)Goj`o&d1a1J&CN+!B(`y*RdD)#aK2Mt+qlW?ZBVdb6ch$EJ!$`T<}8vD{D<kLQK}
_EI;Su-AI{0Dwu|abZ7fxJZ}Q)3lKR9=^ck3~&P=S_^QI#*4jAB7;w#FxWH$pwAY>eh(Wi()en+`SduhY*4yq0BK=i<vniFaKB}}
mf)tsiHi<Qls;lJ;D(#DVm0}?m*5IGt1$z-9#CHn0G#={Fl!zew8dqI=@1!cT$zBncwD6gyzF)<&$SJLs03glD^xic(6EBKUZ<`-
?l%Xf2AzO~8}c4D+@xjh*(S<%5P*&lt{cE`E<#&Ozu-*@4r1NwdEo@&O?}vKVMe-ND4az5KZpaA{T<+4Q{gK&T$ls0xqUJ~WZVTb
%n69EwZv@+F0-Qkw2>-Xc-Ktp^Z_7(KrFmOoqNEOX6A|tAXr$mjU)gZP-VFiBqAiRz5EwXH=c7nonxJBuUYfLj1RkB%YqxrL<TTq
i~xxpKe#W)?mt%&H^|}6z!Gs#LwC}En+n3h*2{%p%@+O&18@gXiU1&P%w=SV4kb9o)z%N3;|}Um4=O4w&>ipf#StojIRoTdHfS>f
Xdt^IH|qsP6mPL8I|00d!s+4D^2!|e4XwO_#$HIb;~B{d|8?A#@MYs(b&Ts631R|x|LpP$+?VrIhD$kenznITG7zuMGL%Z&z<n8c
3MEmPmbQZSu4e$zL*a8`7P>NjW1$jsE1#1AAVVi6CjlS}g~q7^@!||iFUc#wYlh2|K?FTRNO_rH5W&Dg`_OY-Uc=fbIN)uGP-ZV|
#$D2A9tPkp0o90VIg-$=T*eoy*t9yO^FqE8@|-x2-!>Lz_b7Nm1;rVW8Hn&0VkA@+kcOfwbFYLVIbf~a00!>;oHu1$-{W2(ol5I<
N&_&>duqLvpEqThIrMyB?PPAOJ||!+OV@;qyeU!P*lVXS8}|4cfY=cf9gFC=DGRe{HgZNDgRSN#09#gBvqQ9rNqoyb^B{aIw$1xF
UH{l??r}|m+pO1OYh=w!2H@Zu79FGRjcXDjjb3e?K=;qv8Hm&%?s(SL<C=tyzxFz8IPx&3^$fs~_aZZ|$-2;PkQ;=Hz$)Go5Rt?H
ZRW^w4m8nquiRD?My3ofX$bGg3AVT<E8BrNC1HTxW6J=t1`P0E*&Wwp+4{$2HjjCP8Gy^)T4nntugSPGw@b0NAg@V4r`oX;9Y8!d
#73=8P=E{WQ#TAinva4C=lkQH97$lK47@@eI_7g+fZ?<!&a6P&>P%*DLbMN(gkPWm-P5w{9{+Lpina8*aeR4Y<{x1I{cLzO0=PZV
0MiS~Gy4D9ngGbyD|kpuGT`Mo_c96fW>}k=&l%C<B0=#x@_MY&UHfze2-#7?H~}PC_$zpQc29v|8+`}djN<3v9a+o5LyQ|4%?7>a
rWP^`XCORLh5Q+!+_)K+zKf>QvS6tl@bdLX4rMqMvA-NpV?vnDMwAn7<=*gL4dhp)Bu;Cw;R#y=%LQ|It+EOp82M!JIw>0fA|`9>
`mPugij~)?j;;kxtD|crlRPjKQ}G>4tR%HgXCoOvH$>bA6D~pQd<P$8g?F-^n1;LN!n+g{t@IwhJN)6?H{(d{y|ALPc0x*P?^Yg^
+Pf72wf1hcKCQhMSbb@1WYW^RmGrdsZlyb|y<6!{YwuRN)7rZg>9qE4RXVM`R~Cao=T2UGxAL7-(yd6RrFREz{RdKdx3Zp;#{FDs
<NlMRHtv8F$F0<;#c}`Zq&V)+LyF_}1hqJB&-_{(mny23#_gMv(s)InyiQy9-%=X)@~xD{z2GaQ@d^qK{o>TqNNL<_%2FElDzuiy
#gwfwp6c9E07pR&T`SY$CG(>)ZbkN^GVWD*sf>FaUn=9_<Jjvr^RJN7xJv@0G;Yp7OXH?4kkYuh6)ldNfI*7mh1Fw@eemMAc`hxE
7X+*ogK!ovj+>}LisPoj(BimxO(~9>m_v)>6W^lv9qa7Hanprpaojw%7ROCuqQ!9&rD$<nF9ofQr}JxR++;6W8b{nv(4Kbf!Mgw=
pwW`~#5Zgnn51gS+%7OJnL8jQbHobZPx)xIWUgu-t(YTx8Bx$fP$d;}KbMNR-L_gWXRH<GyP?xuE9M!vR?JPZq!n{jIBCJ$LIACp
XJD_Gn}kX$<{7wD%o!#})H`B6j+V?#q@^`;2c%}ss2(jITm>yPa|5(yZjq1H%rkJUnU8chOIOos(L4j!qPeNlv}n#`3Y8BITbH7_
15z|M1)LVm9gw2Ag?w5xcR-5fBi-HFRVG>+&%m`dZc09_jc4Fm8%G^#fJnTh+PDEy8#fi9mcTOrVln;>He1AZ6Sp$AAs$6=KR=4#
7Bp)S+ySYAXW&`}H<6@PyB#2*Ix=#F)1DW&_P!MyBNedU-~_}~TA>DZg=Xh2r?E^W0l4qOYm9SovFF;w_6u%+3_y$ue(ix_6bL4k
iWhz{!^ZLV4xpBauhsRW^i%Q14q0f*OfD`1RK8qjdem`G0OVV&^XL;{_un+5qUgsA%{TN%xMEexbP3>Xj2z<(T&r>RJCNE&sI;Db
xt6i)uh4=~1}+67ds1U}JZ-2Y14n7bz6>pCB!H|I7S5R*nC&}}?xFbV=SS(l5=~|4Pr!wxH;M8=d!LRQ8v4i4wa!8%pUy8-GUI@_
T1M8*g>5|nxQgR%GnKVcrv|VyBO<`avNOO3K5{mpD7=;Wv-6&~A<__?_{7v=#*iO96}rsS=2H(_;~&ju;6gLG)Ey0hao2;?OaQ6y
h_Z2m#gAH{O3mbk1B^V&!V!^Zhu@Ymw8VNS;H<~T%prMPw|_$Ir7^<8q~uC?=$)*DhsGjGcvz%mgopDQLU>q6s)UEe&&GIY?5>Q5
<qgJoXl7!Jho(iwcxdKjjE5w5LU^daSosdiT$S&zjM)ee&B~4NP!+Bc9wxR`!o#GqN_d#wRS6GMuPWhTno}h_Oj@eMhABS{P{pP&
9;UKX#>3Q<(rjP~NNqMS+2YY{U`j*nHZXmlP%0_|R7OSRdrGL7N>2$D6XPkNqM|$HQ%qc^e2S^)lut3S+?7u;L7Xxw8MrViriW8T
B?DJR#q@B>sAS;EsF)y5i4zBeIWa+;@*oZzJctS6l)T8mmAo)PoH7Uw91Mc#;WSxyK$3OS!)ZR7flEGXayU)L4A6AU<ZzlWI6${j
&@XFhIFqO*;LxZVAR1NG$%%l}j%k5t2W_sBQ$45yEG=P1?C2^v7WWru`AY)uZG%F<Drl9-u~rYY!?q?s^q?k_Q`x5jhwRg2auUk>
xyV6HCbxk&iMVTEtm{C;!0|d4*U4?&Y!<wE83?lp&jcNr>f|<%7x8HD9yuTaQq#%xDt9R>zNG{}Ocg0i63VHv)D?7^k(f}9@gO%*
pMh}Q8>Xt5PL37rC5*P5fd*mKkacpRI6VPia2p!+OeZI4&k49_R9z>>>lPgs?F?Yz+KBl|rjz4U828jkK-aIrnTwlDC)ckw1W~7R
Y>jIeeq%B@R-z}ckY@nH8{wT@CMP1*1TdE#(KzigxkIFy&iRV>l{Ti56On2HkOX1o?wnL|he-8w9?pWffs5q&1+cAUJp=KSD`qUX
NRC%S!zS@FaM7u{NUrnO3#Jn!;LxeMNKO*q1YG5)u8|YfX#(hW%8D_urjcU<GkDAS3|v&Fu8|XQ=?S=qOI;%;8qyQ63`iuhcuq8=
31GT8ajcPP<U~Vy0xlX-*T|_NGy~x#>RBY$8B+9IpMk3))YNl*Cd$NjAOlxLsHx{v_?dyL@YB?Ds_)D|c(;{uCl$|$it_|qRGcoJ
6BXwPxKJLZpA)TSK1T*L^<B^+pKD!|GmP^YxJWf!KgR{7o#gfNL#gTVIbl^!z(tVh`Z>{Eo`4q4bl{(%`nk>@P6fh;3|xeluAdW1
=LB3R9aGSWyfU9dTr!awPz7BlA~AC(1FEi61)Yf~4LC%Us-H8pqyhAib*))Hx6&1^<C@P^EvfQ323is6kL3&;YDv-0;s1@Gi;5#V
7p<hI=UftLfJ!0{{hSLQ{Tvqo8FiJ<LE;#<-axfc2CmvimCucg*ua)=XW*)RRQ;Su95Zm0II4cml#Cg;Dj8KjXG%r~;2!6V?jr+N
jiU+cRLkhVp=DHIooX5FT(pcPtTV}?0o1-%Dv?ZBH;|cG`twM@p;=U6ok<fDa7YtXSZC5i15}!*!a7qR8o+AFQmF$}VckflMunao
gB-xL^D)WlOlg>aLuqJwJ5?Gc;7}T>tj+|522dGZxys0Nbv=%YV0t<OhoDe(b*39MKy`zvtTWx9N$ylPXp%dX2PPogU0m5~lGZUU
13!~BcRenfX`m*pQz4)OA_O#Toyz_E9NvX5pG)iDL@*j`$pB-l_-aem+_8wVR({w7U?y^D9BGZKb!G_Sy1oP)x;|X34N9M^>l5J0
aPPCWe{nF4lGIcQG^`bB=b1EDz!>C){}J)zvJ=G-^$n;{9l80~`QULbeR9S%1s~5dW0=(9ci5zta2%+&v#s9;x=5YW=e9)XhLL`Z
Q$eMoipX^=Qnfy4%kwN0UOMXshMp9R;(Orqp!hT9KG95Oo2c-_MwndgRvMd(9w7~hF3*-GjF>n`2Z>N9FzmddilVMB{=NnYi*c}P
!_-pjGAv*jyC4g9ECC(zadR{Wq8z-rOVSzngbW?FVUsX~^ut=H0p)qj^iz3|54I2)kdLX*!4{-J!>jUl=wJ(Smu>Eo3v{*wxw?4h
RAJ}{2^-3A@Pwq=Bh+SAqVg6Snjj(;ADW=k9r$|3gTnhQQygT@fzE1BV%~-_Fr-~44pp@g3ltEB+rcNYNeVVMKqn?3PK2XemNXc_
#sld51AM6?Rte-W2SVrDFoV8aCf?2Bx(wy{jZD>Z5nqu1hcX&-UVGmf3s|Wczc(ols7g8@69`ZkK+r?ony4)Nyf-h00Z(2rFuv9R
x{rwy^kJ}=Bi_1}qCo_RJlX-B9H1oz)lzt)zRV7wQg8qrWFrFXm~9BH4SVe&Omn4}IDALke(lnue?8a90a{^L=sP0#-!h;h1rT;2
?n(@@o$EjWtuG+osSFdw1h54GY~S9BUoa)N?E?i68q66`m53G?Y|?-MNNrm9<*gSO;&D_C6cF`@oil@p1anS>2R3hE-P`8p!Z@?M
P$0S5c48S3?y@Gp^eIwaAmbdD)KD{^lL@qpu+h_OxO5VrjPrn@igUj~n2i)vzlsCKIMXlA*tV54Fb=>EP20-N4q;wvJQwaR?3qf%
yx0UB(+|88U%6-pj<E>diLYF=16O4Zd~)0}tz;(Jf$oS}-75)Us=PXliFV+amavlMm@(P3Q`F&z`gy}#SIqHD47CF?MZr4mm7+!n
6$#AJnP{1#;J`sqdtE^1D3G4OnCaRnY8VR!2iUocQ84x&vn=7y@aGxHuVWM(ppOdE*%HYwV-$Gl4A_O|3^ghHAzT;P8XcqHz`;<H
vWH}cU($7sg7fmqPaB~8v=Q?%E&=>IS6j|WpyfP!?~@wF+`TTt51cdy4LxA}&-whyLgT8yMl(LYuC{?XB2(kSLK_7x+OPx&3vCp*
ve5MMSnW9aB!dJ9+3ZaBAu}VP9X8Pi%`4gLfQ%n-LYvXj!p3X5ZH5+o{6M5m5%r9no*t1h&WUVx;Lx~{p57M@IoBLsINqSXdrXH6
IB?~f69;{a66joW7(E{dxn{n{8Gx6<{?73c>R8UD$^RFa<M@g=UR;{|6L9G965mT-1hIVvj+Xtz_ugcP>5JlR7<axGi?7xTLk!LH
yz{y>GKs6U4{DPw14jpbB6e?5!P;nV#I8}n%HV3Fy#e5er=j;J(@9QU`O{;jzKz=f22GVb87bVl_Zw+TJ$xi2-6fI4cCMZCM%5Y@
tbmfibe@&{4c;NIoUGBo2GCLAHU}pQ_c_;PZ;)TGN@GpuLI)coE1mGp)G8YcZyQgaU-#DAHp2ija8+7%616Rya_pS10n*kkG^$g+
dJYDo_W9*3T+Sy}_j<ff<VM|iCs4so=Eijg4&i4aP?hdA0B#7e&xJs(FwxBS8lWxeN}%>2YUx6E1C;NDFQ2f)V4vb0K?+y-I-q>7
QK-uI8bB9Sr#?cwp!TsZ%wrf8mq*Ef62VHLS}(c*2N6u)KQnUmUUUQE^EIsFs);~71hk1*Rl3)RRYXhJWO@RW2gVlGl^sytSFY#q
PFO@Vb@nt|e^+fO3+w<ZSj)Jz#GW!H3J1ZV;|2%|O!{=$)~?=V>Q?$fVgsamocw8nisixrPYuJz5<oW;d1+1jsdkAwK;?g}7(P$_
v~3JcoE|pdP$4H`Re4|oq#YbLRU1ijOg+e1JDF{Oc6~FLkNbYP(7@<9%IA!6W>W8LFGIUb%`C71$^yq*8E?&4=Q9iZk^SA?p{?Yq
=#sTh$vI+a4ZGb|eNe<EGB%1>hbx;hSgB9zdDbz;CiT79!fXx6+No?UyQ<Gs!cs|P*8m@CTbBSIqFPq~UrA^iMyn*W0|yE1KSxMt
8^Wt3v`qlMDp>6g)7D?5Zmq*to0pY=_9kLsplvv`GSIiiO#57F?SNGiuufO1XNOMySVyb%%nAeTO|!y4dk?HOiCQD7Hi_DV0PU}|
j!fyJw1!OKlfA)G2xV`u)b2-XmpqyrwOLYH8LcH!I~J|S(Haw1tkGCbOtW_^TK}OoCTg3Z^&eU{q4pnY)1b8(T5q6s6AIPrO@r0~
sJ(&O>1Tj;`f1OGlFi-%C}gt(LN>Dp5LY&yu9C_Q2&wE%fI=QSAmlNd{h&&OA6obxuiW40z?CGnCNiaJ9T2Y8n#h!^bpWerQRUpG
6A-U(9XXmZ0dbRKyGltw_>+oQYFtkM-nMW!+X;x{2<<rXP=SKJ@i4@42EsQ&ah88nMbWcO*hH3r_`^T&&*N){G(R;<MvjD?y~F8o
p!yb0sI=2L+%>Ay2>`JZ`5#z<3`F!8Z)nS(X<^l>a*<{NYJA67igg0Q{=*+H`H4gLfJAYgP5^h?bJ1@C;E8H(9_9b2^E_<Z30Uyz
EL-}+AqhgW>8X)1fQT&6M4XRTjHE&0;{bG1HIlS)IuEx3VgBhHonw@_I50(Cj!dbIC*aEEJD@zf0m8GV-6aRrodBV_t*=vAVh4mJ
w!TiKY8^PJTJP%=f;9mL!RmdT!iy&0;6<&mQ^dCU{K9g2U#BpT2{;%?@9Y#QsskcL_14aVx=ZH=b?2R(!nh^iVBEatQ`oQsT<273
2dC0e`TW90nGQplp9CDtkF{|s&60qFW-)b$@*S=xQO3jCIF&+hKqv(3?>v%qKR%Lm=!MWq%3bT404Lx`fHBKzi9aXq)v}JBZJx0s
;rw#OJ2xOCO|!c)0(vOEmk7?j9MM+>6ByEvE=O`6_c0x-k93_LN!-n$S#0_pHf~Y(R#Cj`Tq}}<KKK<FZL#JoP9t^OCWSAp)(GRK
)XAwinPqXhHpTifbq|TPUs^MzWO25dLbEu^BW4WB*({5rejwfwJ`u^{tN?ywaX!OcvN#`#eq?dhizV5YpG)?&Uf+?)g+UHTTDCI#
+It{1%W^;_6Rk{}v8Xd?a2%MKF+fst0$48D%9?-(k0;RK>wE%0T5^$a1{P#~@z@fuAWd(ib}}%BCvC0P6R`5GYZ-{phVEo6C!j^-
hLze0*sv=XoyF4$K=VkCZ4wYpEuzf)5ILg(EBV$lfa+Xh(31c>^JUEEVcGGvp=106w8COmI-f8J3{Ak(3BagJtS&wQ3;gSL`b^wn
P$6qN0r7bdBb@(>m0!}3KNVclu*CZ~o&Ze1WZzmk-w?cQr{6tu&t+ti+X=u@qY?X_9cXyx>cWZl3BVdxY@Iy;d%|tUnqN8~`K2{5
YKrH8q<GfAcw};Ze8_#QebE{~4G>w6wJ%x&r~#T2UZSDdRXTPqA{}d9RFRGY+84^DIuj=3`iz$hTpL5Rc~Mn54jd|-^$1J7FVxPD
Eg_~|u!!FPQSVUHFmIh>Q}vDmqTaF2MOE)OU|EH<E}DABdKy)|W37ue!N!0?z2iy<QST(+Q15K)*pH~AU(u4%IB=vi-n%I3odjIe
I~zOv<8EYKP}DmKIMh4dx+v<M1RUxesx2Z_DbxcT>Ya3csCT?`QS!0`9C_Jh+GJ7hBtRNWO`f3*rVd=yJ1*Oh{!%|bQbKQB)c#Tj
4)xBaq@ebf=JRWRsr4;Na+v_>FQsTN{=D8sdR6b3`a{(_rv6a%jsv3Jv93i`?>KO%cT^Rk&860wsHz?Zq`A~&Au8)};E?rrZ=%S0
91vNL_a=(0Cjm!NZAuc!sr~#A^|-=BL_G;OL_OY|D59PO9BI2ZCra9W0xqH+*QAK3Cjp15$2BRU>PdjAccj<Q8b$S7+d-+#3oA@Z
Jrba*9#y26tj7SA^{67nWIYCGN2n@NOx9z7%6deqVyYfJztR}iYiLcMa&E1is#7sVj{&Oak!C{^^ys<jc~rh)dL9F$=hJ!(WmH%K
r0dfZEGp=6$;%<=u~tLX?KmL19qTAm-HrpI+cC|H>2?xu-E5(v7uDye7DnYcB8E|MjvQ;FrgRgUX2;G|vm=rh*X9@?;vDHEba{?8
8Ja-H6fdg7F+g=V+D&LW90OE`qly=k+Zdp78|@}Exs3rTw=u<wscIBZRgHENns~+l5znX;=B7qQn<Y*1@^K;==_Sk}nFA1&jP(*`
HOv9rRKu9)MVkz7ie9wC(STz!f;AJmv_%1xworvRa$2t|SPYO&2i{Dmos0&kgvB&3*0896ZYaQ27{9$_LCSId#qYlO{{6e3U%h<}
3CjQd;oaLW{^^UqeD(I>;j1rxc=yx$m#@D1;-BLG$7ap=o!@`+?N?v?ZioN)Jnpa#*XiZA;j^AUe=#qwA~bn{a{U^y_lzxn%kyvR
{BndrZ!ec`+sg<aUR7K;4ZV7(|6hLS_s{>p-&ptm{oSh{|M>2k{!9MP|Ngg!pI^QF@!k7}@87-ouQ#vXzIu4|=O5ocfBEC<cW)p5
^!mp?KH%{A`v){vKD>PX=JkvB&jDV4{>z`<|NQC){Jj6b!NbE}`u_p;?dv!DU;FLrKP=BL)b5Yt^!*HCcmE;%AAkS+?W;HPuMPa+
-J73Zz3*uMDF(lJ{^IiA@`w8me)szAkNkwCRXN9>^!2yzpMUr2>-ZMFKK|K%T>j0&L-<4l9rKEizlGWT?!dykEfJIq;nc!@;|3Kh
ZUbamGiR7iiogrc$b!OgBjTAa(0|HD`}5cFHN1NJWBN4lI?7K9=lY@l_Qms;|L;%F-+%M<53m04-K+gi8ss0meE0T;SMPt0ukq(s
U%!9#{F~Qr|M2xsVXg0fd>)VBzwqz>a{QY3H2ev1MXa18FhZm;g|AzFr~m5rU;i)syP1Qs2fPfhM+i>(zxb<sgtza0+zlf_)(4m&
pZ>%CX&#=xdGqd1c!B=;;qAMJckf^S;q}|+ZytVl{oPM*Xnqg!c^|?uUw`-go7b<tdG^&8{g+&R*+&@T^mL{;-896d+zs(=h;E4O
DZOI5?G@v;xEtf$7~L4x<q3@uKm3L<Ms#yG#=9}*c=0L2#apI0-%asuiYHT?ho>{edAMPUtxb1RyqjV&#dUo;Q(V_u7xcQ_P4RAu
IfoveFp0k973XQZo8sLRyD9$Lo1gytxy&Md#;@TO*Lwnew?nhT>8Y&nX11~ocN@IhpxR)2I$!t*o7mdj4)1oTcKCTz;-hx>2$4A7
?eK1gDK>n%(D0@e-g%q56}lCEPOAL472Zsg>peESTcKOw=WvIQTj5RSu-r8dcPmU;^6+G7@-1H|5AJS-|Ik+W;*<1<FP=h=IRBP<
MCfNR%xx;IOqdU9#t40Q8Mk4hrLJm34MN>I3=^8LD!TJN#T@b9EyKLFhWS(&9_0o)3~15ZM$AQ<AiDk=+v`-(#jv55rcU+4_BzLV
SU0S~Y-NRt_wU<Yr>C>l+mgjP-EH-5tDkJE?J0fhBRpi>$aj0a+v_LW>&LK_FP=d7I1l$&;BK$KCU$+w(DkOZmb-VoTkEf|)?d!}
U;Os+$=b%dwcf4u)2;QFS<)B3y}~lS;=8rpt@T&10>cy10)HD3=G|KVr(5g4{`>F$<#QQV{ET12w@%YP28V@Z*W<cyH^JRfKhIL9
r?S(Vxz)IhcPqVH=_grfdpdvm2*)}vcSF4!>L(fM=h3T=8tP+R<>hXucSHTe2=(a#)SG6y-OcoFrk`e}pOf@IZl<^C)cJ0vcQgGo
GyNPU^>H)3tv9`!>D^2}HQ67YEZhH^2vYB6`ajrA*XzIqn8_~~>iTO3F5qY1GSy!t;jd$9LtVN>%G0l9#zgMJ=FC>hv%uptiK^>{
S<qM}2<!eNE1idF!4&g~owwVh9|iCI-&RT8wsk6NEttn%Cuvp`t6aEwr;Qj|9)>%Pf9F;yE4!Y;F!vvS%QnaPZku=8yk(od7W^s9
^Y{(7c>Q|!o_7m9TPS;>KJP|<tQYE$`+Qse8yn<sx4_@j0zdoqe#{6Tzq`j_yc^=(5O+iTEw1XvZ1I;b>S4N@<J}xzd`h<c;t8_t
>63M!*kXkJzja<WtkX4{T4(G)#V+0ijLWliEaNhkwPDGvV9S8@dSSd}Llg5S8RB&}^8nswn2H+ab$iM<55qDZJ;Hw*E1joOTg6JC
vJBhwAuDaq=7P^XU=?~;Y5hC5(vQ5qUp!IvUGBDex7Cle)sMg8Up!qlKHM$#Zn3{;u`CRIUIg%1Vd#<jzl{H#@Bc3gmJK$nLS0Jy
iaNgfa+vQ%`gBJ6*#W>~cKQp~f2ns<y_@Pso9b_I|37A}zkK^I<!-PaG}!SU%V6<;{`0H1fBoXG{~riR8!G
"""


if __name__ == "__main__":
    main()
