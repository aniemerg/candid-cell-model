"""SLC2A12 Q8TD20 RHEA:60376. Human muscle fractionation
(PMC2741719) reports 17% GLUT12 in plasma membrane at baseline
and 38% after insulin. Treat these as limiting fractions of an
exchangeable pulse and proxy the PI3K relay by active surface INSR.
No direct receptor-transporter contact implied.

Compare glucose trapping and net GLUT4 flux with and without GLUT12
during equal insulin pulses. Surface plus internal GLUT12 is fixed
over this interval. Each glucose transfer conserves the two-side sum.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_insr import active
from runs.contributions.l08_trarg1 import Glut4Transport, glucose, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscleRecruitment(Component):
    source = (
        "Assume 1 T relaxation and half response at 0.1 U active "
        "receptor, one tenth of initial INSR. Target membrane fraction "
        "interpolates between the human observations. Borrow GLUT4 "
        "unsaturated glucose permeability for each surface equivalent."
    )
    signal: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    speed = parameter(1 / T, nonnegative=True)
    half = parameter(0.1 * U, within=(0.001, 1000))
    _fraction = (0.17 * half + 0.38 * signal) / (half + signal)
    _retained = (0.83 * half + 0.62 * signal) / (half + signal)
    insert = flow(source=internal, target=surface, rate=speed * internal * _fraction, publish_total=True)
    retrieve = flow(source=surface, target=internal, rate=speed * surface * _retained, publish_total=True)


internal = cell.stock(cytosol, "internal_glut12", U)
surface = cell.stock(cytosol, "surface_glut12", U)
parts: tuple[Component, ...] = (
    MuscleRecruitment(signal=active, internal=internal, surface=surface),
    Glut4Transport(transporter=surface, outside=outside, inside=glucose).named("glut12_transport"),
)
# Optional muscle pulse starts with 0.83 U internal and 0.17 U surface.
start: dict[Stock, Quantity] = {internal: 0 * U, surface: 0 * U}
