"""Q2M3R5 RHEA:33183. PMID 39508819 Fig 1C,E reports uptake Km
519 µM and extracellular chloride IC50 6.7 mM. Treat these as proxies
for symmetric permeability in an intestinal cohort. At assumed equal
reference volumes and 1 mM/U the citrate midpoint is 0.519 U. Reported
1.10 nmol/min/mg protein cannot calibrate active-site turnover here.

The apical NaDC1 pool and interstitial citrate are distinct. SLC35G1
competes with ACLY and ACO1 for cytosolic citrate. Buffer protonation
and voltage at the reference condition. Chloride modulates transport
without assigning any chloride stoichiometry.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_slc25a1 import citrate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerosalCitrate(Component):
    source = (
        "Assume a clamped serosal chloride bath (100 mM) independent "
        "of the apical ion pulses. Approximate noncompetitive suppression "
        "with Hill slope 1 for both directions. Assume 1/T maximum turnover "
        "as in GLUT2, without extrapolating uptake Vmax to net export."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    chloride_mm = parameter(100, nonnegative=True)
    km = parameter(0.519 * U, within=(0.001, 1000))
    maximum = parameter(1 / T, nonnegative=True)
    _rate = maximum * carrier / (1 + chloride_mm / 6.7) / (km + inside + bath)
    export = flow(source=inside, target=bath, rate=_rate * inside, publish_total=True)
    uptake = flow(source=bath, target=inside, rate=_rate * bath, publish_total=True)


carrier = cell.stock(cytosol, "basolateral_slc35g1", U)
bath = cell.stock(cytosol, "interstitial_citrate", U)
route = SerosalCitrate(carrier=carrier, inside=citrate_c, bath=bath)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional intestinal transport cohort."),
    degradation(carrier, 0.1 / T, source="Borrow NaDC1 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, bath: 0 * U}
