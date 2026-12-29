"""Cardiac SR potassium countercurrent during a Cav1.2–RyR2 pulse.

Compare Na/K pump demand with and without surface-available SR trimers.
Include SR potassium in the ion balance. Preserve independent calcium
flux and allow potassium relaxation after release.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_nak import potassium_in
from runs.contributions.l10_serca import stored
from runs.contributions.l12_cav12 import open_ryr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TricCountercurrent(Component):
    source = (
        "Q9H6F2 RHEA:29463 PMC2905108 bilayer recordings, positive "
        "cytosolic potentials favor TRIC-A opening. Use RyR2 discharge "
        "drive as a proxy for lumen-negative polarization. Assume equal "
        "effective volumes and symmetric basal exchange at 10% of the "
        "TRIC-B unit permeability, with an inward bias half-maximal at "
        "1 U open RyR2 and 1 U SR Ca. Voltage and alternate counterions "
        "unresolved. No fixed K:Ca ratio or direct protein binding."
    )
    channels: Stock = reads_amount(U)
    open_count: Stock = reads_amount(U)
    reservoir: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    conductance = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.1, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _drive = open_count * reservoir
    _bias = _drive / (midpoint * midpoint + _drive)
    enter = flow(source=cyt, target=lumen, rate=conductance * channels * cyt * (basal + _bias),
                 publish_total=True)
    return_k = flow(source=lumen, target=cyt, rate=conductance * channels * lumen * basal,
                    publish_total=True)


pore = cell.stock(cytosol, "sr_tmem38a_trimer", U)
potassium = cell.stock(cytosol, "sr_lumen_potassium", U)
parts: tuple[Component, ...] = (
    TricCountercurrent(channels=pore, open_count=open_ryr, reservoir=stored, cyt=potassium_in, lumen=potassium),
    synthesis(pore, 0 * U / T, source="Optional cardiac SR trimer cohort."),
    degradation(pore, 0.02 / T, source="Borrow TRIC-B 50 T lifetime."),
)
start: dict[Stock, Quantity] = {pore: 0 * U, potassium: 0 * U}
