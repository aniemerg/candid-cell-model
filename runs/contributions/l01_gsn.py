"""Cytosolic gelsolin competes with CapG for existing barbed ends.

P06396 isoform 2. Human barbed-end structures doi:10.1038/s41594-024-01412-5
support calcium-dependent capping. PMID 30568254 reports myocardial
PIP3 inhibition of gelsolin activity. Extrapolate to reduced availability
for capping, without modeling severing, direct PI3K binding or secretion.

Compare CapG occupancy and elongation at matched end and polymer
inputs while changing PIP3. Count one terminal polymer equivalent
inside each cap, as a footprint rather than a physical contact count.
Capping removes neither monomer nor an additional copy of polymer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant, filament, calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GelsolinCap(Component):
    source = (
        "Borrow CapG encounter and 1 U calcium response. Assume rapid "
        "PIP3 inhibition with 1 U half-scale and negligible buffering "
        "of either signal. Assume stable cap for the brief pulse with "
        "slow 0.1/T effective release, and 2/T shared end access."
    )
    gsn: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    half_ca = parameter(1 * U, within=(0.001, 1000))
    half_lipid = parameter(1 * U, within=(0.001, 1000))
    _active = gsn * ca / (half_ca + ca) * half_lipid / (half_lipid + lipid)
    bind = cycle(rate=encounter * _active * end * polymer,
                 per_cycle=[move(1, end, cap), spend(1, polymer), spend(1, gsn)], publish_extent=True)
    release = cycle(rate=off * cap, per_cycle=[move(1, cap, end), form(1, polymer), form(1, gsn)])


gsn = cell.stock(cytosol, "cytosolic_gelsolin", U)
cap = cell.stock(cytosol, "gelsolin_terminal_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=vacant).named("extra_barbed_end_access"),
    GelsolinCap(gsn=gsn, end=vacant, polymer=filament, cap=cap, ca=calcium, lipid=pip3),
)
start: dict[Stock, Quantity] = {gsn: 0 * U, cap: 0 * U}
