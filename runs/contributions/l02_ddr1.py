"""Q08345, RHEA:10596 and PMID 9659899. Read extracellular collagen I
after C cleavage as a proxy for accessible triple helices. Matrix ligand
is in excess over the optional surface pulse. Receptor engagement does
not remove lysines from LOX. Track two phosphorylation equivalents on
one reporter tail per signaling unit. PMID 16611743 identified two
tyrosines required for SHP-2 association in the cellular study. Resolve
only docking, without assigning phosphatase substrates or cellular fate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollagenReceptor(Component):
    source = (
        "Preassembled DDR1 signaling units. Assume two successive trans "
        "phosphorylations within the unit, 0.25/T at unit ATP and "
        "saturating ligand. Assume half activation at 1 U collagen "
        "and 2 T SHP2 residence. Short pulse before receptor reset."
    )
    ligand: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(0.25 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    _drive = turnover * atp * ligand / (half + ligand)
    prime = cycle(rate=_drive * free, per_cycle=[move(1, free, first), move(1, atp, adp)])
    activate = cycle(rate=_drive * first, per_cycle=[move(1, first, second), move(1, atp, adp)],
                     publish_extent=True)
    dock = cycle(rate=recruit * second * partner,
                 per_cycle=[move(1, second, bound), spend(1, partner)], publish_extent=True)
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, second), form(1, partner)])


free, first, second, bound = (
    cell.stock(cytosol, "surface_ddr1_" + state, U)
    for state in ("competent", "one_p", "two_p", "two_p_shp2")
)
shp2 = cell.stock(cytosol, "recruitable_shp2", U)
parts: tuple[Component, ...] = (
    CollagenReceptor(ligand=collagen, free=free, first=first, second=second,
                     partner=shp2, bound=bound, atp=atp_c, adp=adp_c),
    synthesis(free, 0 * U / T, source="Optional surface receptor pulse only."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime of unmodified units."),
)
start: dict[Stock, Quantity] = {
    free: 0 * U, first: 0 * U, second: 0 * U, bound: 0 * U, shp2: 0.25 * U,
}
