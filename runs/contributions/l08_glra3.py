"""O75311 RHEA:29823. PMID 32179786, alpha3 GlyR recordings
support PKA-dependent reduction in single-channel conductance.
Assume one effective phosphorylation event per preassembled
homopentamer and no reversal over this activation pulse.

Compare chloride supply for KCC2 with fixed external glycine and
different PKIG availability. GlyT transport changes the activating
pool. Count both receptor states and one ATP converted to ADP per
new mark. Total chloride is unchanged by receptor passage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine
from runs.contributions.l03_pkig import active
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaThree(Component):
    source = (
        "Borrow GLRB equal-volume zero-voltage approximation, rapid "
        "gating with 1 U midpoint, negligible ligand sequestration and "
        "unit permeability. Assume half conductance when marked and "
        "one T modification at unit ATP and free catalytic alpha."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    residual = parameter(0.5, within=(0, 1))
    _open = ligand * ligand / (1 * U * U + ligand * ligand)
    _rate = permeability * (receptor + residual * marked) * _open
    modify = cycle(rate=activity * kinase * receptor * atp,
                   per_cycle=[move(1, receptor, marked), move(1, atp, adp)], publish_extent=True)
    enter = flow(source=co, target=ci, rate=_rate * co, publish_total=True)
    leave = flow(source=ci, target=co, rate=_rate * ci, publish_total=True)


receptor = cell.stock(cytosol, "surface_glra3_homopentamer", U)
marked = cell.stock(cytosol, "surface_glra3_pka_marked", U)
route = AlphaThree(kinase=active, receptor=receptor, marked=marked, ligand=glycine,
                   ci=chloride_in, co=chloride_out, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {receptor: 0 * U, marked: 0 * U}
