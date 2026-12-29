"""Withdraw agonist-bound V2 receptor from the shared Gs exchange route.

At matched PAX2 and AVP, compare cAMP production and AQP2 recruitment.
Count marked receptor with both receptor and ligand, one phosphate
retained per mark. Restrict to early surface desensitization.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pax2 import bound
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class V2Phosphorylation(Component):
    source = (
        "Reactome R-HSA-8866268 PMID 15671180 agonist-dependent V2R "
        "phosphorylation and desensitization. GRK2 and GRK3 are alternative "
        "kinases. One effective ATP transfer as curated, no site assignment. "
        "Assume rapid loss of surface Gs exchange after marking. Borrow "
        "GRK6 0.5/T per kinase at unit inputs and 2/T receptor allocation."
    )
    kinase2: Stock = reads_amount(U)
    kinase3: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(receptor, capacity=limit * receptor, grant=proportional)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * (kinase2 + kinase3) * receptor * atp,
                 per_cycle=[move(1, receptor, marked), move(1, atp, adp)], publish_extent=True)


grk2, grk3, marked = (
    cell.stock(cytosol, name, U) for name in (
        "membrane_active_grk2", "membrane_active_grk3", "avp_phosphorylated_avpr2_surface",
    )
)
parts: tuple[Component, ...] = (
    V2Phosphorylation(kinase2=grk2, kinase3=grk3, receptor=bound, marked=marked, atp=atp_c, adp=adp_c),
    *(part for enzyme in (grk2, grk3) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional membrane kinase pulse."),
        degradation(enzyme, 0.1 / T, source="Borrow GRK6 10 T active lifetime."),
    )),
)
start: dict[Stock, Quantity] = {grk2: 0 * U, grk3: 0 * U, marked: 0 * U}
