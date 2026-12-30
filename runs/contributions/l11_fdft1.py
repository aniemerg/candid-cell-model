"""Divert paired FPP molecules into the shared lanosterol pathway.

At fixed IPP and FPP compare dolichol extension and GGPP synthesis with
FDFT1 supply. Each C30 epoxide costs two C15 starters, two NADPH and
one oxygen. Count two released PPi before any downstream hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import fpp, ppi
from runs.contributions.l05_lss import substrate
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolCommitment(Component):
    source = (
        "P37268 RHEA:32295 PMID 10896663. Lump presqualene intermediate "
        "with reductive rearrangement. Assume dilute sequential FPP "
        "capture, 0.5 U FPP/T spent at unit inputs matching PDSS1. "
        "Q14534 human SQLE supplies (S)-2,3-epoxysqualene. Pool fast "
        "POR reduction into one NADPH and assume 1 T at unit partners "
        "as for l05_lss oxidation. Assume cytosolic ER face, sufficient "
        "reductase and FAD, water and protons buffered."
    )
    synthase: Stock = reads_amount(U)
    epoxidase: Stock = reads_amount(U)
    starter: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    squalene: Stock = reads_amount(U)
    epoxide: Stock = reads_amount(U)
    condensation = parameter(0.25 / (U * U * U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * U * T), nonnegative=True)
    commit = cycle(rate=condensation * synthase * starter * starter * donor,
                   per_cycle=[spend(2, starter), move(1, donor, spent),
                              form(1, squalene), form(2, released)], publish_extent=True)
    activate = cycle(rate=oxidation * epoxidase * squalene * donor * gas,
                     per_cycle=[move(1, squalene, epoxide), move(1, donor, spent), spend(1, gas)],
                     publish_extent=True)


fdft1 = cell.stock(cytosol, "er_active_fdft1", U)
sqle = cell.stock(cytosol, "er_active_sqle", U)
squalene = cell.stock(cytosol, "er_squalene", U)
route = SterolCommitment(synthase=fdft1, epoxidase=sqle, starter=fpp, released=ppi,
                         donor=nadph, spent=nadp, gas=oxygen, squalene=squalene, epoxide=substrate)
# PMID 29449567 hepatocyte FDFT1 half-lives are in hours, with no T mapping.
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (fdft1, sqle) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady ER insertion at 1 U."),
        degradation(enzyme, 0.1 / T, source="Assume mean active lifetime 10 T."),
    )),
)
start: dict[Stock, Quantity] = {fdft1: 1 * U, sqle: 1 * U, squalene: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=fdft1).named("bl_l11_fdft1_fdft1_access"),
)
