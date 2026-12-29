"""Compare TOX3 and H3K18 access to CBP with a separate nuclear
CREB1 cohort. Count one ATP per Ser133 mark and one CBP per occupied
site. Do not equate phosphorylation with promoter activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.acetylation import crebbp
from runs.contributions.l05_mettl1_s27 import rsk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class RskCreb(Component):
    source = (
        "Reactome 99 R-HSA-442724, PMID 9770464. Select RSK2 as the "
        "active nuclear p90 RSK cohort. PMID 17525731 supports CBP KIX "
        "binding to phospho-Ser133. Count one accessible CREB1 site per "
        "unit, outside the implicit FOS-bound cohort. Assume 1 T unit-input "
        "phosphorylation as for METTL1 with rapid adenylate exchange, "
        "1 U effective dissociation scale and 1 T residence. Retain the "
        "mark over the pulse. No upstream stimulus inferred."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True)
    recruit = cycle(rate=binding * marked * cbp,
                    per_cycle=[move(1, marked, bound), spend(1, cbp)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, marked), form(1, cbp)])


free, marked, bound = (
    cell.stock(nucleus, name, U) for name in ("free_creb1", "creb1_ps133", "creb1_ps133_cbp")
)
route = RskCreb(kinase=rsk, substrate=free, marked=marked, cbp=crebbp, bound=bound, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {free: 0 * U, marked: 0 * U, bound: 0 * U}
