"""O15342. PMID 33065002 human V-ATPase structure. Select one
e1 per endosomal V0. Supply before the nine c insertions for
bookkeeping only. The e1-bearing Golgi cohort may reach recycling
endosomes instead of the pooled mRAVE demand. Each route consumes
a V1 and V0 pair exactly once. Compare NHE6 and ClC-4 transport.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_atp6ap2 import golgi, v1
from runs.contributions.l09_atp6v0c import RingAddition, partial
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_rave import rave
from runs.contributions.l11_nhe6 import protons, h_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EOneLoading(RingAddition):
    source = "Assume 1 T incorporation at unit e1 as for ATP6V0C."


class RecyclingPump(Component):
    source = (
        "Assume equal access of spare V1 and Golgi V0 to recycling "
        "and bulk endosome routes at 1 U mRAVE. Pool delivery and "
        "local assembly. Borrow l08_zinc 0.1/(U² T) effective rate "
        "and ideal 10 H+ per 3 ATP (PMC7324285). Ignore voltage, water "
        "and reversal during initial reacidification. No pH inferred."
    )
    sector: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    catalyst: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(0.5 / (U * U * T), nonnegative=True)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    deliver = cycle(rate=assembly * sector * head * catalyst,
                    per_cycle=[move(1, sector, pump), spend(1, head)])
    acidify = cycle(rate=activity * pump * atp * cyt,
                    per_cycle=[move(10, cyt, lumen), move(3, atp, adp), form(3, pi)],
                    publish_extent=True)


e1 = cell.stock(cytosol, "er_atp6v0e1", U)
kit = cell.stock(cytosol, "er_v0_c_double_prime_without_e1_or_c", U)
pump = cell.stock(cytosol, "recycling_endosome_v_atpase", U)
parts: tuple[Component, ...] = (
    EOneLoading(subunit=e1, before=kit, after=partial[0]),
    Access(pool=golgi).named("golgi_v0_access"),
    RecyclingPump(sector=golgi, head=v1, catalyst=rave, pump=pump, cyt=h_in,
                  lumen=protons, atp=atp_c, adp=adp_c, pi=phosphate_c),
    # Supply now comes from translation of the MITF-M-driven message in
    # l09_mitf_atp6v0e1 (R-HSA-9858941, PMID 26092939), which owns it; the
    # former zero-rate input here is removed so there is one owner.
    degradation(pump, 0.1 / T, source="Borrow lysosomal reserve 10 T assembled lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (e1, kit, pump)}
