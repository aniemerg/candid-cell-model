"""Q8IZ07. PMID 26797118 supports K63-linked ubiquitin
on endosomal caveolin and ANKRD13 family association with
caveolin and p97. doi:10.1038/ncb2301 supports VCP–UBXD1 in
sorting. Model reversible retention by ANKRD13A before presentation
to UBXD1, without inferring a stable quaternary complex. Compare
VCP return to UFD1 and availability for endosomal sorting.
Hepatocyte 30300 copies (PMID 35579278) do not assign late
endosome occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_ankrd13d import AnkyrinRecognition
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ubxn6 import held as ring
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CavRetention(AnkyrinRecognition):
    source = (
        "Assume exclusive access of either ANKRD13A or one "
        "VCP–UBXD1 unit to a tagged oligomer patch. Borrow 1 T "
        "unit capture and 2 T release from the EGFR reader."
    )


class CavSorting(Component):
    source = (
        "Assume productive remodeling after substrate capture "
        "by the otherwise inhibited motor. Borrow l09_vcp 1 T "
        "unit ATP delay and one ATP equivalent. Retain the Ub "
        "package with dispersed caveolin through sorting."
    )
    held: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    dispersed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=activity * held * atp, per_cycle=[
        move(1, held, dispersed), form(1, motor), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)


reader, patch, held, engaged, sorted_pool = states = tuple(cell.stock(cytosol, name, U) for name in (
    "endosomal_ankrd13a", "k63_cav1_patch", "ankrd13a_cav1", "ubxd1_vcp_cav1", "dispersed_k63_cav1",
))
parts: tuple[Component, ...] = (
    CavRetention(inhibitor=reader, partner=patch, bound=held).named("ankrd13a_cav1"),
    CavRetention(inhibitor=ring, partner=patch, bound=engaged).named("ubxd1_vcp_cav1"),
    CavSorting(held=engaged, motor=ring, dispersed=sorted_pool, atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(Access(pool=s).named("cav1_" + name + "_access") for name, s in (
        ("reader", reader), ("patch", patch), ("ring", ring), ("engaged", engaged),
    )),
    synthesis(reader, 0 * U / T, source="Optional endosomal ANKRD13A pulse."),
    degradation(reader, 0.1 / T, source="Borrow ANKRD13D 10 T free residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
