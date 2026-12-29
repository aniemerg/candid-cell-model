"""Resolve ESCRT-III turnover between VPS25 sorting and MGRN1 delivery.

Compare lysosomal deliveries with ATPase off using cargo in excess of
the 0.25 U initial patch capacity. Free + spent is constant. Selected
and committed are distinct cargo pools. A spent patch holds no cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_vps25 import selected, committed
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EscrtRecycling(Component):
    source = (
        "R-HSA-917693. PMC2975166 human VPS4A ATPase activation by "
        "ESCRT-III proteins. Represent reusable CHMP capacity as patch "
        "equivalents. Assume one patch per cargo, sequestration before "
        "disassembly and one effective ATP unit per patch, subsuming "
        "multiple cycles. Match VPS25 selection at 0.25 U free sites "
        "and use a faster 1 T reset at unit active enzyme and ATP."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    enclose = cycle(rate=capture * free * selected,
                    per_cycle=[move(1, free, spent), move(1, selected, committed)],
                    publish_extent=True)
    reset = cycle(rate=turnover * spent * enzyme * atp,
                  per_cycle=[move(1, spent, free), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)


enzyme = cell.stock(cytosol, "active_endosomal_vps4a", U)
free = cell.stock(cytosol, "available_escrt_iii_patches", U)
spent = cell.stock(cytosol, "endosomal_escrt_iii_polymers", U)
route = EscrtRecycling(enzyme=enzyme, free=free, spent=spent, selected=selected,
                       committed=committed, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume active assembly balanced at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Borrow MGRN1 illustrative ten T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, free: 0.25 * U, spent: 0 * U}
