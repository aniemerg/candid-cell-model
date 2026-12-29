"""LC3-PE recruits an active Rab33B GAP to closed carriers.

Compare ATG16L1 binding and subsequent closure under equal WIPI2
supply. Occupied retains one LC3-positive carrier and one OATL1.
Each accelerated hydrolysis releases phosphate and leaves GDP on Rab.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_phagophore import closed
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab33b import active, spent
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CarrierGAP(Component):
    source = (
        "R-HSA-8854588 PMID 21383079 mammalian ATG8 interaction and "
        "Rab33B GAP assays. Select the LC3-positive carrier cohort. "
        "Assume one accessible LC3 site per carrier and rapid contact "
        "with free phagophore Rab33B. Fusion waits for GAP release. "
        "Borrow Rab33B 1/T association and catalysis at unit inputs, "
        "2 T residence and 2/T free access. Water and H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(enzyme, capacity=limit * enzyme, grant=proportional)
    rab_access = share(rab, capacity=limit * rab, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * enzyme * carrier,
                    per_cycle=[move(1, carrier, occupied), spend(1, enzyme)], publish_extent=True)
    detach = cycle(rate=release * occupied, per_cycle=[move(1, occupied, carrier), form(1, enzyme)])
    reset = cycle(rate=activity * occupied * rab,
                  per_cycle=[move(1, rab, inactive), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "available_tbc1d25", U)
bound = cell.stock(cytosol, "closed_lc3_pe_oatl1", U)
parts: tuple[Component, ...] = (
    CarrierGAP(enzyme=free, carrier=closed, occupied=bound, rab=active, inactive=spent, pi=phosphate_c),
    synthesis(free, 0 * U / T, source="Optional OATL1 pulse."),
    degradation(free, 0.1 / T, source="Borrow EPI64 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
