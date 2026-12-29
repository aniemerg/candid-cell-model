"""Follow H2A and MAP1B starts with a finite cytosolic SLIP1 pulse.
Count both complexes toward H2A, SLBP and SLIP1. Only bridged holds eIF4G.
The original route still owns chain completion and SLBP recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_h2a_slbp as histone, translation as tr
from runs.contributions.l05_cap import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HistoneBridge(Component):
    source = (
        "Q14493, PMID 18025107 supports SLIP1 association with SLBP "
        "and eIF4G and stimulation of histone translation. Assume one "
        "effective SLIP1 site and one scaffold per bridged message. "
        "CPX-1313 PMID 23804756 one MIF4GD per SLBP. Assume SLIP1 "
        "binds first, retaining basal initiation until bridging. Buffer "
        "cap recognition and allow only SLIP1-free "
        "messages to inactivate. Borrow unit-input recruitment, 2 T "
        "residence and 2/T template access from cap partners. Assume "
        "twofold higher initiation while bridged, no measured fold inferred."
    )
    template: Stock = reads_amount(U)
    slip: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(template, capacity=limit * template, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    loading = parameter(2 / (U * T), nonnegative=True)
    basal = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * template * slip,
                    per_cycle=[move(1, template, paired), spend(1, slip)], publish_extent=True)
    release_slip = cycle(rate=release * paired, per_cycle=[move(1, paired, template), form(1, slip)])
    unbridged_start = cycle(rate=basal * paired * free, per_cycle=[move(1, free, engaged)])
    bridge = cycle(rate=binding * paired * scaffold,
                   per_cycle=[move(1, paired, bound), spend(1, scaffold)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, paired), form(1, scaffold)])
    initiate = cycle(rate=loading * bound * free, per_cycle=[move(1, free, engaged)], publish_extent=True)


free = cell.stock(cytosol, "available_mif4gd_sites", U)
paired = cell.stock(cytosol, "slbp_h2a_slip1", U)
bound = cell.stock(cytosol, "slbp_h2a_slip1_eif4g", U)
route = HistoneBridge(paired=paired, template=histone.template, slip=free, scaffold=scaffold,
                       bound=bound, free=tr.free, engaged=histone.engaged)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {free: 0 * U, paired: 0 * U, bound: 0 * U}
