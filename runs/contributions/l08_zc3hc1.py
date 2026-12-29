"""Optional interphase nuclear basket contribution to the checkpoint.

PMIDs 34440706 and 35609216 support ZC3HC1-dependent recruitment of
additional TPR to anchored TPR. PMID 24581499 supports premitotic
MAD1:MAD2-dependent CDC20 inhibition at nuclear pores. PMID 18981471 supports
direct TPR interaction with MAD1 and MAD2. Keep primary sites available
independent of linker occupancy and assume additional TPR supplies one
extra site. Bound template catalyzes closure of a separate open MAD2.
No direct modification of MAD2 by TPR. Keep the KMN pulse absent here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, proportional, share, parameter, reads_amount, spend
from runs.contributions.l08_mad1l1 import cdc20, substrate
from runs.contributions.l08_mad2l1 import pair
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class BasketCheckpoint(Component):
    source = (
        "Assume one effective linker per primary site and one additional "
        "TPR unit recruited. Stable assemblies over this interval. Use "
        "1 T for each capture at unit inputs and the KMN template rate "
        "with one effective template per TPR unit, 2 T residence "
        "and rapid accessibility of cytosolic substrate at pores."
    )
    anchor: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    mad: Stock = reads_amount(U)
    cdc: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    priming = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=priming * anchor * linker,
                  per_cycle=[move(1, anchor, primed), spend(1, linker)])
    extend = cycle(rate=recruitment * primed * mobile,
                   per_cycle=[move(1, primed, extended), spend(1, mobile)])
    # Occupancy overlays the structural states. Conversion of an
    # anchor to extended adds a site without displacing its first one.
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    mad_access = share(mad, capacity=ceiling * mad, grant=proportional)
    cdc_access = share(cdc, capacity=ceiling * cdc, grant=proportional)
    template_access = share(template, capacity=ceiling * template, grant=proportional)
    _vacant = anchor + primed + 2 * extended - docked
    recruit = cycle(rate=binding * template * _vacant,
                    per_cycle=[move(1, template, docked)], publish_extent=True)
    detach = cycle(rate=release * docked, per_cycle=[move(1, docked, template)])
    close = cycle(rate=conversion * docked * mad * cdc,
                  per_cycle=[move(1, mad, product), spend(1, cdc)], publish_extent=True)


anchor, linker, primed, mobile, extended, template = (
    cell.stock(nucleus, name, U) for name in
    ("basket_tpr_primary", "zc3hc1", "basket_tpr_zc3hc1", "mobile_tpr",
     "basket_tpr_interlinked", "basket_competent_mad1_mad2")
)
docked = cell.stock(nucleus, "basket_bound_mad1_mad2", U)
route = BasketCheckpoint(docked=docked, anchor=anchor, linker=linker, primed=primed, mobile=mobile,
                         extended=extended, template=template, mad=substrate, cdc=cdc20, product=pair)
supply = synthesis(template, 0 * U / T, source="Supply a finite premitotic template pulse.")
loss = degradation(template, 0.1 / T, source="Borrow kinetochore template lifetime.")
# Detachment here and the kinetochore relocation in
# l05b_mad1_kinetochore both spend the docked platform, so it needs one
# ceiling, declared with the stock.
parts: tuple[Component, ...] = (
    route, supply, loss, Access(pool=docked).named("basket_mad1_mad2_access"),
)
# Vary linker at equal sites, template and substrates. Count two TPR
# units per extended site and one each in primary, primed and mobile.
start: dict[Stock, Quantity] = {s: 0 * U for s in (anchor, linker, primed, mobile, extended, template, docked)}
