"""Q92845. doi:10.1038/s41594-025-01630-5 and PMID 16298999
support heterotrimeric kinesin-2. Resolve one KIF3A, one KIF3B and
one KAP3. Treat the dimer as a transient assembly intermediate,
without inferring a stable independently active KAP3-free pool.
Exclude KIF3C. Supply this pulse separately from preassembled
background in l08_kif3, which owns mature motor turnover.

At fixed additional motor chains vary KAP3 and compare outward late
endosome motion with IFT train launch. Each completed trimer adds one
equivalent to the common pool. Count one A and one B in the dimer
and one of each subunit per trimer through loading, return and loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_kif3 import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KinesinAssembly(Component):
    source = __doc__
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    kap: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    # Assume unit encounters over 1 T, matching train loading,
    # and competing reversal over 2 T before KAP3 locks the pair.
    limit = parameter(2 / T, nonnegative=True)
    access = share(dimer, capacity=limit * dimer, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=bind * a * b, per_cycle=[move(1, a, dimer), spend(1, b)])
    split = cycle(rate=release * dimer, per_cycle=[move(1, dimer, a), form(1, b)])
    finish = cycle(rate=bind * dimer * kap,
                   per_cycle=[move(1, dimer, complete), spend(1, kap)], publish_extent=True)


a, b, kap, dimer = (
    cell.stock(cytosol, name, U) for name in (
        "available_kif3a", "available_kif3b", "available_kifap3", "assembling_kif3ab",
    )
)
parts: tuple[Component, ...] = (
    KinesinAssembly(a=a, b=b, kap=kap, dimer=dimer, complete=motor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (a, b, kap, dimer)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=a).named("bl_l12_kifap3_a_access"),
    SharedDemand(pool=kap).named("bl_l12_kifap3_kap_access"),
)
