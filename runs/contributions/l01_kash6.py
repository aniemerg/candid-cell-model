"""CPX-9521. Resolve two alternative SUN1:IRAG2 assemblies.

PMID 38291267 reports asymmetric 9:6 and symmetric 6:6 complexes
of recombinant SUN1 and KASH6. Select the asymmetric architecture
by default for the optional IRAG2 pulse. Allow a separate conditional
6:6 fraction. Neither native proportions nor membrane forces inferred.

Vary topology at fixed SUN1, SYNE3 and IRAG2. Compare plectin linkage
and KASH5 recruitment. Count nine or six SUN1 and six IRAG2 per node,
in addition to the SUN1 retained in competing complexes. Follow
l12_linc indexing of envelope proteins at the cytosolic interface.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l12_linc import sun
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EnvelopeChoice(Component):
    source = (
        "Borrow l12_linc capture 0.8/(U T) per matched subunit set "
        "and stable nodes. Weight requests by the assumed fraction "
        "of IRAG2 available to each topology. l12_kash5 shares SUN1."
    )
    scaffold: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    asymmetric: Stock = reads_amount(U)
    symmetric: Stock = reads_amount(U)
    association = parameter(0.8 / (U * T), nonnegative=True)
    fraction = parameter(1, within=(0, 1))
    capture = cycle(rate=association * fraction * (scaffold / 9) * (chain / 6),
                    per_cycle=[spend(9, scaffold), spend(6, chain), form(1, asymmetric)],
                    publish_extent=True)
    alternative = cycle(rate=association * (1 - fraction) * (scaffold / 6) * (chain / 6),
                        per_cycle=[spend(6, scaffold), spend(6, chain), form(1, symmetric)],
                        publish_extent=True)


chain, asymmetric, symmetric = states = tuple(cell.stock(cytosol, label, U) for label in (
    "envelope_irag2", "sun1_kash6_9_6", "sun1_kash6_6_6",
))
parts: tuple[Component, ...] = (
    EnvelopeChoice(scaffold=sun, chain=chain, asymmetric=asymmetric, symmetric=symmetric),
    Access(pool=chain).named("kash6_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
