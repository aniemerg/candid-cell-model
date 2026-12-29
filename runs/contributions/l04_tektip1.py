"""TEKT3-dependent retention at the existing inner sheath.

A6NCJ1 GO:0160111. Mouse flagellar analysis and HEK293T interaction
assays (PMC10917850 Fig 4) favor TEKT3 as the direct partner. Use
retained TEKT2/TEKT4 as a proxy for a larger bundle that can incorporate
TEKT3. Never recruit TEKTIP1 on the bare pair. Assume one TEKT3 site and
one protective factor per tracked bundle equivalent. This is an optional
structural cohort in the shared cilium compartment.

Use the existing 0.1/T pair exchange scale for departure of TEKT3.
TEKTIP1 must leave first, a kinetic hypothesis for stabilization.
Capture takes 1 T at unit availability. Count both extended states
in retained TEKT2 and TEKT4 totals, including detached material as
in l12_tekt2. No motility outcome is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l12_tekt2 as sheath
from runs.nuclear_inventory import cell


class BundleRetention(Component):
    source = "A6NCJ1. Reversible occupancy by TEKT3 followed by TEKTIP1."
    pair: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    pair_access = share(pair, capacity=ceiling * pair, grant=proportional)
    site_access = share(exposed, capacity=ceiling * exposed, grant=proportional)
    extend = cycle(
        rate=binding * pair * three,
        per_cycle=[spend(1, pair), spend(1, three), form(1, exposed)],
    )
    separate = cycle(
        rate=release * exposed,
        per_cycle=[spend(1, exposed), form(1, pair), form(1, three)],
    )
    retain = cycle(
        rate=binding * factor * exposed,
        per_cycle=[spend(1, factor), spend(1, exposed), form(1, protected)],
    )
    uncover = cycle(
        rate=release * protected,
        per_cycle=[spend(1, protected), form(1, exposed), form(1, factor)],
    )


three = cell.stock(sheath.cilium, "free_tekt3", U)
factor = cell.stock(sheath.cilium, "free_tektip1", U)
exposed = cell.stock(sheath.cilium, "bundle_with_tekt3", U)
protected = cell.stock(sheath.cilium, "bundle_with_tekt3_tektip1", U)
retention = BundleRetention(
    pair=sheath.paired, three=three, factor=factor, exposed=exposed, protected=protected,
)
parts: tuple[Component, ...] = (retention,)
start: dict[Stock, Quantity] = {three: 0 * U, factor: 0 * U, exposed: 0 * U, protected: 0 * U}
