"""At equal orexin-A and GNA11-GDP pulses compare slow and rapid return.
Receptor cycles between surface, bound and internal. Count ligand in bath,
complex and endosomal cargo, with one payload per internalization.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_rgs3 import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OrexinTraffic(Component):
    source = (
        "O43614 rows 47208, 47214. PMID 21378163 reports sustained "
        "orexin-A-dependent OxR2 arrestin association. Approximate it "
        "with signal termination on uptake and a 4 T return delay. "
        "DOI 10.1038/s41467-022-30601-3 Fig 5 supports the Gq branch. "
        "Use GNA11 as a family proxy under l12_grm1 allocation. Assume "
        "unit binding and exchange at 1 U inputs as in l06_spx, and "
        "two equally likely exits over a mean bound time of 1 T. "
        "Closed receptor cohort, buffered trafficking machinery."
    )
    ligand: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    payload: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    return_rate = parameter(0.25 / T, nonnegative=True)
    coupling = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    exits = share(bound, capacity=ceiling * bound, grant=proportional)
    engage = cycle(rate=association * ligand * surface,
                   per_cycle=[move(1, surface, bound), spend(1, ligand)])
    release = cycle(rate=off_rate * bound, per_cycle=[move(1, bound, surface), form(1, ligand)])
    retrieve = cycle(rate=uptake * bound, per_cycle=[move(1, bound, internal), form(1, payload)])
    recycle = flow(source=internal, target=surface, rate=return_rate * internal, publish_total=True)
    exchange = cycle(rate=coupling * bound * inactive * donor,
                     per_cycle=[move(1, inactive, switched), move(1, donor, displaced)],
                     publish_extent=True)


outside, free, occupied, internal, cargo = (
    cell.stock(cytosol, name, U) for name in (
        "orexin_a_outside", "surface_hcrtr2", "orexin_a_hcrtr2",
        "internal_hcrtr2", "internal_orexin_a",
    )
)
traffic = OrexinTraffic(ligand=outside, surface=free, bound=occupied, internal=internal,
                        payload=cargo, inactive=resting, switched=active, donor=gtp, displaced=gdp)
parts: tuple[Component, ...] = (traffic,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, free, occupied, internal, cargo)}
