"""Finite cytosolic proteasome service in illustrative protein equivalents.

R03 CPX-8842 Description (physical interaction evidence for assembly) and
CPX-9082 Description (inferred hybrid, GO:0005829) describe selective entry
and a common 20S proteolytic core. Pool capacity across configurations,
without inferring their abundance, relative efficiency or substrate identity.
Each occupied slot counts toward both capacity and its cargo's balance.
"""


from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class Access(Component):
    source = "Synthetic proportional allocation to simultaneous demands above a finite ceiling."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(pool, capacity=ceiling * pool, grant=proportional)


def shared_draws(*stocks: Stock) -> tuple[Component, ...]:
    """Opt named stocks into the same illustrative 2/T rule as Access.

    Each stock owner installs this once for competing reactions, including
    dissociation and turnover. A new unallocated draw still fails the
    composition check. No amount, source, or degradation is added.
    """
    return tuple(Access(pool=s).named("shared_draw_" + s.key.replace(".", "_")) for s in stocks)


class Capture(Component):
    source = (
        "CPX-8842 Description mentions damaged or disordered proteins. "
        "Replaceable proxy for presentation from a soluble cohort, with no "
        "evidence for ACTB specificity. Eligibility is a synthetic exposure "
        "multiplier. The reference cohort has proxy exposure switched off "
        "by design. Actual damage and recognition rates remain unknown."
    )
    protein: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    eligibility = parameter(0, nonnegative=True)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    commit = cycle(
        rate=eligibility * encounter * protein * free,
        per_cycle=[spend(1, protein), spend(1, free), form(1, bound)],
        publish_extent=True,
    )


class Process(Component):
    source = (
        "CPX-9082 Description distinguishes 19S and PA28 pathways. "
        "Lump recognition cofactors and energy supply, assume irreversible "
        "processing and immediate reuse. Count peptide material in parent "
        "equivalents, without assigning peptide lengths or yields."
    )
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    release = cycle(
        rate=completion * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, products)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "free_proteasome_capacity", U)
actb_bound = cell.stock(cytosol, "proteasome_actb", U)
actb_products = cell.stock(cytosol, "actb_peptide_equivalents", U)
capture = Capture(protein=actb_protein, free=free, bound=actb_bound).named("capture_actb")
process = Process(bound=actb_bound, free=free, products=actb_products).named("process_actb")
parts: tuple[Component, ...] = (
    Access(pool=free).named("proteasome_access"),
    capture, process,
)
# Synthetic empty queue and product pool, all slots available.
start: dict[Stock, Quantity] = {free: 0.5 * U, actb_bound: 0 * U, actb_products: 0 * U}
