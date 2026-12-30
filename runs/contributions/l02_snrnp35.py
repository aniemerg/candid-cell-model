"""Q16560 447896 (IDA minor spliceosome), 447884 (NAS release).

Human pre-B cryo-EM PMID 38484052 resolves 35K among the U11
proteins. Track an optional late intermediate containing all other
partners. Final addition is a bookkeeping choice, not evidence for
order of assembly. Pre-existing complete U11 and paired capacity
already contain their own 35K. Newly paired particles recycle through
l04_minor_preb, without extra factor use per message.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs import expression_sources
from runs.contributions.l01_u12 import u11
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class MinorCompletion(Component):
    source = (
        "Assume one 35K per particle and negligible loss after binding. "
        "Borrow l01_u12 pairing scale, 1 T half depletion for equal "
        "0.1 U stocks without ongoing protein turnover."
    )
    factor: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    addition = parameter(10 / (U * T), nonnegative=True)
    assemble = cycle(rate=addition * factor * partial,
                     per_cycle=[spend(1, factor), spend(1, partial), form(1, complete)],
                     publish_extent=True)


factor = cell.stock(nucleus, "free_snrnp35", U)
partial = cell.stock(nucleus, "minor_u11_lacking_35k", U)
assembly = MinorCompletion(factor=factor, partial=partial, complete=u11)
supply = synthesis(factor, 0.01 * U / T, source="Assume supply maintains a free 0.1 U reference.")
loss = degradation(factor, 0.1 / T, source="Assume mean free lifetime 10 T.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (assembly, supply, loss,
    SharedDraw(pool=factor).named("nucleus_free_snrnp35_shared_draw"))
# Supply the additional particle pulse alongside l01_u12.u12.
start: dict[Stock, Quantity] = {factor: 0.1 * U, partial: 0 * U}


# SNRNP35 (UniProt Q16560) supplies the nucleus pool read by MinorCompletion.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "SNRNP35", factor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
