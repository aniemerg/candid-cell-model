"""Capture a new NuRD deacetylase core with two PWWP2B molecules.

R-HSA-9938437. doi:10.1038/s41467-018-06235-9 supports two PWWP2
subunits and MBD exclusion. Resolve the B/B option with a monomer
input. Treat l07_pwwp2a's existing reader units as competent sets.
Use one l07_nurd_bridge core (2 MTA, 2 HDAC, 4 RBBP) per complex.

Mouse ESC PWWP2B peaks include promoters and enhancers. Use open
chromatin as a proxy for access, independent of the A route's K36
reader model. Retain core K27 activity and assume the local enzyme
can act only at accessible regions. A B pulse can limit MBD bridging
and PWWP2A-driven K9 removal even at fixed total deacetylase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs import expression_sources
from runs.contributions.l07_nurd_bridge import core
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked
from runs.protein_turnover import degradation, synthesis


class Pwwp2BAssembly(Component):
    source = (
        "Assume concerted assembly on the 1 T unit-input MBD encounter "
        "scale with 2 T residence. Ignore mixed A/B dimers. Borrow the "
        "core K27 scale with assumed half access at 1 U open chromatin."
    )
    available: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    bind = cycle(rate=k * available * reader * reader,
                 per_cycle=[spend(1, available), spend(2, reader), form(1, bound)])
    detach = cycle(rate=off * bound,
                   per_cycle=[spend(1, bound), form(2, reader), form(1, available)])
    erase = flow(source=substrate, target=product,
                 rate=activity * bound * substrate * opened / (1 * U + opened), publish_total=True)


reader = cell.stock(nucleus, "pwwp2b_monomer", U)
bound = cell.stock(nucleus, "pwwp2b_pair_mta_hdac_rbbp", U)
parts: tuple[Component, ...] = (
    Pwwp2BAssembly(available=core, reader=reader, bound=bound, opened=ac.opened,
                   substrate=acetylated, product=unmarked),
    RemodelerAccess(pool=reader).named("pwwp2b_access"),
    synthesis(reader, 0 * U / T, source="Optional PWWP2B pulse with new core."),
    degradation(reader, 0.05 / T, source="Borrow unbound bridge partner lifetime, bound protected."),
)
start: dict[Stock, Quantity] = {reader: 0 * U, bound: 0 * U}


# PWWP2B (UniProt Q6NUJ5, GO:0120325) supplies the nucleus pool read by Pwwp2BAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PWWP2B", reader, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
