"""R-HSA-5690080. Human chromatin studies PMID 17980597
support both histone clients. Assume exposed K119 and K120 sites
from existing writers. Share H2B with SAGA and USP27X. Follow
l09_usp21 buffered H2A ubiquitin bookkeeping, returning only H2B
ubiquitin to the exchangeable reservoir as in l07_eny2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_ube2a import site, marked, ubiquitin
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus, h2a, h2aub
from runs.protein_turnover import synthesis, degradation


active, held_a, held_b, buffer = (cell.stock(nucleus, name, U) for name in (
    "active_usp3", "usp3_h2ak119ub", "usp3_h2bk120ub", "usp3_h2a_returned_ub"))
# Borrow USP21 1 T unit encounter, 2 T escape, 1 T cleavage for
# both sites. Count one histone, one Ub and one USP3 while held.
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional S-phase nuclear cohort."),
    degradation(active, 0.05 / T, source="Borrow 20 T USP22 lifetime."),
    Access(pool=active).named("free_usp3_access"),
    Access(pool=marked).named("h2bk120ub_access"),
    *(part for label, substrate, held, product, returned in (
        ("h2a", h2aub, held_a, h2a, buffer), ("h2b", marked, held_b, site, ubiquitin),
    ) for part in (
        Access(pool=held).named("usp3_held_" + label),
        Usp21Capture(inhibitor=active, partner=substrate, bound=held).named("usp3_capture_" + label),
        Usp21Hydrolysis(occupied=held, enzyme=active, site=product, returned=returned).named("usp3_erase_" + label),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, held_a, held_b, buffer)}


# USP3 (UniProt Q9Y6I4) supplies the nucleus pool read by Usp21Capture.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "USP3", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
