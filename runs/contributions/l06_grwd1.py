"""UPB-P39023-Q9BQ67. Human GRWD1 associates with RPL3 and LSU
assembly factors (PMID 40174224). Borrow the chaperone role from
yeast and worm orthologues discussed there. Optional parallel delivery
to the same pre-60S cohort. Compare METTL18 substrate and competing
eL18 loading with fixed imported uL3. Bound uL3 counts once until
transfer, after which GRWD1 returns without consuming another chain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_rpl3 import imported, remainder, bare, reaction
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class GrwdHandoff(Component):
    source = (
        "Assume one GRWD1 per imported RPL3, 1 T free residence "
        "and l05_rpl3 capture timescale for both binding and delivery. "
        "No affinity or assembly advantage inferred. Hepatocyte "
        "copy estimates (PMID 35579278) include incorporated RPL3 "
        "and cannot set the free nuclear ratio."
    )
    chaperone: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    rrna: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=reaction.capture * chaperone * protein,
                 per_cycle=[move(1, protein, occupied), spend(1, chaperone)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, protein), form(1, chaperone)])
    deliver = cycle(rate=reaction.capture * occupied * rrna,
                    per_cycle=[move(1, rrna, particle), spend(1, occupied), form(1, chaperone)],
                    publish_extent=True)


free = cell.stock(nucleus, "available_grwd1", U)
bound = cell.stock(nucleus, "grwd1_rpl3", U)
parts: tuple[Component, ...] = (
    GrwdHandoff(chaperone=free, protein=imported, occupied=bound, rrna=remainder, particle=bare),
    Access(pool=free).named("grwd1_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear chaperone supply."),
    degradation(free, 0.1 / T, source="Borrow free RPL3 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}


# GRWD1 (UniProt Q9BQ67, GO:0003682) supplies the nucleus pool read by GrwdHandoff.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GRWD1", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
