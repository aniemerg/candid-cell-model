"""Q3B726, human Pol I structures PMID 34671025 and 34887565.
One RPA43 stalk subunit per Pol I. Resolve it on partner sets
before shared RPAC allocation. This bookkeeping order is assumed,
not an isolated assembly intermediate. RRN3 capture and precursor
synthesis remain properties of the completed polymerase.

Move a fraction of first_missing here, vary RPA43 at fixed RPAC
and follow competing Pol III assembly, RRN3 occupancy and 47S.
Count each recruited stalk in all later sets through retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l06_rpac import first_missing
from runs.contributions.l07_polr1b import PolICompletion
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class StalkLoading(PolICompletion):
    source = "Borrow RPA2 encounter of 2/(U T), 1 T mean loading at 0.5 U stalk."


stalk = cell.stock(nucleus, "unassembled_polr1f", U)
partial = cell.stock(nucleus, "pol_i_without_rpa43_rpac_rpa49_rpa34_rpa2", U)
parts: tuple[Component, ...] = (
    StalkLoading(subunit=stalk, partial=partial, complete=first_missing),
    Access(pool=stalk).named("polr1f_access"),
    synthesis(stalk, 0 * U / T, source="Optional free nuclear RPA43 supply."),
    degradation(stalk, 0.1 / T, source="Match 10 T free RPA2 lifetime."),
)
start: dict[Stock, Quantity] = {stalk: 0 * U, partial: 0 * U}


# POLR1F (UniProt Q3B726, GO:0005736) supplies the nucleus pool read by StalkLoading.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "POLR1F", stalk, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
