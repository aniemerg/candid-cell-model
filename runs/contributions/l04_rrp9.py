"""O43818. Human U3 fragment assembly in vitro (PMID 12381732)
requires B/C-bound 15.5K for U3-55K recruitment. Resolve that site
on a separate pulse of U3 before NOP58. Treat the C/D site and
other partners as preloaded. Ordering relative to NOP58 is assumed.
Each downstream U3 retains one B/C SNU13 and one RRP9. Compare
NOP58 capture and SNORD52 competition at matched SNU13 as free
RRP9 varies. Borrow the SNORD52 encounter of 1/(U T) and release
of 0.25/T for both steps. No measured affinity implied.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l05_snu13 import SnuGuideChoice, snu
from runs.contributions.l06_nol11 import precursor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class U3Recruitment(SnuGuideChoice):
    source = __doc__


rna = cell.stock(nucleus, "u3_before_bc_snu13", U)
primed = cell.stock(nucleus, "u3_bc_snu13_before_rrp9", U)
free = cell.stock(nucleus, "free_rrp9", U)
parts: tuple[Component, ...] = (
    U3Recruitment(transcript=rna, snu=snu, guide=primed).named("u3_bc_snu13"),
    U3Recruitment(transcript=primed, snu=free, guide=precursor).named("u3_rrp9"),
    Access(pool=primed).named("u3_bc_choice"),
    Access(pool=precursor).named("u3_before_nop58_access"),
    Access(pool=free).named("rrp9_access"),
    synthesis(free, 0 * U / T, source="Optional U3 pulse, no ongoing input assumed."),
    degradation(free, 0.1 / T, source="Borrow free NOP56 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rna, primed, free)}


# RRP9 (UniProt O43818, GO:0006364) supplies the nucleus pool read by U3Recruitment.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RRP9", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
