"""Q9UBW7. doi:10.1038/s41598-020-65443-w reports ZMYM2
association with B-MYB. Connect this cofactor to the existing late
CCNB2 pulse via free MYBL2. Test an exclusion limit only. Direct
promoter targeting by ZMYM2 and the net effect on transcription
remain unresolved. Compare CCNB2 transcript, Golgi cyclin and GM130
phosphorylation at matched MYBL2. Count held with free and
CCNB2-associated MYBL2 and in the ZMYM2 total.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l07_lin54 import ChrAssembly, myb
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MybPartition(ChrAssembly):
    source = (
        "Assume one mobile ZMYM2 contact per free MYBL2 and no "
        "simultaneous CHR recruitment. Match MuvB association "
        "1/(U T) and residence 2 T to isolate occupancy."
    )


free = cell.stock(nucleus, "available_zmym2", U)
held = cell.stock(nucleus, "zmym2_mybl2", U)
parts: tuple[Component, ...] = (
    MybPartition(scaffold=free, partner=myb, assembled=held),
    Access(pool=myb).named("free_mybl2_access"),
    Access(pool=free).named("available_zmym2_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear ZMYM2 pulse."),
    degradation(free, 0.1 / T, source="Assume free lifetime five contact times."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}


# ZMYM2 (UniProt Q9UBW7, GO:0031624) supplies the nucleus pool read by MybPartition.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ZMYM2", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
