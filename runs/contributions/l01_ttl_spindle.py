"""PMID 25908662. Spindle detyrosination supports CENP-E
congression. Resolve reuse of unrepaired dimers on typed spindle
tracks, competing with soluble TTL capture and CCP2. Vary free TTL
and compare CENP-E engagement and ATP-dependent tyrosine ligation.
Do not infer chromosome direction or accuracy from track amount.

Every reassembled dimer leaves the soluble input exactly once.
It carries no terminal Tyr and returns on existing VASH2-route
shrinkage. Ligation and untyped bypass remain with l05_ttl.
"""
from cellmodel import Component, Quantity, Stock, U, flow, reads_amount
from runs.contributions.l05_ttl import incoming
from runs.contributions.l12_vash2 import route, trimmed


class DetyrRegrowth(Component):
    source = (
        "Assume equal growth hazard for either alpha tail, borrowing "
        "the typed Tyr lattice 0.5/T rate, buffered seeds and beta "
        "nucleotide convention. Use the typed dimer input for the "
        "mitotic cohort. No recruitment from mixed polymer."
    )
    dimer: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    grow = flow(source=dimer, target=lattice, rate=route.capture * dimer, publish_total=True)


parts: tuple[Component, ...] = (DetyrRegrowth(dimer=incoming, lattice=trimmed),)
start: dict[Stock, Quantity] = {}
