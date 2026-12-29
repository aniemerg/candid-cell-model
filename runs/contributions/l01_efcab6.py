"""Nuclear DJBP branch in testosterone-responsive cells.

PMID 12612053, receptor binding and DJ-1 antagonism of mSin3/HDAC1
repression in COS1 cells. Use the existing SIN3B set as a paralog
approximation. Vary nuclear PARK7 at fixed ligand-bound AR and compare
available PIAS2 clients and bulk SIN3B recruitment. No transcription
rate or local histone substrate inferred.

Each binary and ternary complex retains one EFCAB6 and receptor.
Only the repressed cohort holds SIN3B:HDAC1 and only the relieved
cohort holds one DJ-1 dimer. Hold receptor tagging until dissociation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l07_park7 import park7
from runs.contributions.l07_sin3b import free
from runs.contributions.l09_rnf6 import client
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class DjbpContact(SkaPairing):
    source = (
        "Q5THR3. Assume receptor first and mutually exclusive cofactor "
        "residence, so DJ-1 prevents recapture after HDAC release. "
        "Borrow PIAS2 encounter 1/(U T) and 2 T dwell at each step."
    )


djbp, binary, repressed, relieved = states = tuple(cell.stock(nucleus, name, U)
    for name in ("nuclear_efcab6", "ar_djbp", "ar_djbp_sin3b_hdac1", "ar_djbp_park7"))
parts: tuple[Component, ...] = (
    DjbpContact(first=djbp, second=client, pair=binary).named("djbp_ar"),
    DjbpContact(first=binary, second=free, pair=repressed).named("djbp_sin3b"),
    DjbpContact(first=binary, second=park7, pair=relieved).named("djbp_dj1"),
    Access(pool=binary).named("ar_djbp_access"),
    Access(pool=park7).named("nuclear_park7_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
