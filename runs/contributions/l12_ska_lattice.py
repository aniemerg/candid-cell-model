"""PMID 29487209, human reconstituted force-bearing Ska and Ndc80
contacts. Separate the additional Ska lattice contact from the
existing interaction of Ska3 with Ndc80 at an attached site.
KMN's original spindle end stays implicit. Allocate one additional
exposed lattice dimer as a footprint, without inferring contact size.

Vary polymer at fixed attached KMN. Compare Ska residence and PP1
availability. Retention lasts until this extra link releases. Both
linked states count one attached KMN, two of each Ska chain, two
priming phosphates and one polymer dimer. Only one holds PP1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska1_pp1 import occupied, ppp1ca
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LoadBearingSka(BAF45Binding):
    source = (
        "Assume each Ska1 copy enables one of lattice and PP1 contacts. "
        "Select lattice first and phosphatase release first in this "
        "branch. Borrow Ska-Ndc80 1/(U T) association and 2 T dwell "
        "for both. No calibration to external load."
    )


linked = cell.stock(cytosol, "kmn_ska_lattice", U)
regulated = cell.stock(cytosol, "kmn_ska_lattice_ppp1ca", U)
parts: tuple[Component, ...] = (
    LoadBearingSka(scaffold=occupied, partner=polymer, assembled=linked).named("ska_lattice_capture"),
    LoadBearingSka(scaffold=linked, partner=ppp1ca, assembled=regulated).named("ska_linked_pp1"),
    Access(pool=linked).named("ska_lattice_access"),
)
start: dict[Stock, Quantity] = {linked: 0 * U, regulated: 0 * U}
