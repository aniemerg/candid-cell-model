"""R-HSA-6809254, irreversible MTMR6 and MTMR8 pairing comparison.

The combined cell uses reversible MTMR6, MTMR8 and MTMR7 binding to
shared MTMR9. For the earlier committed-pairing experiment, replace
the MTMR6 and MTMR8 binding components in l06b_mtmr9_partner and
l06b_mtmr8_mtmr9 with irreversible_pairings. Initial free subunits
and their supply and loss rates can be set for that experiment on
the shared stock owners.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_mtmr6 import active as pair_six
from runs.contributions.l06_bap1_core import CoreAssembly
from runs.contributions.l06b_mtmr8_mtmr9 import mtmr8 as eight
from runs.contributions.l06b_mtmr9_partner import mtmr6 as six, mtmr9 as adaptor
from runs.contributions.l09_mtmr8 import enzyme as pair_eight


class AdaptorPairing(CoreAssembly):
    source = (
        "R-HSA-6809254 with PMID 22647598 as its reference, as "
        "recalled and not re-read here: MTMR9 binds MTMR8 as it binds "
        "MTMR6 and MTMR7, raising their activity and stability "
        "without contributing a phosphatase site of its own. No "
        "association rate is reported. Borrowed: the 1/(U T) capture "
        "of the shared complex assembly in l06_bap1_core, itself the "
        "scaffold-contact scale of this cell. Assumed: one adaptor per "
        "phosphatase, no dissociation once paired, and no preference "
        "between MTMR6 and MTMR8 at equal amounts, which no "
        "measurement here separates. The pairs formed are the same "
        "stocks the two modules already supply, so their activities "
        "and lifetimes are unchanged."
    )


irreversible_pairings = (
    AdaptorPairing(enzyme=adaptor, subunit=six, core=pair_six).named("l06_mtmr9_mtmr6_pairing"),
    AdaptorPairing(enzyme=adaptor, subunit=eight, core=pair_eight).named("l06_mtmr9_mtmr8_pairing"),
)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
