"""Q15149 PMID 21223964, striated muscle ankyrin G OTBD contacts.

Compare SYNE3 anchoring and sarcoglycan reinforcement with and without
a finite muscle-specific ankyrin pulse. One ankyrin contact holds
either one existing IF-plectin unit or one FLNC dimer. No requirement
for ankyrin during costamere assembly. Use only where the shared IF
cohort is eligible. No transfer of liver half-lives to muscle.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_flnc import dimer
from runs.contributions.l12_linc import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OtbdContact(SkaPairing):
    source = (
        "PMID 21223964 interaction assays. Test a limiting single "
        "domain approximation, leaving other destinations unavailable "
        "during residence. Mutual exclusion and equal affinities assumed. "
        "Use 1/(U T) capture and 0.5/T escape for transient contacts."
    )


ankyrin, plec, flnc = states = tuple(cell.stock(cytosol, key, U) for key in
    ("muscle_ank3_otbd", "ank3_if_plectin", "ank3_flnc_dimer"))
parts: tuple[Component, ...] = (
    Access(pool=ankyrin).named("ank3_otbd_access"),
    Access(pool=dimer).named("flnc_dimer_access"),
    OtbdContact(first=ankyrin, second=mobile, pair=plec).named("ank3_plec"),
    OtbdContact(first=ankyrin, second=dimer, pair=flnc).named("ank3_flnc"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
