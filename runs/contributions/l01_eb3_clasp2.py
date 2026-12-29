"""O75122 with Q9UPY8. PMID 15631994: CLASP1 and CLASP2 bind EB1
and EB3 through their Ser-x-Ile-Pro region and stabilize plus ends
at the cell cortex. GSK3 phosphorylation of that region lowers EB
binding. PMID 11290329 places CLASPs with CLIPs at plus ends in
motile fibroblasts.

l01_clasp2 assumes permissive EB proteins. Resolve the EB3 share.
Unmarked CLASP2 takes one EB3 dimer and the pair protects terminal
interfaces through the same cortical route. The existing route
keeps absorbing EB1, as l12_eb3_golgi does for the Golgi tether.
CLASP2 carrying the CDK1 and GSK3 marks of l12_clasp2 is not
loaded, matching the phosphorylation dependence.

An EB3 dimer on CLASP2 is unavailable to TTBK2 in l12_mapre3,
CLIP-170 loading, MAP1B, and the Golgi myomegalin tether. CLASP2
on EB3 is out of the PHLDB2, GCC185 and CDK1 priming routes. At
fixed CLASP2 and KANK tether vary EB3 and compare protected pairs,
mature lattice sites and TTBK2 at ends. Loaded and protected each
count one CLASP2 and one EB3 dimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_clasp2 import (
    InterfaceProtection, free, interface, phosphate_c, sites, tethered, tip,
)
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mapre3 import eb3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndBindingLoad(SkaPairing):
    source = (
        "PMID 15631994 direct CLASP2 binding to EB3, no affinity "
        "used. Assumed: one EB3 dimer per CLASP2, 1/(U T) capture "
        "and 2 T residence from the borrowed pairing class."
    )


class Eb3ClaspProtection(InterfaceProtection):
    source = (
        "PMID 29540526 CLASP2 suppression of catastrophe and PMID "
        "15631994 EB-dependent cortical plus-end stabilization. "
        "Assume the EB3-loaded pair protects with the unit rates of "
        "l01_clasp2 and returns intact. No gain over the EB1-absorbed "
        "route is claimed."
    )


loaded = cell.stock(cytosol, "mapre3_dimer_clasp2", U)
protected = cell.stock(cytosol, "eb3_clasp2_terminal_pair", U)
parts: tuple[Component, ...] = (
    EndBindingLoad(first=free, second=eb3, pair=loaded).named("l01_eb3_clasp2_load"),
    Access(pool=loaded).named("l01_eb3_clasp2_loaded_access"),
    Eb3ClaspProtection(cortex=tethered, free=loaded, exposed=interface, protected=protected,
                       terminal=tip, mature=sites, pi=phosphate_c).named("l01_eb3_clasp2_protection"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U, protected: 0 * U}
