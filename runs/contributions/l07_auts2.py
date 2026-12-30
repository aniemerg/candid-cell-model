"""An optional neuronal AUTS2 complex recruits p300 to shared H3 sites.

CPX-2285 Description (ECO:0005547) identifies an activating variant with
suppressed ligase activity. PMID 25519132, PRC1-AUTS2 biochemistry and CNS
chromatin data, motivates recruitment of p300 without adding an H2AK119ub
writer. Transfer that behavior to this particular RING1 variant as a
hypothesis. The kinase step is outside scope. The optional input is
already in the CK2-associated state. Roster (0) counts are unresolved.

Use an additional nuclear p300 pool distinct from CREBBP. Compare 0.5 U
of preassembled, available AUTS2 sites to the default no-pulse condition.
Free plus bound sites are conserved. Only free p300 is replaced. The
existing PRC2 and CREBBP allocation includes the new unmarked-site demand.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, spend,
)
from runs import protein_turnover as pt
from runs.contributions.l09_turnover import Access
from runs.acetylation import Acetylation
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Auts2Recruitment(Component):
    source = "PMID 25519132. Assume capture in 1 T at unit inputs, 2 T residence."
    available: Stock = reads_amount(U)
    complex_site: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * available * complex_site,
        per_cycle=[spend(1, available), spend(1, complex_site), form(1, recruited)],
    )
    detach = cycle(
        rate=release * recruited,
        per_cycle=[spend(1, recruited), form(1, available), form(1, complex_site)],
    )


class Auts2Acetylation(Acetylation):
    source = (
        "Raisner et al., Cell Reports 2018, S2211124718311446, enhancer H3K27ac "
        "dependence on CBP/p300. Assume this substrate for recruited p300, "
        "borrowing CREBBP's 0.3/(U T) rate and buffered acetyl-CoA approximation."
    )


p300 = cell.stock(nucleus, "free_ep300", U)
auts2 = cell.stock(nucleus, "auts2_prc13_sites", U)
bound = cell.stock(nucleus, "auts2_prc13_p300", U)
start: dict[Stock, Quantity] = {p300: 1 * U, auts2: 0 * U, bound: 0 * U}
recruitment = Auts2Recruitment(available=p300, complex_site=auts2, recruited=bound)
writer = Auts2Acetylation(catalyst=bound, available=unmarked, product=acetylated)
parts: tuple[Component, ...] = (
    recruitment, writer,
    # All RORA coactivation clients use this same free p300 pool.
    Access(pool=p300).named("ep300_free_access"),
    pt.synthesis(p300, 0.05 * U / T, source="Assume replacement balances basal loss."),
    pt.degradation(p300, 0.05 / T, source="Assume 20 T free p300 lifetime."),
)
