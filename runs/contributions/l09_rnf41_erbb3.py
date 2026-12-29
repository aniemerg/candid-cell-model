"""RNF41 docks on surface ERBB3 ahead of tagging.

Reactome R-HSA-1358801 (release 99): the RING ligase RNF41 (NRDP1,
Q9H4P4) binds ERBB3 (P21860). PMID 17210635 (cultured human breast
cancer cells): Nrdp1 sets ErbB3 levels, and neuregulin lowers ErbB3
through a cascade that stabilizes the otherwise labile Nrdp1. As
recalled from that work and its predecessors, the association does
not need ligand. No rate or affinity is reported.

The cell had only the VANGL-associated RNF41 of l09_rnf41_dvl2, a
fixed membrane cohort for DVL2. Declare the free, receptor-accessible
RNF41 here as its own optional pool. Exchange between the two is
unknown and not built. Free RNF41 is short-lived by self-tagging,
entered as an assumed first-order loss. Docked RNF41 is protected.

Dock one RNF41 on one unliganded surface ERBB3 of l01_erbb3,
reversibly. Nothing is tagged here. The docked stock is the
substrate handed to R-HSA-1358790, whose owner imports it. A docked
receptor is withheld from NRG1 and HER2 pairing and from its own
free loss while it dwells, an accounting choice that the sources
neither support nor exclude.

Reuse is undocking, which returns both. RNF41 has no other client
in this pool yet, so ERBB3 is what limits it. Silent without the
optional RNF41 and ERBB3 pulses. Compare NRG1:HER3:HER2 pairs, PI3K
docking and IRS1 access at equal ERBB3 across RNF41 supplies. Count
ERBB3 and RNF41 in the docked stock. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_erbb3 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NrdpReceptorDocking(InhibitorBinding):
    source = (
        "R-HSA-1358801, PMID 17210635. Assumed one RNF41 per ERBB3, "
        "1/(U T) docking and 2 T residence, the contact values of "
        "the VANGL-associated cohort on DVL2 in l09_rnf41_dvl2."
    )


rnf41 = cell.stock(cytosol, "available_rnf41", U)
docked = cell.stock(cytosol, "rnf41_surface_erbb3", U)
parts: tuple[Component, ...] = (
    synthesis(rnf41, 0 * U / T, source="Optional free RNF41 input. No Translation makes it yet."),
    degradation(rnf41, 0.1 / T, source=(
        "Assume the usual 10 T free-ligase lifetime. The former 2 T here stood for "
        "self-ubiquitination and USP8 rescue, which l09_usp8_rnf41 now resolves as "
        "explicit reactions (R-HSA-1358795, PMID 17210635), so this rate no longer "
        "absorbs them and covers other routes only.")),
    Access(pool=rnf41).named("l09_available_rnf41_access"),
    NrdpReceptorDocking(inhibitor=rnf41, partner=receptor, bound=docked).named("l09_rnf41_erbb3_docking"),
    # One policy for the docked stock, published by its owner for the tagging step to share.
    Access(pool=docked).named("l09_rnf41_erbb3_docked_access"),
)
start: dict[Stock, Quantity] = {rnf41: 0 * U, docked: 0 * U}
