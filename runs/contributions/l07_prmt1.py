"""A second fate for monomethylated H4R3 from the COPRS branch.

R-HSA-5205861. PMC8813082, H4 peptide assays, support asymmetric
dimethylation of H4R3me1 by PRMT1 and symmetric transfer by PRMT5.
Assume a released intermediate accessible to either enzyme. Resolve
two THF-independent SAM transfers, allowing PRMT1 to act first as
well. Other tail modifications and retention between steps are
unresolved. No universal transcriptional sign is assigned.

At fixed COPRS complex a PRMT1 pulse can divert me1 from symmetric
product while also supplying that intermediate. Count the two distinct
dimethyl products separately and twice each in the methyl balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l07_coprs import bare, mono
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TypeITransfer(SmTransfer):
    source = (
        "PMC8813082. Borrow COPRS branch 0.25/(U² T) for both steps "
        "to isolate competition. Count active nuclear PRMT1 catalytic sites."
    )


active = cell.stock(nucleus, "active_prmt1_sites", U)
asymmetric = cell.stock(nucleus, "h4r3_me2a", U)
parts: tuple[Component, ...] = (
    *(TypeITransfer(enzyme=active, donor=sam, spent=sah, substrate=x, product=y).named(name)
      for x, y, name in ((bare, mono, "prmt1_r3_first"), (mono, asymmetric, "prmt1_r3_second"))),
    RemodelerAccess(pool=bare).named("h4r3_free_access"),
    RemodelerAccess(pool=mono).named("h4r3_mono_access"),
    synthesis(active, 0 * U / T, source="Optional nuclear PRMT1 pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T active lifetime as for PRMT5."),
)
start: dict[Stock, Quantity] = {active: 0 * U, asymmetric: 0 * U}
