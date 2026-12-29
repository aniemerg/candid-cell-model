"""MAR07209. PMID 11390981 recombinant human EXTL1 and EXTL3
support GlcNAc transfer to elongating heparan acceptors. Keep
EXTL1 out of initiation. Use the existing EXTL3 initiator for
both acceptor classes in the dilute limit. Allow these routes only
for accessible GlcA ends released by the EXT1:EXT2 complex.

At fixed linker and polymerase vary EXTL1. One UDP per restored
GlcNAc end. Only a subsequent GlcA addition supplies another
internal NDST3 site. Neither new transfer increases chain number.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_ext2 import acid, amino, initiator, lumen, udp
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.protein_turnover import degradation, synthesis


class HeparanGlcNAcAddition(CoreM3Step):
    source = (
        "Assume EXT1:EXT2 unit dilute rate 1/(U² T) per enzyme. "
        "No extrapolation of relative activities from soluble constructs."
    )


active = golgi_stock("active_extl1")
parts: tuple[Component, ...] = (
    Access(pool=acid).named("heparan_glca_end_choice"),
    *(HeparanGlcNAcAddition(active=enzyme, site=acid, donor=lumen, product=amino,
                            released=udp).named(tag + "_elongation")
      for enzyme, tag in ((active, "extl1"), (initiator, "extl3"))),
    synthesis(active, 0 * U / T, source="Optional Golgi EXTL1 expression."),
    degradation(active, 0.05 / T, source="Borrow EXTL3 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
