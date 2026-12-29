"""GP-Q96S15-0010506. GATOR2 with WDR24 supports lysosome acidification.

PMID 27166823 (2016, Drosophila tissue and WDR24-null HeLa cells, read
at PMC4864241): without WDR24, lysosomes are less acidic and autophagic
flux falls. In flies, restoring TORC1 by loss of GATOR1 subunits does
not correct the lysosome defect, so this role is separate from the Rag
pathway. The authors do not identify the biochemical step.

l09_wdr24 carries only the GATOR1 role. Here the CASTOR-free GATOR2 pool
of l08_castor1 adds to proton return by the lysosomal V-ATPase of
l08_zinc, at the pump's own ATP cost. The acid pool then drives cystine,
glutamine and sialic acid export, TPP1 activation and peptide cleavage,
so digestion of autophagic cargo depends on GATOR2 without passing
through mTORC1. CASTOR1 and CASTOR2 lower both roles by holding GATOR2.
Remove GATOR2 and compare acid, TPP1 maturation and cystine release at
equal surface mTORC1.

GATOR2 is read and kept. The default cell holds 1 U GATOR2 and so
returns protons up to a half faster than before. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_castor1 import free as gator2
from runs.contributions.l08_zinc import acid, displaced, reserve
from runs.contributions.l10_exchange import adp_c, atp_c


class GatorSupportedRecovery(Component):
    source = (
        "PMID 27166823 for direction only. Assume GATOR2 raises the rate of "
        "each engaged pump, by up to the 0.1/(U U T) of l08_zinc at full "
        "GATOR2 with a 1 U half response, and keep 10 H+ per 3 ATP. Pump "
        "delivery or assembly would fit the data as well. The pump-only "
        "rate of l08_zinc is taken as the part left without WDR24."
    )
    cage: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gain = parameter(0.1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    restore = cycle(rate=gain * cage / (half + cage) * pump * atp * displaced,
                    per_cycle=[move(10, displaced, acid), move(3, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    GatorSupportedRecovery(cage=gator2, pump=reserve, acid=acid, displaced=displaced, atp=atp_c,
                           adp=adp_c).named("l09_gator2_proton_recovery"),
)
start: dict[Stock, Quantity] = {}
