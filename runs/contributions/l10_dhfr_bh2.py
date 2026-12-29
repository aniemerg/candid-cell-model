"""Rearranged 7,8-BH2 returns to BH4 only through folate-occupied DHFR.

Reactome R-HSA-1497794, cytosol, P00374. PMID 19666465 shows that
DHFR knockdown or inhibition in endothelial cells raises BH2, lowers
BH4 and uncouples eNOS. The cell recycled only quinonoid BH2 through
QDPR and excluded the rearranged form (l10_qdpr). Add that form and
its single way back.

Source of substrate. Quinonoid BH2 that QDPR has not yet reduced
rearranges without an enzyme to 7,8-BH2, which QDPR cannot use.
Limits. Active DHFR, shared NADPH, and dihydrofolate, the tighter
substrate of the same site. Next uses. Recovered BH4 rejoins the
pool read by PAH, TH, TPH, AGMO and SPR feedback. NADPH spent here
is withheld from SPR, TXNRD1 and folate return. A TYMS burst that
fills DHFR with dihydrofolate therefore slows BH4 salvage.

Compare BH4 and 7,8-BH2 at 0 and 1 U DHFR with AGMO or PAH turning
over and QDPR short of NADH, then add a dUMP pulse. One pterin per
quinonoid BH2, 7,8-BH2 or BH4. One NADPH per salvage. Implemented
from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_mthfr import dhf
from runs.contributions.l05_dhfr import active as dhfr
from runs.contributions.l05_spr import bh4
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l11_agmo import oxidized as quinonoid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PterinRearrangement(Component):
    source = (
        "Quinonoid dihydrobiopterin is unstable and rearranges without "
        "an enzyme to the 7,8 form, which only DHFR reduces (Werner, Blau "
        "and Thony 2011, Biochem J 438:397, review). In cells QDPR is "
        "much faster than this. No buffer half-life is transferred, since "
        "the QDPR ceiling of l07_pcbd1 is an illustrative 1/T. Assume "
        "0.05/T to keep the ordering, a minor leak with intact QDPR that "
        "grows when QDPR or NADH is short. Replace both together when "
        "QDPR capacity is calibrated."
    )
    quinonoid: Stock = reads_amount(U)
    rearranged: Stock = reads_amount(U)
    drift = parameter(0.05 / T, nonnegative=True)
    rearrange = flow(source=quinonoid, target=rearranged, rate=drift * quinonoid,
                     publish_total=True)


class PterinSalvage(Component):
    source = (
        "R-HSA-1497794, PMID 19666465. One NADPH per 7,8-BH2, the hydride "
        "transfer of RHEA:15009 on a pterin. Human DHFR turns BH2 over poorly next "
        "to dihydrofolate (PMID 23707606, human endothelial cells). "
        "Assume a tenth of the 1/(U U T) folate coefficient of "
        "l05_dhfr in the same low occupancy form. Dihydrofolate competes "
        "with an assumed 1 U half scale. BH2 is too weak to slow folate "
        "return, so l05_dhfr is unchanged. PMID 35579278 EV2 Tab3 row "
        "2949 estimates 6.29e4 DHFR copies per hepatocyte, a twelfth of "
        "the QDPR estimate cited in l10_qdpr. No copies per U mapping "
        "is adopted. The 1 U active DHFR of l05_dhfr is retained."
    )
    enzyme: Stock = reads_amount(U)
    rearranged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    folate: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    folate_half = parameter(1 * U, within=(0.001, 1000))
    salvage = cycle(rate=activity * enzyme * rearranged * reduced / (1 + folate / folate_half),
                    per_cycle=[move(1, rearranged, product), move(1, reduced, oxidized)],
                    publish_extent=True)


bh2 = cell.stock(cytosol, "7_8_dihydrobiopterin", U)
parts: tuple[Component, ...] = (
    PterinRearrangement(quinonoid=quinonoid, rearranged=bh2).named("l10_bh2_rearrangement"),
    PterinSalvage(enzyme=dhfr, rearranged=bh2, product=bh4, reduced=nadph, oxidized=nadp,
                  folate=dhf).named("l10_dhfr_bh2_salvage"),
)
start: dict[Stock, Quantity] = {bh2: 0 * U}
