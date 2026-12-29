"""UPB-Q96QB1-Q9HBL0. Tensin1 restrains DLC1 and keeps RhoA-GTP higher.

PMID 26427649 (Shih et al. 2015, Biochim Biophys Acta 1853:3258;
mouse endothelial cells). Tensin1 binds DLC1 through its C2, SH2 and
PTB regions and raises RhoA activity in a DLC1-dependent way. Loss of
tensin1 lowers RhoA activity and DLC1 silencing restores it.
PMID 19826001 (human MDA MB 231 cells): tensin1 mutants with reduced
DLC1 binding give less RhoA-GTP. PMID 20798394 (HEK293): p38 MAPK
phosphorylates tensin1, which lowers its DLC1 binding.

The state that matters is DLC1 bound to tensin1. The regulated enzyme
is the DLC1 RhoGAP and the responding substrate is membrane RhoA-GTP.
Bound DLC1 is withheld from the beta1 and TNS4 dock of l06_dlc1, the
only place where DLC1 hydrolyzes RhoA-GTP here. Active p38 of l04_ksrp
marks free tensin1, which then cannot hold DLC1 until it is reset.

Tensin1 is a supplied adhesion cohort, absent by default. Compare
RhoA-GTP and its ROCK2 and DIAPH1 readers as tensin1 or active p38
varies at matched DLC1 and TNS4. Complete restraint of bound DLC1 is a
limiting case. The record says tensin1 tunes the GAP, without a ratio.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l06_dlc1 import free as dlc1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TensinRestraint(Component):
    source = (
        "PMIDs 26427649, 19826001 and 20798394, qualitative. No rate "
        "or affinity was taken from them. Assumed on the illustrative "
        "U, T scale: one DLC1 per tensin1, with the 1/(U T) encounter "
        "and 2 T residence l06_dlc1 uses for the TNS4 dock. One "
        "effective p38 phosphate stands for the many mapped sites. "
        "Borrow the low-load single transfer of 1/(U² T). Only free "
        "tensin1 is marked. Reset over 4 T stands for the PP1 alpha "
        "that tensin1 carries (PMID 19826001), which is not counted. "
        "The kinase is retained."
    )
    tensin: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(tensin, capacity=limit * tensin, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    hold = cycle(rate=capture * tensin * gap,
                 per_cycle=[move(1, tensin, held), spend(1, gap)], publish_extent=True)
    leave = cycle(rate=off * held,
                  per_cycle=[move(1, held, tensin), form(1, gap)])
    mark = cycle(rate=activity * kinase * tensin * atp,
                 per_cycle=[move(1, tensin, marked), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=recovery * marked,
                  per_cycle=[move(1, marked, tensin), form(1, pi)])


tensin, held, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "adhesion_tns1", "adhesion_tns1_dlc1", "p38_phospho_tns1",
))
parts: tuple[Component, ...] = (
    TensinRestraint(tensin=tensin, gap=dlc1, held=held, kinase=p38, marked=marked,
                    atp=atp_c, adp=adp_c, pi=phosphate_c).named("l12_dlc1_tns1_restraint"),
)
# Free, held and marked tensin1 keep one balance. Held counts one DLC1,
# sheltered from the 0.1/T free DLC1 loss in l06_dlc1. Marked holds one
# phosphate until reset.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
