"""Q7Z5H3 ARHGAP22 (RhoGAP22). Akt marks the Rac GAP and 14-3-3 takes it out of play.

PMID 21969604 (Rowland et al. 2011, Mol Cell Biol; insulin-treated
cells, NIH-3T3 fibroblasts for motility): Akt phosphorylates RhoGAP22
on Ser16, insulin raises 14-3-3 binding to RhoGAP22 fourfold in a
PI3K-dependent way, a catalytic-arginine mutant potentiates growth
factor-stimulated Rac1 GTP loading, and a mutant that cannot bind
14-3-3 reduces cell motility only if its GAP domain works. A second
insulin-responsive 14-3-3 site, Ser395, has no assigned kinase and is
left out. PMID 21926414, listed for the GO synapse term, concerns
RhoGAP2 and IL1RAPL1 and is not used.

Recruited partner: one 14-3-3 unit (the shared YWHAB pool of
l04_brf1_ywhab, with no isoform assigned by the source) binds the
Ser16-phosphorylated GAP. Active cytosolic AKT1 (l04_brf1_akt) writes
the mark with one ATP, so the route is conditional on the insulin and
PI3K state that already drives AKT1. Free ARHGAP22, marked or not,
stimulates hydrolysis on RAC1-GTP (l11_armus, l12_kalrn). The
14-3-3-held form is silent. That silence is inferred from the
motility result, not measured as a GAP rate.

Second step: with AKT1 on and 14-3-3 available, less GAP reaches
RAC1-GTP, so more of it stays for WAVE, PAK and the other readers.
The held 14-3-3 unit is unavailable to RAF1, HDAC4, KLC2 and the other
clients of that pool. The marked form is protected from the lumped
phosphatase while held.

Off without ARHGAP22, which starts at zero. Compare RAC1-GTP across
AKT1 activity and YWHAB at matched GAP. Free, marked and held forms
count the GAP once. Marked and held carry one phosphate each. The
nuclear pool named by UniProt is not modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l04_brf1_ywhab import AdaptorProtection, ywhab
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_armus import rac as rac_on
from runs.contributions.l12_kalrn import inactive as rac_off
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AktMark(Component):
    source = (
        "PMID 21969604, Ser16 by Akt. No rate measured. Assumed "
        "1/(U U T) at unit kinase, substrate and ATP, the scale of the "
        "other AKT1 substrate steps here, with the kinase read and "
        "retained. Removal by an unnamed phosphatase is pooled at "
        "0.5/T, a 2 T mark lifetime, and returns one phosphate."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=removal * marked, per_cycle=[move(1, marked, plain), form(1, pi)])


class FourteenThreeThreeHold(AdaptorProtection):
    source = (
        "PMID 21969604, insulin-dependent 14-3-3 binding. Borrow the "
        "1/(U T) binding and 2 T residence of the other YWHAB clients. "
        "One binding unit per marked GAP."
    )


class RacReset(Component):
    source = (
        "PMID 21969604, the GAP domain limits Rac1 GTP loading. No kcat "
        "transcribed. Borrow the 1/(U T) GAP scale used for other Rho "
        "family GAPs here. Plain and marked free forms are assumed "
        "equally active. The 14-3-3-held form is not read. Enzyme "
        "retained, water buffered."
    )
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * (plain + marked) * active,
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)


gap, marked, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_arhgap22", "arhgap22_ps16", "ywhab_arhgap22_ps16",
))
parts: tuple[Component, ...] = (
    AktMark(kinase=akt, plain=gap, marked=marked, atp=atp_c, adp=adp_c,
            pi=phosphate_c).named("l06_arhgap22_akt_mark"),
    FourteenThreeThreeHold(available=ywhab, substrate=marked, protected=held).named("l06_arhgap22_ywhab_hold"),
    RacReset(plain=gap, marked=marked, active=rac_on, resting=rac_off,
             pi=phosphate_c).named("l06_arhgap22_rac1_reset"),
    Access(pool=gap).named("l06_available_arhgap22_access"),
    Access(pool=marked).named("l06_arhgap22_ps16_access"),
    synthesis(gap, 0 * U / T, source="Optional ARHGAP22 supply. No Translation makes it."),
    degradation(gap, 0.05 / T, source="Assumed 20 T free lifetime. Marked and held forms protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
