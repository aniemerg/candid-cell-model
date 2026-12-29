"""UPB-Q68CZ2-Q96QB1. TNS3 opens the DLC1 RhoGAP until a growth signal.

PMID 26166433 (Cao et al. 2015, Nat Commun 6:7721; human cell lines).
A phosphorylation switch links DLC1, TNS3, PTEN and PI3K. EGF or PDGF
causes threonine phosphorylation of TNS3 and PTEN. TNS3 then leaves
DLC1 for PI3K and PTEN leaves PI3K for DLC1. The TNS3 and PI3K pair
promotes Rac1 at the front and the PTEN and DLC1 pair promotes RhoA at
the rear. From the full text as recalled, not re-read here: the TNS3
actin-binding region on the DLC1 SAM domain relieves autoinhibition of
the GAP, so DLC1 with TNS3 is the active state. Check before relying.

The state that matters is DLC1 bound to unphosphorylated TNS3. The
regulated enzyme is the DLC1 RhoGAP and the responding substrate is
membrane RhoA-GTP, read by ROCK2 and DIAPH1. Mobile TNS3 of l01_tns4
takes available DLC1 of l06_dlc1 into an active complex that
hydrolyzes RhoA-GTP with the l06_dlc1 rate law. Active ERK2 of
l10_dusp7 stands for the growth signal. It marks TNS3, free or bound,
and a marked TNS3 gives up its DLC1.

Compare RhoA-GTP as TNS3 or active ERK2 varies at matched DLC1. This
route also takes TNS3 from the beta1 actin contact of l01_tns4. The
PTEN and DLC1 pair and the TNS3 and PI3K pair are not modeled. Their
effects are unknown here, not zero. l12_dlc1_tns1 holds the opposite,
restraining contact of tensin1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_tns4 import tns3
from runs.contributions.l02_arhgap18 import membrane, phosphate_c, signal
from runs.contributions.l06_dlc1 import LocalHydrolysis, free as dlc1
from runs.contributions.l10_dusp7 import active as erk2
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TensinSwitch(Component):
    source = (
        "PMID 26166433, qualitative. No rate or affinity was taken "
        "from it. Assumed on the illustrative U, T scale: one DLC1 per "
        "TNS3, with the 1/(U T) encounter and 2 T residence of the TNS4 "
        "dock in l06_dlc1. The abstract names neither the residue nor "
        "the kinase. Active ERK2 is a replaceable stand-in, one "
        "effective phosphate per TNS3 at the low-load single transfer "
        "of 1/(U² T). Marking a bound TNS3 releases its DLC1 at once. "
        "Reset over 4 T uses an implicit phosphatase. The kinase is "
        "retained."
    )
    tensin: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(opened, capacity=limit * opened, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * tensin * gap,
                 per_cycle=[move(1, tensin, opened), spend(1, gap)], publish_extent=True)
    leave = cycle(rate=off * opened,
                  per_cycle=[move(1, opened, tensin), form(1, gap)])
    mark_free = cycle(rate=activity * kinase * tensin * atp,
                      per_cycle=[move(1, tensin, marked), move(1, atp, adp)])
    mark_bound = cycle(rate=activity * kinase * opened * atp,
                       per_cycle=[move(1, opened, marked), form(1, gap), move(1, atp, adp)],
                       publish_extent=True)
    reset = cycle(rate=recovery * marked,
                  per_cycle=[move(1, marked, tensin), form(1, pi)])


class OpenedGap(LocalHydrolysis):
    source = (
        "UniProt Q96QB1 RhoA GAP. Borrow the l06_dlc1 dilute 1/(U T) "
        "coefficient for the TNS3-bound state, water buffered. The "
        "complex is retained and releases one orthophosphate per reset."
    )


opened = cell.stock(cytosol, "tns3_dlc1_open", U)
marked = cell.stock(cytosol, "phospho_tns3", U)
parts: tuple[Component, ...] = (
    TensinSwitch(tensin=tns3, gap=dlc1, opened=opened, kinase=erk2, marked=marked,
                 atp=atp_c, adp=adp_c, pi=phosphate_c).named("l12_dlc1_tns3_switch"),
    OpenedGap(local=opened, loaded=signal, resting=membrane,
              pi=phosphate_c).named("l12_dlc1_tns3_gap"),
)
# Mobile, opened, marked and beta1-linked TNS3 keep one balance. Opened
# counts one DLC1. Measured hepatocyte TNS3 (PMID 35579278: 4.84e4 copies
# per cell) is a whole-cell total and sets no local amount in U.
start: dict[Stock, Quantity] = {opened: 0 * U, marked: 0 * U}
