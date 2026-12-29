"""Q13522 PPP1R1A (inhibitor-1). PKA marking makes it a PP1 inhibitor.

PMID 11564868 (Connor 2001), recombinant proteins and HEK293T
pulldowns: PKA phosphorylation is required for PP1 binding and
inhibition by the inhibitor-1 N terminus. GADD34 binds the C
terminus of both phosphorylated and unphosphorylated inhibitor-1.

The demonstrated change is the PKA step. Active PKA from l03_pkig
transfers one ATP phosphate to Thr35. Only the marked form takes
one free PP1 catalytic subunit from l07_shoc2 and holds it, so
SHOC2, PNUTS and the other PP1 holoenzymes see less free PP1
while PKA is active. Calcineurin from l02_akap5 clears free marked
inhibitor, as l10_darpp does for the paralog DARPP-32, and the two
inhibitors then compete for the same PP1 and calcineurin.

The GADD34 contact is a physical interaction. The paper shows no
change in GADD34-bound PP1 activity caused by inhibitor-1, so no
GADD34 occupancy or eIF2-alpha effect is coded. That consequence
is unknown, not zero.

Compare RAF1 Ser259 clearance and free PP1 at equal cAMP pulses
with and without an inhibitor-1 cohort. Total inhibitor-1 is
plain + marked + PP1-held. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_akap5 import mobile
from runs.contributions.l03_pkig import active
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InhibitorOneSwitch(Component):
    source = (
        "PMID 11564868 for the PKA requirement. No rate was measured "
        "there. Borrow the l03_pkig PLN marking 0.25/(U^2 T), and the "
        "l10_darpp PP1 capture 1/(U T), 2 T residence and calcineurin "
        "1/(U T) on the free marked form. Assume one PP1 per inhibitor "
        "and no clearing while PP1-held. The kinase and phosphatase "
        "are retained. PP2A clearing is not resolved. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    pp1: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(0.25 / (U * U * T), nonnegative=True)
    clearing = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=marking * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=clearing * phosphatase * marked,
                  per_cycle=[move(1, marked, plain), form(1, pi)], publish_extent=True)
    inhibit = cycle(rate=capture * marked * pp1,
                    per_cycle=[spend(1, marked), move(1, pp1, held)], publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[form(1, marked), move(1, held, pp1)])


plain = cell.stock(cytosol, "inhibitor1_t35", U)
marked = cell.stock(cytosol, "inhibitor1_pt35", U)
held = cell.stock(cytosol, "ppp1ca_inhibitor1_pt35", U)
switch = InhibitorOneSwitch(
    kinase=active, phosphatase=mobile, plain=plain, marked=marked, pp1=ppp1ca, held=held,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
).named("l08_ppp1r1a_switch")
# No PPP1R1A translation is modeled and expression is tissue
# restricted, so the cohort is an explicit input with zero default.
supply = synthesis(plain, 0 * U / T, source="Optional inhibitor-1 cohort. Zero is a default.")
loss = degradation(plain, 0.1 / T, source="Assume 10 T lifetime of the unmarked form only.")
parts: tuple[Component, ...] = (
    switch,
    Access(pool=plain).named("l08_inhibitor1_plain_access"),
    Access(pool=marked).named("l08_inhibitor1_marked_access"),
    supply,
    loss,
)
start: dict[Stock, Quantity] = {plain: 0 * U, marked: 0 * U, held: 0 * U}
