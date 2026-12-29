"""Q76NI1. KNDC1 (very-KIND) loads HRAS and presents MAP2 to active ERK2.

PMID 17984326 (COS7 cells, mouse brain lysates and cultured neurons,
full text): coexpressed v-KIND raises GTP-bound H-Ras in a Raf-1 RBD
pulldown, qualitatively. Its second KIND domain binds high molecular
weight MAP2, also without the RasGEF domain. v-KIND raises threonine
phosphorylation of MAP2, and U0126 or SP600125 each lower that.
PMID 21385318 maps the contact to the MAP2 central domain, which
MAP2c lacks, so l01_map2c.free is not the partner and a separate
high molecular weight cohort is supplied.

The recruited partner is MAP2a/b, held 1:1 on KNDC1. Free and docked
KNDC1 both load the shared HRAS-GDP pool, since binding and exchange
were separable. HRAS-GTP then reaches RASA1, SOS1 and RAF1 to MEK2
through existing code. Active ERK2 from l10_dusp7 marks the docked
MAP2 with one ATP and stays intact. The marked MAP2 leaves and KNDC1
is free for another round. Compare HRAS-GTP, MEK2 and marked MAP2
across KNDC1 supply at fixed MAP2, HRAS-GDP and active ERK2.

Limiting case: only docked MAP2 is marked, which stands for the
v-KIND dependent increment. The JNK share, the threonine residues
and any effect of marked MAP2 on microtubules or dendrite growth are
left out. Whether MAP2 binding changes exchange was not tested, so
it is taken as no change. Count KNDC1 in free and docked, MAP2 in
available, docked and marked. Implemented without execution,
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_hras import gdp, gtp, off, on, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import active as erk2, adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KindScaffold(Component):
    source = (
        "PMID 17984326 and 21385318 give the contact and the ERK "
        "dependence, no rates. Assumed: 1 T capture at unit partner "
        "and 2 T residence. Marking is first order in active ERK2, "
        "docked MAP2 and ATP at the 0.25/(U² T) scale borrowed from "
        "l08_fxyd1, one ATP per mark. Removal at 0.25/T absorbs an "
        "unidentified phosphatase at fixed abundance and releases "
        "one Pi."
    )
    gef: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    clearing = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=capture * gef * partner,
                 per_cycle=[spend(1, gef), spend(1, partner), form(1, docked)])
    undock = cycle(rate=off_rate * docked,
                   per_cycle=[spend(1, docked), form(1, gef), form(1, partner)])
    mark = cycle(rate=transfer * kinase * docked * atp,
                 per_cycle=[spend(1, docked), form(1, marked), form(1, gef), move(1, atp, adp)],
                 publish_extent=True)
    unmark = cycle(rate=clearing * marked, per_cycle=[move(1, marked, partner), form(1, pi)])


class KindRasExchange(Component):
    source = (
        "PMID 17984326 more GTP-bound H-Ras with v-KIND. Borrow the "
        "SOS1 net loading scale of l11_nras, one exchange per T at "
        "unit factor and donor, for free and docked KNDC1 alike. "
        "Each exchange turns one free GTP into one free GDP. "
        "Hydrolysis stays with the existing HRAS routes."
    )
    free: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reload = cycle(rate=activity * (free + docked) * resting * donor,
                   per_cycle=[move(1, resting, loaded), move(1, donor, displaced)],
                   publish_extent=True)


free, map2, docked, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "dendritic_free_kndc1", "dendritic_hmw_map2", "kndc1_hmw_map2", "hmw_map2_pthr"))
parts: tuple[Component, ...] = (
    KindScaffold(gef=free, partner=map2, docked=docked, marked=marked, kinase=erk2,
                 atp=atp_c, adp=adp_c, pi=phosphate_c).named("l08b_kndc1_map2_scaffold"),
    KindRasExchange(free=free, docked=docked, resting=off, loaded=on, donor=gtp,
                    displaced=gdp).named("l08b_kndc1_hras_exchange"),
    # Docking and loss draw on free KNDC1. HRAS-GDP keeps its policy.
    Access(pool=free).named("l08b_kndc1_free_access"),
    synthesis(free, 0 * U / T, source="Optional neuronal KNDC1 supply, no message modeled."),
    degradation(free, 0.1 / T, source="Assume a 10 T lifetime while undocked."),
)
# Empty by default. Supply KNDC1 and high molecular weight MAP2 together.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
