"""R-HSA-445699, PMIDs 3780718, 2526655 and 26153420. Select
ACTA2 alternative with the existing activated MYH11 heads. Reserve
a finite optional set of protected contractile positions distinct
from the cofilin-sensitive cortex. Compare cofilin recruitment and
ACTG2 head occupancy at matched ACTA2 translation across capacities.
Count one position and ADP-actin per populated state and one head
per contact. Only the cycling contact retains head phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_acta2 import loaded
from runs.contributions.l02_mypt1 import active, modified, plain
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_actg2 import reaction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


# R-HSA-445700 and PMC4819215. Resolve ATP binding with rapid
# detachment for the bare ACTA2 route. Count one phospho-head and
# one ATP in detached. R-HSA-445705. After hydrolysis retain ADP
# and Pi through recapture, then release Pi on strong attachment.
# Spent retains ADP as well as the ADP in actin. Compare ADP return
# to nucleotide exchange across track availability. ATP binding minus
# ADP release equals the change in detached + primed + spent.
class ContractileTrack(Component):
    source = (
        "Assume protected addition at cortical growth scale 0.6/T at "
        "unit vacant capacity. Lump incorporation and phosphate loss. "
        "Borrow ACTG2 attachment, ATP turnover, MYPT1 and latch rates "
        "from the same motor. Exclude retirement over the pulse."
    )
    vacant: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    latch: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    growth = parameter(0.6 / (U * T), nonnegative=True)
    grow = cycle(rate=growth * vacant * monomer,
                 per_cycle=[move(1, monomer, track), spend(1, vacant), form(1, pi)])
    attach = cycle(rate=reaction.capture * track * head,
                   per_cycle=[move(1, track, bound), spend(1, head)])
    hydrolysis = parameter(1 / T, nonnegative=True)
    release = cycle(rate=reaction.turnover * bound * atp,
                    per_cycle=[move(1, bound, detached), spend(1, atp), form(1, track)],
                    publish_extent=True)
    # Assume a 1 T ADP dwell and slow nucleotide-free escape at
    # the latch scale. Entry from free heads represents rigor binding.
    adp_off = parameter(1 / T, nonnegative=True)
    complete = cycle(rate=hydrolysis * detached, per_cycle=[move(1, detached, primed)],
                     publish_extent=True)
    stroke = cycle(rate=reaction.capture * track * primed,
                   per_cycle=[move(1, primed, spent), spend(1, track), form(1, pi)])
    unload = cycle(rate=adp_off * spent, per_cycle=[move(1, spent, bound), form(1, adp)],
                   publish_extent=True)
    escape = cycle(rate=reaction.slow * bound, per_cycle=[move(1, bound, head), form(1, track)])
    hold = cycle(rate=reaction.reset * phosphatase * bound,
                 per_cycle=[move(1, bound, latch), form(1, pi)])
    leave = cycle(rate=reaction.slow * latch, per_cycle=[move(1, latch, track), form(1, resting)])


vacant, track, bound, latch, detached, primed, spent = states = tuple(
    cell.stock(cytosol, "contractile_acta2_" + name, U)
    for name in ("position", "free", "myh11", "latch", "detached_myh11_atp",
                 "myh11_adp_pi", "track_myh11_adp")
)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("acta2_monomer_access"),
    Access(pool=bound).named("acta2_head_access"),
    ContractileTrack(vacant=vacant, monomer=loaded, track=track, head=modified, bound=bound,
                     latch=latch, detached=detached, primed=primed, spent=spent,
                     resting=plain, phosphatase=active, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
