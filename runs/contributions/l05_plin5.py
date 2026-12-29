"""Q00G26 PLIN5. Holding ABHD5 and ATGL on the droplet restrains lipolysis.

Physical interactions, each resolved as a counted 1:1 droplet state:
PLIN5 binds the coactivator ABHD5 (CGI-58) and the lipase PNPLA2
(ATGL) through the same C-terminal region, one or the other on a
given PLIN5 (Granneman et al. 2011, J Biol Chem 286:5126; Wang et al.
2011, J Biol Chem 286:15707; cultured cells and binding assays).

Demonstrated change in activity: PLIN5 lowers basal ATGL-dependent
triglyceride hydrolysis, and PKA phosphorylation of PLIN5 Ser155 is
needed for stimulated lipolysis (Pollak et al. 2015, J Biol Chem
290:1295, mouse heart and cell models). Those are the measured
effects. How the mark removes the barrier is not settled, so the
smallest material form is used: a marked PLIN5 drops its partner and
does not rebind until the mark is removed. Held partners are given no
activity, the limiting case of the reported inhibition. Replaceable.

Consequences in the existing cell. Held ABHD5 leaves the free droplet
pool that reactivates resting PNPLA2 (l03_abhd5). Held PNPLA2 leaves
the competent lipase that hydrolyzes droplet triglyceride (l05_pnpla2).
Active PKA alpha (l03_pkig, driven by cAMP) reverses both with one ATP
per mark, and the kinase is retained.

Conditional on PLIN5 supply for an oxidative tissue, empty by default.
Compare triglyceride hydrolysis at equal PNPLA2 and ABHD5 across PLIN5,
with and without a cAMP pulse. Illustrative, untested.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l03_abhd5 import available as abhd5
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l05_pnpla2 import lipase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DropletBarrier(Component):
    source = (
        "Q00G26 GO:0035473. J Biol Chem 286:5126, 286:15707 and "
        "290:1295. No affinity or kinase rate is converted. Assumed: "
        "1/(U T) encounters and 2 T residence for both partners, so "
        "neither is favored. Borrowed: the l03_pkig PKA transfer "
        "scale 0.25/(U² T) at unit kinase and ATP. Assumed: mark "
        "removal at 0.5/T by an unresolved phosphatase, releasing one "
        "phosphate."
    )
    coat: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    with_cofactor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    with_enzyme: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    hold_cofactor = cycle(rate=capture * coat * cofactor,
                          per_cycle=[move(1, coat, with_cofactor), spend(1, cofactor)],
                          publish_extent=True)
    drop_cofactor = cycle(rate=release * with_cofactor,
                          per_cycle=[move(1, with_cofactor, coat), form(1, cofactor)])
    hold_enzyme = cycle(rate=capture * coat * enzyme,
                        per_cycle=[move(1, coat, with_enzyme), spend(1, enzyme)],
                        publish_extent=True)
    drop_enzyme = cycle(rate=release * with_enzyme,
                        per_cycle=[move(1, with_enzyme, coat), form(1, enzyme)])
    mark_free = cycle(rate=transfer * kinase * coat * atp,
                      per_cycle=[move(1, coat, marked), move(1, atp, adp)])
    free_cofactor = cycle(rate=transfer * kinase * with_cofactor * atp,
                          per_cycle=[move(1, with_cofactor, marked), form(1, cofactor),
                                     move(1, atp, adp)], publish_extent=True)
    free_enzyme = cycle(rate=transfer * kinase * with_enzyme * atp,
                        per_cycle=[move(1, with_enzyme, marked), form(1, enzyme),
                                   move(1, atp, adp)], publish_extent=True)
    unmark = cycle(rate=reset * marked, per_cycle=[move(1, marked, coat), form(1, pi)])


plin5, with_abhd5, with_atgl, marked = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "droplet_plin5", "droplet_plin5_abhd5", "droplet_plin5_pnpla2", "droplet_plin5_ps155",
    )
)
route = DropletBarrier(
    coat=plin5, cofactor=abhd5, with_cofactor=with_abhd5, enzyme=lipase, with_enzyme=with_atgl,
    kinase=pka, marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c,
).named("l05b_plin5_droplet_barrier")
parts: tuple[Component, ...] = (
    route,
    synthesis(plin5, 0 * U / T, source="Optional PLIN5 input for oxidative tissue. No Translation makes it."),
    degradation(plin5, 0.05 / T, source="Assumed 20 T lifetime of unoccupied, unmarked PLIN5."),
    Access(pool=plin5).named("l05b_plin5_access"),
)
# Held ABHD5 and PNPLA2 are outside their own first-order loss until released.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
