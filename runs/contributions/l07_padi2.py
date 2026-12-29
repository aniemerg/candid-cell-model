"""A finite R1810 cohort links PADI2 activity to Pol II pause release.

Q9Y2J8 RHEA:18089. PMID 30472187 reports human nuclear PADI2-dependent
CTD citrullination and P-TEFb interaction. Restrict to a competent
calcium-loaded nuclear subfraction. No free citrulline generated.
At the beginning of a pause pulse allocate e.g. 0.25 U R1810 sites
within 1 U paused polymerase. The sites count labels, never additional
polymerases. Assume fast mixing between rounds. No replenishment
of the unmodified site allocation. One ammonium enters the cytosolic
pool by rapid exchange per label.

Compare equal exposed sites with 0 and 0.5 U active PADI2. Track
productive entry and TTF2 loss of the remaining paused polymerase.
Count Cit-paused once in polymerase totals. After release keep the
mark as a label-only record. Do not recycle a citrulline to arginine.
The extra kinetic distinction lasts for the first encounter only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l07_cdk9 import active_t2b, t2b_fraction
from runs.contributions.l12_upb1 import ammonium
from runs.nuclear_inventory import cell, nucleus


class CtDeimination(Component):
    source = (
        "PMID 30472187. At reference 1 U exchangeable polymerase assume "
        "random encounters of competent sites with paused complexes, "
        "0.5/T marking at unit enzyme and full pause. Water implicit."
    )
    enzyme: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=activity * enzyme * sites * paused,
        per_cycle=[move(1, paused, modified), spend(1, sites), form(1, nitrogen)],
        publish_extent=True,
    )


class CitPauseRelease(Component):
    source = (
        "PMID 30472187. Assume commitment to productive entry and "
        "twofold basal P-TEFb engagement for this cohort. Retain the "
        "original BRD4 term and implicit ATP as in accessibility."
    )
    paused: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    record: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    release = cycle(
        rate=(gain * ac.elongation.basal * (
            (1 - t2b_fraction) + ac.elongation.relative_activity * kinase
        ) + ac.elongation.enhancement * recruited) * paused,
        per_cycle=[move(1, paused, productive), form(1, record)], publish_extent=True,
    )


active = cell.stock(nucleus, "nuclear_ca_padi2", U)
sites = cell.stock(nucleus, "pol_ii_r1810_eligible", U)
modified = cell.stock(nucleus, "paused_pol_ii_cit1810", U)
record = cell.stock(nucleus, "released_cit1810_labels", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (active, sites, modified, record)}
writer = CtDeimination(enzyme=active, paused=ac.paused, sites=sites, modified=modified, nitrogen=ammonium)
release = CitPauseRelease(
    paused=modified, productive=ac.productive, recruited=ac.brd4_bound, kinase=active_t2b, record=record,
)
parts: tuple[Component, ...] = (
    writer, release,
    pt.synthesis(active, 0 * U / T, source="Optional calcium-competent nuclear arrival."),
    pt.degradation(active, 0.1 / T, source="Borrow 10 T active CTD regulator lifetime from CDK13."),
)
