"""Q9HD20 RHEA:66168. PMID 32973005 supports ER dislocation
of mistargeted mitochondrial tail anchors. Test human FIS1 as
a conditional client by analogy to yeast Fis1 mistargeting.
Separate extraction and successful retargeting. No assumption
that ATP13A1 inserts proteins into mitochondria.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_tbc1d15 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailAnchorRecovery(Component):
    source = (
        "One ATP per ER extraction with buffered Mg, water and protons. "
        "Use cytosol index for membrane faces. Assume permissive soluble "
        "chaperones and outer membrane insertion capacity. Select a "
        "recoverable cohort. Use unit ATP midpoint and one T each "
        "for saturated extraction at unit enzyme and subsequent delivery."
    )
    pump: Stock = reads_amount(U)
    misplaced: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    arrival = parameter(1 / T, nonnegative=True)
    extract = cycle(
        rate=activity * pump * misplaced * atp / (1 * U + atp),
        per_cycle=[move(1, misplaced, soluble), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    retarget = flow(source=soluble, target=inserted, rate=arrival * soluble, publish_total=True)


active = cell.stock(cytosol, "er_atp13a1", U)
misplaced = cell.stock(cytosol, "er_inserted_fis1", U)
released = cell.stock(cytosol, "chaperoned_fis1", U)
route = TailAnchorRecovery(pump=active, misplaced=misplaced, soluble=released, inserted=site,
                           atp=atp_c, adp=adp_c, pi=phosphate_c)
# PMID 29449567 Data 2 row 408, human nondividing hepatocyte mean
# 55.708 and 54.253 h. Map to active ER pool with local 10 min/T.
loss = 0.693147 / (54.9805 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Balance one U mature ER pump."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Vary pump at fixed misplaced input. Count FIS1 as ER plus released
# plus free sites and TBC1D15-bound sites during RAB7A reset.
start: dict[Stock, Quantity] = {active: 1 * U, misplaced: 0 * U, released: 0 * U}
