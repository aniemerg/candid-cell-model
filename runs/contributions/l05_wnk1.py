"""Q9H4A3. PMID 19739668 gives apparent ATP Km 52 micromolar
and OSR1 peptide Km 68.4 micromolar. Assume 100 micromolar/U
locally and use the latter as a proxy for intact OXSR1 recruitment.
PMC1479760 supports WNK1 activation of OSR1 and three NKCC1 marks.
Count one effective T-loop phosphate. Buffer Mg, protons and ionic
state. Assume only free WNK1 is available and kinase competent during
a pulse. EMC2 binding could restrict access, an illustrative coupling.

Vary EMC2 at fixed WNK1 and resting OXSR1. Compare salt uptake via
the shared NKCC1 pool. Each new marked transporter costs three ATP
beyond OXSR1 priming. Count EMC2-bound WNK1 in total enzyme.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_emc_assembly import wnk
from runs.contributions.l08_wnk3 import active, transporter
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Oxsr1(Component):
    source = "Assume independent saturation and 1/T maximal priming. Borrow SPAK marking scale."
    free: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    nkcc: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    marking = parameter((1 / 3) / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=turnover * free * resting / (0.684 * U + resting) * atp / (0.52 * U + atp),
        per_cycle=[move(1, resting, primed), move(1, atp, adp)], publish_extent=True,
    )
    activate = cycle(rate=marking * primed * nkcc * atp,
                     per_cycle=[move(1, nkcc, marked), move(3, atp, adp)], publish_extent=True)


idle = cell.stock(cytosol, "resting_oxsr1", U)
kinase = cell.stock(cytosol, "active_phospho_oxsr1", U)
parts: tuple[Component, ...] = (
    Oxsr1(free=wnk, resting=idle, primed=kinase, nkcc=transporter, marked=active, atp=atp_c, adp=adp_c),
    Access(pool=wnk).named("wnk1_access"),
    Access(pool=idle).named("oxsr1_activation_access"),
    # Loss shares active OXSR1 with RELL2 docking in l02_rell2.
    Access(pool=kinase).named("active_oxsr1_access"),
    *(synthesis(s, 0 * U / T, source="Optional pulse in a transporter-expressing cell.") for s in (wnk, idle)),
    *(degradation(s, 0.1 / T, source="Assume SPAK 10 T residence.") for s in (wnk, idle, kinase)),
)
start: dict[Stock, Quantity] = {idle: 0 * U, kinase: 0 * U}
