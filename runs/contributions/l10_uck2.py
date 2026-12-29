"""A second salvage isoform shares one pocket between two nucleosides.

Compare UMP delivery to CMPK1 at fixed uridine and rising cytidine
from NT5C3A. Each salvage extent retains one pyrimidine and spends one
ATP. The competing UCK1 reactions keep their original dilute limits.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ump
from runs.contributions.l06_st6galnac2 import cytosolic_cmp
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_nt5c3a import cytidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NucleosideSelection(Component):
    source = (
        "Q9BZX2 RHEA:16825, PMID 11306702 recombinant human UCKs. "
        "Borrow UCK2 comparator Km values annotated to PMID 35583288 "
        "(uridine 207.3, cytidine 25.07 micromolar) using l11_nt5c3a "
        "scale 100 micromolar/U. Assume equal 1/T turnover, competitive "
        "occupancy, 1 U ATP midpoint, sufficient Mg and low feedback."
    )
    enzyme: Stock = reads_amount(U)
    u: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _u = u / (2.073 * U)
    _c = c / (0.2507 * U)
    _rate = turnover * enzyme * atp / (1 * U + atp) / (1 + _u + _c)
    uridyl = cycle(rate=_rate * _u, per_cycle=[move(1, u, ump), move(1, atp, adp)], publish_extent=True)
    cytidyl = cycle(rate=_rate * _c, per_cycle=[move(1, c, cmp), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_uck2_sites", U)
reaction = NucleosideSelection(enzyme=active, u=uridine, c=cytidine, ump=ump,
                               cmp=cytosolic_cmp, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction, Access(pool=cytidine).named("cytosolic_cytidine_access"),
    synthesis(active, 0 * U / T, source="Optional UCK2 cohort at matched UCK1 supply."),
    degradation(active, 0.05 / T, source="Borrow UCK1 20 T illustrative lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
