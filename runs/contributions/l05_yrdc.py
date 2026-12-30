"""Supply the existing KEOPS reaction from cytosolic YRDC.

Reactome R-HSA-6784494. UniProt Q86U90 EC 2.7.7.87 and PMID 29760464
support the TC-AMP intermediate. Model the cytosolic population only,
using the same bicarbonate as CAD. Assume rapid CO2 equilibration,
buffered water and protons, and negligible TC-AMP hydrolysis during
handoff. One Thr and one bicarbonate carbon enter the transferred group.
One ATP contributes AMP to TC-AMP and releases PPi.

For a supply-limited comparison start the existing donor at zero and
supply Thr and bicarbonate. Compare positive YRDC versus zero activity
at fixed KEOPS clients. Newly formed donor equals remaining TC-AMP plus
the two KEOPS transfer extents. Follow CDKAL1 and initiator delivery.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05_keops import donor
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DonorProduction(Component):
    source = (
        "Assume low substrate loading and a 1/T turnover at unit Thr, "
        "bicarbonate and ATP. At 0.25 U enzyme this replaces the standard "
        "1 U donor cohort in 4 T with maintained substrates."
    )
    enzyme: Stock = reads_amount(U)
    thr: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    activate = cycle(
        rate=activity * enzyme * thr * base * atp,
        per_cycle=[spend(1, thr), spend(1, base), move(1, atp, activated), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_yrdc", U)
thr = cell.stock(cytosol, "threonine", U)
production = DonorProduction(enzyme=active, thr=thr, base=bicarbonate, atp=atp_c, activated=donor, ppi=ppi)
supply = synthesis(active, 0.025 * U / T, source="Assume steady arrival matching 0.25 U KEOPS.")
loss = degradation(active, 0.1 / T, source="Borrow CDKAL1's 10 T lifetime.")
parts: tuple[Component, ...] = (production, supply, loss)
start: dict[Stock, Quantity] = {active: 0.25 * U, thr: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_yrdc = measured_lifetime("YRDC", active)
parts = life_yrdc.renew(parts)
start.update(life_yrdc.start)
