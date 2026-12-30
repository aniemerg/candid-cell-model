"""A finite endosomal RAB35 pulse competes for GTP with eIF2 and cyclase.

Q4KMP7 row 460819 (IMP) associates TBC1D10B with retrograde transport
without identifying the Rab. Track recycling competence separately from
Golgi arrival. No assignment of RAB35 to the AP-5 or VPS26B route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab35Switch(Component):
    source = (
        "Q4KMP7 row 460814 (IDA), doi:10.1111/tra.12907 review of "
        "TBC1D10B substrates. PMID 20159556, DENND1A exchange and "
        "Rab35-dependent endosomal exit. Approximate GTP-bound Rab as "
        "recycling competent. Exchange displaces one GDP, hydrolysis "
        "retains GDP on Rab and releases phosphate. Assume equal 1/T "
        "initial hazards at unit enzyme and GTP, as in l11_iqsec1."
    )
    gap: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(
        rate=exchange * gef * inactive * donor,
        per_cycle=[move(1, inactive, active), move(1, donor, displaced)],
        publish_extent=True,
    )
    reset = cycle(rate=hydrolysis * gap * active,
                  per_cycle=[move(1, active, inactive), form(1, pi)], publish_extent=True)


gap = cell.stock(cytosol, "endosomal_tbc1d10b", U)
gef = cell.stock(cytosol, "endosomal_dennd1a", U)
inactive = cell.stock(cytosol, "rab35_gdp", U)
active = cell.stock(cytosol, "rab35_gtp", U)
switch = Rab35Switch(
    gap=gap, gef=gef, inactive=inactive, active=active, donor=gtp, displaced=gdp, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    switch,
    *(part for enzyme in (gap, gef) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady recruitment at one U."),
        degradation(enzyme, 0.1 / T, source="Borrow 10 T active lifetime from l10_cyclase."),
    )),
)
# Add GDP-loaded Rab explicitly. Active + inactive stays equal to that pulse.
start: dict[Stock, Quantity] = {gap: 1 * U, gef: 1 * U, inactive: 0 * U, active: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_tbc1d10b = measured_lifetime("TBC1D10B", gap)
parts = life_tbc1d10b.renew(parts)
start.update(life_tbc1d10b.start)
