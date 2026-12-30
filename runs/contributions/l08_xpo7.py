"""Q9UIA9, PMID 15282546, RhoGAP1 nuclear export. PMID 9338791
supports a RhoA-GAP catalytic complex. Treat a nuclear ARHGAP1 pulse
as competent for membrane access after release. No claim of exclusive
substrate specificity or constitutive activation.

Use one cargo per receptor with the same provisional Ran cycle as
XPO4 by analogy. Track one Ran phosphate per completed GAP reset and one additional phosphate
per RhoA reset. The GDP remains on RhoA. DIAPH1 reads remaining RhoA-GTP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l05_xpot as x
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions.l08_ranbp1 import bp, pair
from runs.contributions.l08_xpo4 import RanCargoExport
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ExportedGap(Component):
    source = (
        "Borrow 1/(U T) from ARHGAP18, with recruitment and relief of "
        "autoinhibition absorbed into the accessible cytosolic amount."
    )
    enzyme: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * enzyme * active,
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)


cargo = cell.stock(nucleus, "nuclear_arhgap1", U)
receptor = cell.stock(nucleus, "xpo7", U)
loaded = cell.stock(nucleus, "xpo7_ran_gtp_arhgap1", U)
arrived = cell.stock(cytosol, "arrived_xpo7_ran_gtp_arhgap1", U)
gap = cell.stock(cytosol, "active_arhgap1", U)
export = RanCargoExport(cargo=cargo, receptor=receptor, ran=x.ran_gtp, loaded=loaded,
                        pore=resident, primed=primed, arrived=arrived, bp=bp, pair=pair,
                        delivered=gap).named("xpo7_export")
route = ExportedGap(enzyme=gap, active=signal, resting=membrane, pi=x.phosphate_c)
parts: tuple[Component, ...] = (
    export, route, Access(pool=signal).named("rhoa_gtp_access"),
    synthesis(gap, 0 * U / T, source="Redistribution pulse without new translation."),
    degradation(gap, 0.1 / T, source="Assume 10 T lifetime as for ARHGAP18."),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, receptor: 1 * U, loaded: 0 * U, arrived: 0 * U, gap: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_arhgap1 = measured_lifetime("ARHGAP1", gap)
parts = life_arhgap1.renew(parts)
start.update(life_arhgap1.start)
