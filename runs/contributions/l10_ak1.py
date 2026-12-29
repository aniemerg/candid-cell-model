"""Cytosolic AK1 connects adenylate buffering to dADP allocation.

Compare NDPK use and AMPK input across dAMP pulses. Track ribose
and deoxyribose adenylates separately. Each exchange preserves both
counts and the total number of bound phosphates. Matrix dAMP remains
separate. AK6 and AK8 retain their own active cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualAdenylateExchange(Component):
    source = (
        "P00568 RHEA:24036, PMID 21080915 human isozyme comparison "
        "with ATP donor. Borrow apparent AMP and dAMP Km 2.4 and 18.1 "
        "mM at AK8 scale 1 mM/U. Assume 1 U ATP midpoint, same 0.3/T "
        "maximum as AK6 and unit equilibrium ratios with buffered Mg. "
        "Both substrate pairs compete in one reversible denominator."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    ddi: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    _weight = 2.4 / 18.1
    _scale = turnover * enzyme / (
        (2.4 * U + mono + _weight * deoxy) * (1 * U + tri) + di * (di + _weight * ddi)
    )
    buffer = cycle(rate=_scale * mono * tri,
                   per_cycle=[spend(1, mono), spend(1, tri), form(2, di)], publish_extent=True)
    restore = cycle(rate=_scale * di * di,
                    per_cycle=[spend(2, di), form(1, mono), form(1, tri)], publish_extent=True)
    salvage = cycle(rate=_scale * _weight * deoxy * tri,
                    per_cycle=[move(1, deoxy, ddi), move(1, tri, di)], publish_extent=True)
    return_d = cycle(rate=_scale * _weight * ddi * di,
                     per_cycle=[move(1, ddi, deoxy), move(1, di, tri)], publish_extent=True)


active = cell.stock(cytosol, "active_ak1", U)
damp = cell.stock(cytosol, "damp", U)
reaction = DualAdenylateExchange(enzyme=active, mono=amp, deoxy=damp, di=adp_c, ddi=dadp, tri=atp_c)
parts: tuple[Component, ...] = (
    reaction, Access(pool=dadp).named("cytosolic_dadp_access"),
    synthesis(active, 0.05 * U / T, source="Assume unit active site maintenance."),
    degradation(active, 0.05 / T, source="Borrow AK6 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, damp: 0 * U}
