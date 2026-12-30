"""ER AXER exchanges ATP against a separate dATP population.

P78383, PMID 35041824. Use the ER lumen convention of l10_adpgk. Cytosolic ATP import
is the reference direction only. Keep both membrane sides separate.
Occupancy competes with ADP export using the same AXER sites. No
ATP hydrolysis is charged to transport. Any subsequent luminal
adenylate turnover belongs to the consuming enzyme.

Permit reverse flux from cytosolic dATP to an initially empty
ER lumen when luminal ATP is available. The cytosolic end is shared
with RRM1 feedback. Preserve one deoxyribose and one ribose and
leave further luminal dATP use unresolved.

Track a loaded exchange as one carrier, one cargo from each side and
any explicitly coupled ions. This effective intermediate reserves
both amounts through passage and does not imply two physical pockets.
Retreat restores the input pair to its original sides. Only delivery
counts towards an exchange extent. Existing turnover applies to free
sites. No extra carrier supply or unpaired uniport is added.

Assume comparable accessible volumes, symmetric encounters, separate
midpoints for each cargo set to the same illustrative scale, and
2/T access for competing exit routes. Rates are replaceable choices
on the order of the existing transport rates. Empty new pools indicate
unknown supply. The reconstitution studies do not set in-cell fluxes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_rrm1 import datp as datp_outer
from runs.contributions.l10_adpgk import atp_er as atp_inner
from runs.contributions.l10_adpgk import axer as carrier
from runs.contributions.l10_exchange import atp_c as atp_outer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Exchange73715(Component):
    source = (
        "RHEA:73715. Forward ATP inward for dATP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    atp_outer: Stock = reads_amount(U)
    atp_inner: Stock = reads_amount(U)
    datp_outer: Stock = reads_amount(U)
    datp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * atp_outer / (half + atp_outer)
              * datp_inner / (half + datp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, atp_outer), spend(1, datp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, atp_outer), form(1, datp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, atp_inner), form(1, datp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * atp_inner / (half + atp_inner)
              * datp_outer / (half + datp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, atp_inner), spend(1, datp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, atp_inner), form(1, datp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, atp_outer), form(1, datp_inner)],
        publish_extent=True,
    )


datp_inner = cell.stock(cytosol, "er_luminal_datp", U)
loaded_forward_73715 = cell.stock(cytosol, "carrier_pair_73715_forward", U)
loaded_reverse_73715 = cell.stock(cytosol, "carrier_pair_73715_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73715(
        carrier=carrier,
        atp_outer=atp_outer,
        atp_inner=atp_inner,
        datp_outer=datp_outer,
        datp_inner=datp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73715,
        loaded_reverse=loaded_reverse_73715,
    ).named("met_exchange_73715"),
    Access(pool=loaded_forward_73715, ceiling=2 / T).named("met_loaded_forward_73715_access"),
    Access(pool=loaded_reverse_73715, ceiling=2 / T).named("met_loaded_reverse_73715_access"),
)
start: dict[Stock, Quantity] = {
    datp_inner: 0 * U,
    loaded_forward_73715: 0 * U,
    loaded_reverse_73715: 0 * U,
}
