"""ER AXER exchanges ATP against luminal UDP and UTP.

P78383, PMID 35041824. Use the ER lumen convention of l10_adpgk. Cytosolic ATP import
is the reference direction only. Keep both membrane sides separate.
Occupancy competes with ADP export using the same AXER sites. No
ATP hydrolysis is charged to transport. Any subsequent luminal
adenylate turnover belongs to the consuming enzyme.

UGGT2 releases luminal UDP, which ENTPD5 can also process. ATP
delivery through AXER returns intact UDP to cytosolic rephosphorylation.
Luminal UTP starts empty. Reverse exchange can populate it without
assuming that free UTP and a UDP-sugar are interchangeable.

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
from runs.contributions.l02_glycan import udp as udp_outer
from runs.contributions.l02_uggt2 import udp as udp_inner
from runs.contributions.l06_tpk1 import utp as utp_outer
from runs.contributions.l10_adpgk import atp_er as atp_inner
from runs.contributions.l10_adpgk import axer as carrier
from runs.contributions.l10_exchange import atp_c as atp_outer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Exchange73707(Component):
    source = (
        "RHEA:73707. Forward ATP inward for UDP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    atp_outer: Stock = reads_amount(U)
    atp_inner: Stock = reads_amount(U)
    udp_outer: Stock = reads_amount(U)
    udp_inner: Stock = reads_amount(U)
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
              * udp_inner / (half + udp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, atp_outer), spend(1, udp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, atp_outer), form(1, udp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, atp_inner), form(1, udp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * atp_inner / (half + atp_inner)
              * udp_outer / (half + udp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, atp_inner), spend(1, udp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, atp_inner), form(1, udp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, atp_outer), form(1, udp_inner)],
        publish_extent=True,
    )


class Exchange73711(Component):
    source = (
        "RHEA:73711. Forward ATP inward for UTP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    atp_outer: Stock = reads_amount(U)
    atp_inner: Stock = reads_amount(U)
    utp_outer: Stock = reads_amount(U)
    utp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.25 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * atp_outer / (half + atp_outer)
              * utp_inner / (half + utp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, atp_outer), spend(1, utp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, atp_outer), form(1, utp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, atp_inner), form(1, utp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * atp_inner / (half + atp_inner)
              * utp_outer / (half + utp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, atp_inner), spend(1, utp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, atp_inner), form(1, utp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, atp_outer), form(1, utp_inner)],
        publish_extent=True,
    )


utp_inner = cell.stock(cytosol, "er_luminal_utp", U)
loaded_forward_73707 = cell.stock(cytosol, "carrier_pair_73707_forward", U)
loaded_reverse_73707 = cell.stock(cytosol, "carrier_pair_73707_reverse", U)
loaded_forward_73711 = cell.stock(cytosol, "carrier_pair_73711_forward", U)
loaded_reverse_73711 = cell.stock(cytosol, "carrier_pair_73711_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73707(
        carrier=carrier,
        atp_outer=atp_outer,
        atp_inner=atp_inner,
        udp_outer=udp_outer,
        udp_inner=udp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73707,
        loaded_reverse=loaded_reverse_73707,
    ).named("met_exchange_73707"),
    Exchange73711(
        carrier=carrier,
        atp_outer=atp_outer,
        atp_inner=atp_inner,
        utp_outer=utp_outer,
        utp_inner=utp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73711,
        loaded_reverse=loaded_reverse_73711,
    ).named("met_exchange_73711"),
    Access(pool=loaded_forward_73707, ceiling=2 / T).named("met_loaded_forward_73707_access"),
    Access(pool=loaded_reverse_73707, ceiling=2 / T).named("met_loaded_reverse_73707_access"),
    Access(pool=loaded_forward_73711, ceiling=2 / T).named("met_loaded_forward_73711_access"),
    Access(pool=loaded_reverse_73711, ceiling=2 / T).named("met_loaded_reverse_73711_access"),
)
start: dict[Stock, Quantity] = {
    utp_inner: 0 * U,
    loaded_forward_73707: 0 * U,
    loaded_reverse_73707: 0 * U,
    loaded_forward_73711: 0 * U,
    loaded_reverse_73711: 0 * U,
}
