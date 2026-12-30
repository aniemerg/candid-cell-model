"""Golgi SLC35A1 can return AMP or UMP for CMP-Neu5Ac.

P78382, PMID 12682060. Use the Golgi inventory convention of l03_dystroglycan, with
luminal amounts separate from cytosolic amounts. Retain one intact
CMP-Neu5Ac molecule per occupied site. Reserve SLC35A1 from its CMP
exchange route during each alternative cycle. Glycan modification
and CMP release occur only at the downstream sialyltransferases.

Luminal AMP from BPNT2 and UMP from glycosylation turnover
provide alternative counter-substrates. Competition for UMP affects
other Golgi sugar nucleotide importers. Exported monophosphates join
existing cytosolic salvage. Do not assume their affinity equals CMP.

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
from runs.contributions.l02_dolichol import ump as ump_outer
from runs.contributions.l03_gale import counter as ump_inner
from runs.contributions.l05_dtd1 import amp as amp_outer
from runs.contributions.l06_st6galnac2 import carrier
from runs.contributions.l06_st6galnac2 import cytosolic_donor as cmp_neu5ac_outer
from runs.contributions.l06_st6galnac2 import donor as cmp_neu5ac_inner
from runs.contributions.l11_bpnt2 import amp as amp_inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Exchange74639(Component):
    source = (
        "RHEA:74639. Forward CMP-Neu5Ac inward for AMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    cmp_neu5ac_outer: Stock = reads_amount(U)
    cmp_neu5ac_inner: Stock = reads_amount(U)
    amp_outer: Stock = reads_amount(U)
    amp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * cmp_neu5ac_outer / (half + cmp_neu5ac_outer)
              * amp_inner / (half + amp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, cmp_neu5ac_outer), spend(1, amp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, cmp_neu5ac_outer), form(1, amp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, cmp_neu5ac_inner), form(1, amp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * cmp_neu5ac_inner / (half + cmp_neu5ac_inner)
              * amp_outer / (half + amp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, cmp_neu5ac_inner), spend(1, amp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, cmp_neu5ac_inner), form(1, amp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, cmp_neu5ac_outer), form(1, amp_inner)],
        publish_extent=True,
    )


class Exchange74643(Component):
    source = (
        "RHEA:74643. Forward CMP-Neu5Ac inward for UMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    cmp_neu5ac_outer: Stock = reads_amount(U)
    cmp_neu5ac_inner: Stock = reads_amount(U)
    ump_outer: Stock = reads_amount(U)
    ump_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.25 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * cmp_neu5ac_outer / (half + cmp_neu5ac_outer)
              * ump_inner / (half + ump_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, cmp_neu5ac_outer), spend(1, ump_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, cmp_neu5ac_outer), form(1, ump_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, cmp_neu5ac_inner), form(1, ump_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * cmp_neu5ac_inner / (half + cmp_neu5ac_inner)
              * ump_outer / (half + ump_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, cmp_neu5ac_inner), spend(1, ump_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, cmp_neu5ac_inner), form(1, ump_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, cmp_neu5ac_outer), form(1, ump_inner)],
        publish_extent=True,
    )


loaded_forward_74639 = cell.stock(cytosol, "carrier_pair_74639_forward", U)
loaded_reverse_74639 = cell.stock(cytosol, "carrier_pair_74639_reverse", U)
loaded_forward_74643 = cell.stock(cytosol, "carrier_pair_74643_forward", U)
loaded_reverse_74643 = cell.stock(cytosol, "carrier_pair_74643_reverse", U)
parts: tuple[Component, ...] = (
    Exchange74639(
        carrier=carrier,
        cmp_neu5ac_outer=cmp_neu5ac_outer,
        cmp_neu5ac_inner=cmp_neu5ac_inner,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_74639,
        loaded_reverse=loaded_reverse_74639,
    ).named("met_exchange_74639"),
    Exchange74643(
        carrier=carrier,
        cmp_neu5ac_outer=cmp_neu5ac_outer,
        cmp_neu5ac_inner=cmp_neu5ac_inner,
        ump_outer=ump_outer,
        ump_inner=ump_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_74643,
        loaded_reverse=loaded_reverse_74643,
    ).named("met_exchange_74643"),
    Access(pool=loaded_forward_74639, ceiling=2 / T).named("met_loaded_forward_74639_access"),
    Access(pool=loaded_reverse_74639, ceiling=2 / T).named("met_loaded_reverse_74639_access"),
    Access(pool=loaded_forward_74643, ceiling=2 / T).named("met_loaded_forward_74643_access"),
    Access(pool=loaded_reverse_74643, ceiling=2 / T).named("met_loaded_reverse_74643_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_74639: 0 * U,
    loaded_reverse_74639: 0 * U,
    loaded_forward_74643: 0 * U,
    loaded_reverse_74643: 0 * U,
}
