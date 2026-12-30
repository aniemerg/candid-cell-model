"""SLC25A36 exchanges three uridylates against CTP.

Q96CQ1, PMID 25320081. Model an inner membrane exchange with rapid equilibration between
the intermembrane space and cytosol. Use the same sites as the CMP
counterexchange in l03_slc25a36 and deoxynucleotides in l08_pync2.
Available CTP feeds POLRMT and TRNT1. Reconstitution does not set the
rates of these mixed exchanges. Omit uniport and assume a constant
electrical driving contribution. Do not assign the flux to SLC25A33.

Matrix UTP is shared with SLC25A33. UDP can participate in NME6
turnover when that arm is present. REXO2 returns matrix UMP. The
cytosolic endpoints support TPK1-associated nucleotide exchange,
glycan turnover and UMP salvage. No phosphate is removed in transit.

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
from runs.contributions.l02_glycan import udp as udp_outer
from runs.contributions.l03_rexo2 import ump as ump_inner
from runs.contributions.l03_slc25a36 import active as carrier
from runs.contributions.l03_slc25a36 import ctp_m as ctp_inner
from runs.contributions.l06_tpk1 import utp as utp_outer
from runs.contributions.l08_pync1 import matrix_utp as utp_inner
from runs.contributions.l12_sgpl1 import ctp as ctp_outer
from runs.contributions.met_matrix_udp import udp as udp_inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange73531(Component):
    source = (
        "RHEA:73531. Forward CTP inward for UTP outward. "
        "Assume shared 0.5 U midpoints and symmetric 1/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    ctp_outer: Stock = reads_amount(U)
    ctp_inner: Stock = reads_amount(U)
    utp_outer: Stock = reads_amount(U)
    utp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * ctp_outer / (half + ctp_outer)
              * utp_inner / (half + utp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, ctp_outer), spend(1, utp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_outer), form(1, utp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_inner), form(1, utp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * ctp_inner / (half + ctp_inner)
              * utp_outer / (half + utp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, ctp_inner), spend(1, utp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_inner), form(1, utp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_outer), form(1, utp_inner)],
        publish_extent=True,
    )


class Exchange73583(Component):
    source = (
        "RHEA:73583. Forward CTP inward for UDP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    ctp_outer: Stock = reads_amount(U)
    ctp_inner: Stock = reads_amount(U)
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
              * ctp_outer / (half + ctp_outer)
              * udp_inner / (half + udp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, ctp_outer), spend(1, udp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_outer), form(1, udp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_inner), form(1, udp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * ctp_inner / (half + ctp_inner)
              * udp_outer / (half + udp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, ctp_inner), spend(1, udp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_inner), form(1, udp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_outer), form(1, udp_inner)],
        publish_extent=True,
    )


class Exchange73587(Component):
    source = (
        "RHEA:73587. Forward CTP inward for UMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    ctp_outer: Stock = reads_amount(U)
    ctp_inner: Stock = reads_amount(U)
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
              * ctp_outer / (half + ctp_outer)
              * ump_inner / (half + ump_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, ctp_outer), spend(1, ump_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_outer), form(1, ump_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_inner), form(1, ump_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * ctp_inner / (half + ctp_inner)
              * ump_outer / (half + ump_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, ctp_inner), spend(1, ump_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_inner), form(1, ump_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_outer), form(1, ump_inner)],
        publish_extent=True,
    )


loaded_forward_73531 = cell.stock(matrix, "carrier_pair_73531_forward", U)
loaded_reverse_73531 = cell.stock(matrix, "carrier_pair_73531_reverse", U)
loaded_forward_73583 = cell.stock(matrix, "carrier_pair_73583_forward", U)
loaded_reverse_73583 = cell.stock(matrix, "carrier_pair_73583_reverse", U)
loaded_forward_73587 = cell.stock(matrix, "carrier_pair_73587_forward", U)
loaded_reverse_73587 = cell.stock(matrix, "carrier_pair_73587_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73531(
        carrier=carrier,
        ctp_outer=ctp_outer,
        ctp_inner=ctp_inner,
        utp_outer=utp_outer,
        utp_inner=utp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73531,
        loaded_reverse=loaded_reverse_73531,
    ).named("met_exchange_73531"),
    Exchange73583(
        carrier=carrier,
        ctp_outer=ctp_outer,
        ctp_inner=ctp_inner,
        udp_outer=udp_outer,
        udp_inner=udp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73583,
        loaded_reverse=loaded_reverse_73583,
    ).named("met_exchange_73583"),
    Exchange73587(
        carrier=carrier,
        ctp_outer=ctp_outer,
        ctp_inner=ctp_inner,
        ump_outer=ump_outer,
        ump_inner=ump_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73587,
        loaded_reverse=loaded_reverse_73587,
    ).named("met_exchange_73587"),
    Access(pool=loaded_forward_73531, ceiling=2 / T).named("met_loaded_forward_73531_access"),
    Access(pool=loaded_reverse_73531, ceiling=2 / T).named("met_loaded_reverse_73531_access"),
    Access(pool=loaded_forward_73583, ceiling=2 / T).named("met_loaded_forward_73583_access"),
    Access(pool=loaded_reverse_73583, ceiling=2 / T).named("met_loaded_reverse_73583_access"),
    Access(pool=loaded_forward_73587, ceiling=2 / T).named("met_loaded_forward_73587_access"),
    Access(pool=loaded_reverse_73587, ceiling=2 / T).named("met_loaded_reverse_73587_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_73531: 0 * U,
    loaded_reverse_73531: 0 * U,
    loaded_forward_73583: 0 * U,
    loaded_reverse_73583: 0 * U,
    loaded_forward_73587: 0 * U,
    loaded_reverse_73587: 0 * U,
}
