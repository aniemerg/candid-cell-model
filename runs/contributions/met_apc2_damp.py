"""APC2 links matrix dAMP exchange to ADP and phosphate.

Q9BV35, PMID 15123600. Use the APC2 population of l03_slc25a24 on the inner mitochondrial
membrane. Assume rapid outer membrane equilibration. Binding requires
external calcium with a borrowed 1 U midpoint. Calcium does not cross.
Occupied sites compete with MgATP import for matrix phosphate. The
human reconstitution motivates substrate pairing, without providing
a calibrated cellular direction or a rate for this comparison.

DGUOK can supply deoxyadenylate in the matrix. ADP entry against
dAMP consumes one gradient equivalent. The dAMP versus phosphate
exchange does not. Preserve the deoxyribose separately from the
ribose of ADP. Cytosolic dAMP can reenter AK1 turnover.

Count one available gradient equivalent per H+ transferred into the
buffered matrix, following l10_respiration. Hold these equivalents in
the forward loaded state until delivery or retreat. Reverse exchange
restores them. Assume independent 1 U factors for H+ availability.
This is proton bookkeeping, without a quantitative voltage model.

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
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_slc25a24 import apc2 as carrier
from runs.contributions.l06_dguok import damp as damp_inner
from runs.contributions.l10_ak1 import damp as damp_outer
from runs.contributions.l10_exchange import adp_c as adp_outer
from runs.contributions.l10_exchange import adp_m as adp_inner
from runs.contributions.l10_nak import phosphate_c as pi_outer
from runs.contributions.l10_respiration import gradient as drive
from runs.contributions.l10_respiration import phosphate as pi_inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange73675(Component):
    source = (
        "RHEA:73675. Forward ADP inward for dAMP outward, coupled to 1 H+ inward. "
        "Assume shared 0.5 U midpoints and symmetric 1/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    adp_outer: Stock = reads_amount(U)
    adp_inner: Stock = reads_amount(U)
    damp_outer: Stock = reads_amount(U)
    damp_inner: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * adp_outer / (half + adp_outer)
              * damp_inner / (half + damp_inner)
              * calcium / (1 * U + calcium)
              * drive / (1 * U + drive)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, adp_outer), spend(1, damp_inner), spend(1, drive)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_outer), form(1, damp_inner), form(1, drive)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_inner), form(1, damp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * adp_inner / (half + adp_inner)
              * damp_outer / (half + damp_outer)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, adp_inner), spend(1, damp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_inner), form(1, damp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_outer), form(1, damp_inner), form(1, drive)],
        publish_extent=True,
    )


class Exchange73687(Component):
    source = (
        "RHEA:73687. Forward dAMP inward for Pi outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    damp_outer: Stock = reads_amount(U)
    damp_inner: Stock = reads_amount(U)
    pi_outer: Stock = reads_amount(U)
    pi_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * damp_outer / (half + damp_outer)
              * pi_inner / (half + pi_inner)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, damp_outer), spend(1, pi_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, damp_outer), form(1, pi_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, damp_inner), form(1, pi_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * damp_inner / (half + damp_inner)
              * pi_outer / (half + pi_outer)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, damp_inner), spend(1, pi_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, damp_inner), form(1, pi_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, damp_outer), form(1, pi_inner)],
        publish_extent=True,
    )


loaded_forward_73675 = cell.stock(matrix, "carrier_pair_73675_forward", U)
loaded_reverse_73675 = cell.stock(matrix, "carrier_pair_73675_reverse", U)
loaded_forward_73687 = cell.stock(matrix, "carrier_pair_73687_forward", U)
loaded_reverse_73687 = cell.stock(matrix, "carrier_pair_73687_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73675(
        carrier=carrier,
        adp_outer=adp_outer,
        adp_inner=adp_inner,
        damp_outer=damp_outer,
        damp_inner=damp_inner,
        drive=drive,
        calcium=calcium,
        loaded_forward=loaded_forward_73675,
        loaded_reverse=loaded_reverse_73675,
    ).named("met_exchange_73675"),
    Exchange73687(
        carrier=carrier,
        damp_outer=damp_outer,
        damp_inner=damp_inner,
        pi_outer=pi_outer,
        pi_inner=pi_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73687,
        loaded_reverse=loaded_reverse_73687,
    ).named("met_exchange_73687"),
    Access(pool=loaded_forward_73675, ceiling=2 / T).named("met_loaded_forward_73675_access"),
    Access(pool=loaded_reverse_73675, ceiling=2 / T).named("met_loaded_reverse_73675_access"),
    Access(pool=loaded_forward_73687, ceiling=2 / T).named("met_loaded_forward_73687_access"),
    Access(pool=loaded_reverse_73687, ceiling=2 / T).named("met_loaded_reverse_73687_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_73675: 0 * U,
    loaded_reverse_73675: 0 * U,
    loaded_forward_73687: 0 * U,
    loaded_reverse_73687: 0 * U,
}
