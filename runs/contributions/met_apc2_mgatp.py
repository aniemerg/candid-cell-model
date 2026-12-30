"""APC2 exchanges MgATP for ADP and a proton.

Q9BV35, PMID 15123600. Use the APC2 population of l03_slc25a24 on the inner mitochondrial
membrane. Assume rapid outer membrane equilibration. Binding requires
external calcium with a borrowed 1 U midpoint. Calcium does not cross.
Occupied sites compete with MgATP import for matrix phosphate. The
human reconstitution motivates substrate pairing, without providing
a calibrated cellular direction or a rate for this comparison.

ADP entry costs one gradient equivalent. Export a matrix Mg ion
with each ATP. Approximate transient MgATP as ATP times Mg divided
by their sum plus 1 U on the relevant side, following l03_slc25a24.
Count Mg once in a loaded pair and preserve total Mg at release.
This route can change PDPR access to Mg. It carries no phosphate ion.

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
from runs.contributions.l03_pdpr import mg as mg_inner
from runs.contributions.l03_slc25a24 import apc2 as carrier
from runs.contributions.l07_slc41a1 import mg_in as mg_outer
from runs.contributions.l10_exchange import adp_c as adp_outer
from runs.contributions.l10_exchange import adp_m as adp_inner
from runs.contributions.l10_exchange import atp_c as atp_outer
from runs.contributions.l10_exchange import atp_m as atp_inner
from runs.contributions.l10_respiration import gradient as drive
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange73659(Component):
    source = (
        "RHEA:73659. Forward ADP inward for MgATP outward, coupled to 1 H+ inward. "
        "Assume shared 0.5 U midpoints and symmetric 1/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    adp_outer: Stock = reads_amount(U)
    adp_inner: Stock = reads_amount(U)
    atp_outer: Stock = reads_amount(U)
    atp_inner: Stock = reads_amount(U)
    mg_outer: Stock = reads_amount(U)
    mg_inner: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    _bound_inside = atp_inner * mg_inner / (1 * U + atp_inner + mg_inner)
    _bound_outside = atp_outer * mg_outer / (1 * U + atp_outer + mg_outer)
    load_forward = cycle(
        rate=(encounter * carrier
              * adp_outer / (half + adp_outer)
              * _bound_inside / (half + _bound_inside)
              * calcium / (1 * U + calcium)
              * drive / (1 * U + drive)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, adp_outer), spend(1, atp_inner), spend(1, mg_inner), spend(1, drive)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_outer), form(1, atp_inner), form(1, mg_inner), form(1, drive)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_inner), form(1, atp_outer), form(1, mg_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * adp_inner / (half + adp_inner)
              * _bound_outside / (half + _bound_outside)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, adp_inner), spend(1, atp_outer), spend(1, mg_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_inner), form(1, atp_outer), form(1, mg_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_outer), form(1, atp_inner), form(1, mg_inner), form(1, drive)],
        publish_extent=True,
    )


loaded_forward_73659 = cell.stock(matrix, "carrier_pair_73659_forward", U)
loaded_reverse_73659 = cell.stock(matrix, "carrier_pair_73659_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73659(
        carrier=carrier,
        adp_outer=adp_outer,
        adp_inner=adp_inner,
        atp_outer=atp_outer,
        atp_inner=atp_inner,
        mg_outer=mg_outer,
        mg_inner=mg_inner,
        drive=drive,
        calcium=calcium,
        loaded_forward=loaded_forward_73659,
        loaded_reverse=loaded_reverse_73659,
    ).named("met_exchange_73659"),
    Access(pool=loaded_forward_73659, ceiling=2 / T).named("met_loaded_forward_73659_access"),
    Access(pool=loaded_reverse_73659, ceiling=2 / T).named("met_loaded_reverse_73659_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_73659: 0 * U,
    loaded_reverse_73659: 0 * U,
}
