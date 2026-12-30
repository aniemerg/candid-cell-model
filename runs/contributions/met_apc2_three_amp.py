"""APC2 exchange can expose matrix 3'-AMP to cytosolic PUDP.

Q9BV35, PMID 15123600. Use the APC2 population of l03_slc25a24 on the inner mitochondrial
membrane. Assume rapid outer membrane equilibration. Binding requires
external calcium with a borrowed 1 U midpoint. Calcium does not cross.
Occupied sites compete with MgATP import for matrix phosphate. The
human reconstitution motivates substrate pairing, without providing
a calibrated cellular direction or a rate for this comparison.

Model a conditional matrix adenylate cohort. Supply ADP to oxidative
phosphorylation at the cost of one gradient equivalent and one matrix
3'-AMP exported. Keep the 5'-AMP from aminoacylation independent.
Rapid outer membrane access connects the exported nucleotide to
PUDP. Neither the source nor an initial load of 3'-AMP is assumed.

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
from runs.contributions.l10_exchange import adp_c as adp_outer
from runs.contributions.l10_exchange import adp_m as adp_inner
from runs.contributions.l10_respiration import gradient as drive
from runs.contributions.met_pudp_three_amp import free as amp3_outer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange73679(Component):
    source = (
        "RHEA:73679. Forward ADP inward for 3'-AMP outward, coupled to 1 H+ inward. "
        "Assume shared 2 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 0.25/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    adp_outer: Stock = reads_amount(U)
    adp_inner: Stock = reads_amount(U)
    amp3_outer: Stock = reads_amount(U)
    amp3_inner: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.25 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(0.25 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * adp_outer / (half + adp_outer)
              * amp3_inner / (half + amp3_inner)
              * calcium / (1 * U + calcium)
              * drive / (1 * U + drive)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, adp_outer), spend(1, amp3_inner), spend(1, drive)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_outer), form(1, amp3_inner), form(1, drive)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_inner), form(1, amp3_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * adp_inner / (half + adp_inner)
              * amp3_outer / (half + amp3_outer)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, adp_inner), spend(1, amp3_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_inner), form(1, amp3_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_outer), form(1, amp3_inner), form(1, drive)],
        publish_extent=True,
    )


amp3_inner = cell.stock(matrix, "adenosine_3_monophosphate", U)
loaded_forward_73679 = cell.stock(matrix, "carrier_pair_73679_forward", U)
loaded_reverse_73679 = cell.stock(matrix, "carrier_pair_73679_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73679(
        carrier=carrier,
        adp_outer=adp_outer,
        adp_inner=adp_inner,
        amp3_outer=amp3_outer,
        amp3_inner=amp3_inner,
        drive=drive,
        calcium=calcium,
        loaded_forward=loaded_forward_73679,
        loaded_reverse=loaded_reverse_73679,
    ).named("met_exchange_73679"),
    Access(pool=loaded_forward_73679, ceiling=2 / T).named("met_loaded_forward_73679_access"),
    Access(pool=loaded_reverse_73679, ceiling=2 / T).named("met_loaded_reverse_73679_access"),
)
start: dict[Stock, Quantity] = {
    amp3_inner: 0 * U,
    loaded_forward_73679: 0 * U,
    loaded_reverse_73679: 0 * U,
}
