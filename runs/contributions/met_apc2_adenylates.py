"""APC2 couples free adenylate entry to phosphate export.

Q9BV35, PMID 15123600. Use the APC2 population of l03_slc25a24 on the inner mitochondrial
membrane. Assume rapid outer membrane equilibration. Binding requires
external calcium with a borrowed 1 U midpoint. Calcium does not cross.
Occupied sites compete with MgATP import for matrix phosphate. The
human reconstitution motivates substrate pairing, without providing
a calibrated cellular direction or a rate for this comparison.

ADP and ATP imports use one and two proton equivalents. AMP exchange
uses none. Assume a constant accessible free ATP fraction absorbed in
its capture coefficient, distinct from preexisting MgATP transport.
Phosphate export competes with ATP synthase. Matrix AMP also comes
from tRNA charging. No hydrolysis of any adenylate is implied.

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
from runs.contributions.l03_rars2 import amp as amp_inner
from runs.contributions.l03_slc25a24 import apc2 as carrier
from runs.contributions.l05_dtd1 import amp as amp_outer
from runs.contributions.l10_exchange import adp_c as adp_outer
from runs.contributions.l10_exchange import adp_m as adp_inner
from runs.contributions.l10_exchange import atp_c as atp_outer
from runs.contributions.l10_exchange import atp_m as atp_inner
from runs.contributions.l10_nak import phosphate_c as pi_outer
from runs.contributions.l10_respiration import gradient as drive
from runs.contributions.l10_respiration import phosphate as pi_inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange65844(Component):
    source = (
        "RHEA:65844. Forward ADP inward for Pi outward, coupled to 1 H+ inward. "
        "Assume shared 2 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    adp_outer: Stock = reads_amount(U)
    adp_inner: Stock = reads_amount(U)
    pi_outer: Stock = reads_amount(U)
    pi_inner: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.25 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * adp_outer / (half + adp_outer)
              * pi_inner / (half + pi_inner)
              * calcium / (1 * U + calcium)
              * drive / (1 * U + drive)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, adp_outer), spend(1, pi_inner), spend(1, drive)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_outer), form(1, pi_inner), form(1, drive)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_inner), form(1, pi_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * adp_inner / (half + adp_inner)
              * pi_outer / (half + pi_outer)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, adp_inner), spend(1, pi_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_inner), form(1, pi_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_outer), form(1, pi_inner), form(1, drive)],
        publish_extent=True,
    )


class Exchange70259(Component):
    source = (
        "RHEA:70259. Forward AMP inward for Pi outward. "
        "Assume shared 2 U midpoints and symmetric 0.1/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    amp_outer: Stock = reads_amount(U)
    amp_inner: Stock = reads_amount(U)
    pi_outer: Stock = reads_amount(U)
    pi_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.1 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * amp_outer / (half + amp_outer)
              * pi_inner / (half + pi_inner)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, amp_outer), spend(1, pi_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, amp_outer), form(1, pi_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, amp_inner), form(1, pi_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * amp_inner / (half + amp_inner)
              * pi_outer / (half + pi_outer)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, amp_inner), spend(1, pi_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, amp_inner), form(1, pi_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, amp_outer), form(1, pi_inner)],
        publish_extent=True,
    )


class Exchange72035(Component):
    source = (
        "RHEA:72035. Forward ATP inward for Pi outward, coupled to 2 H+ inward. "
        "Assume shared 2 U midpoints and symmetric 1/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    atp_outer: Stock = reads_amount(U)
    atp_inner: Stock = reads_amount(U)
    pi_outer: Stock = reads_amount(U)
    pi_inner: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(1 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * atp_outer / (half + atp_outer)
              * pi_inner / (half + pi_inner)
              * calcium / (1 * U + calcium)
              * drive / (1 * U + drive)
              * drive / (1 * U + drive)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, atp_outer), spend(1, pi_inner), spend(2, drive)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, atp_outer), form(1, pi_inner), form(2, drive)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, atp_inner), form(1, pi_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * atp_inner / (half + atp_inner)
              * pi_outer / (half + pi_outer)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, atp_inner), spend(1, pi_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, atp_inner), form(1, pi_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, atp_outer), form(1, pi_inner), form(2, drive)],
        publish_extent=True,
    )


loaded_forward_65844 = cell.stock(matrix, "carrier_pair_65844_forward", U)
loaded_reverse_65844 = cell.stock(matrix, "carrier_pair_65844_reverse", U)
loaded_forward_70259 = cell.stock(matrix, "carrier_pair_70259_forward", U)
loaded_reverse_70259 = cell.stock(matrix, "carrier_pair_70259_reverse", U)
loaded_forward_72035 = cell.stock(matrix, "carrier_pair_72035_forward", U)
loaded_reverse_72035 = cell.stock(matrix, "carrier_pair_72035_reverse", U)
parts: tuple[Component, ...] = (
    Exchange65844(
        carrier=carrier,
        adp_outer=adp_outer,
        adp_inner=adp_inner,
        pi_outer=pi_outer,
        pi_inner=pi_inner,
        drive=drive,
        calcium=calcium,
        loaded_forward=loaded_forward_65844,
        loaded_reverse=loaded_reverse_65844,
    ).named("met_exchange_65844"),
    Exchange70259(
        carrier=carrier,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        pi_outer=pi_outer,
        pi_inner=pi_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_70259,
        loaded_reverse=loaded_reverse_70259,
    ).named("met_exchange_70259"),
    Exchange72035(
        carrier=carrier,
        atp_outer=atp_outer,
        atp_inner=atp_inner,
        pi_outer=pi_outer,
        pi_inner=pi_inner,
        drive=drive,
        calcium=calcium,
        loaded_forward=loaded_forward_72035,
        loaded_reverse=loaded_reverse_72035,
    ).named("met_exchange_72035"),
    Access(pool=loaded_forward_65844, ceiling=2 / T).named("met_loaded_forward_65844_access"),
    Access(pool=loaded_reverse_65844, ceiling=2 / T).named("met_loaded_reverse_65844_access"),
    Access(pool=loaded_forward_70259, ceiling=2 / T).named("met_loaded_forward_70259_access"),
    Access(pool=loaded_reverse_70259, ceiling=2 / T).named("met_loaded_reverse_70259_access"),
    Access(pool=loaded_forward_72035, ceiling=2 / T).named("met_loaded_forward_72035_access"),
    Access(pool=loaded_reverse_72035, ceiling=2 / T).named("met_loaded_reverse_72035_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_65844: 0 * U,
    loaded_reverse_65844: 0 * U,
    loaded_forward_70259: 0 * U,
    loaded_reverse_70259: 0 * U,
    loaded_forward_72035: 0 * U,
    loaded_reverse_72035: 0 * U,
}
