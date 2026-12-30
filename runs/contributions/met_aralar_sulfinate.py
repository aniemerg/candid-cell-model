"""Aralar exchanges cysteine sulfinate against glutamate and a proton.

O75746, PMID 11566871. Use the aralar sites shared with aspartate export. The separate
citrin population in l08_citrin_sulfinate remains independent. Assume
rapid outer membrane equilibration. Borrow the calcium gain of
l03_slc25a12 with a 1 U external midpoint and no calcium passage.
Scale encounters down tenfold for weak transport in reconstitution.
This reduction is illustrative and is not a fitted ratio.

Glutamate entry consumes one proton equivalent and releases
sulfinate to cytosolic CSAD. Matrix sulfinate is shared with GOT2.
Retain sulfur on the amino acid during transport. Do not infer net
sulfite formation, aspartate flux or completion of a redox shuttle.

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
from runs.contributions.l02_csad import substrate as sulfinoalanine_outer
from runs.contributions.l03_ears2 import glutamate as l_glutamate_inner
from runs.contributions.l03_got2_sulfinate import amino as sulfinoalanine_inner
from runs.contributions.l03_slc25a12 import active as carrier
from runs.contributions.l08_vglut1 import glutamate as l_glutamate_outer
from runs.contributions.l10_respiration import gradient as drive
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange70967(Component):
    source = (
        "RHEA:70967. Forward L-glutamate inward for 3-sulfino-L-alanine outward, coupled to 1 H+ inward. "
        "Assume shared 2 U midpoints and symmetric 0.01/T encounters, "
        "0.5/T retreat and 0.25/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    l_glutamate_outer: Stock = reads_amount(U)
    l_glutamate_inner: Stock = reads_amount(U)
    sulfinoalanine_outer: Stock = reads_amount(U)
    sulfinoalanine_inner: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.01 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(0.25 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * l_glutamate_outer / (half + l_glutamate_outer)
              * sulfinoalanine_inner / (half + sulfinoalanine_inner)
              * (1 + calcium / (1 * U + calcium))
              * drive / (1 * U + drive)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, l_glutamate_outer), spend(1, sulfinoalanine_inner), spend(1, drive)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, l_glutamate_outer), form(1, sulfinoalanine_inner), form(1, drive)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, l_glutamate_inner), form(1, sulfinoalanine_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * l_glutamate_inner / (half + l_glutamate_inner)
              * sulfinoalanine_outer / (half + sulfinoalanine_outer)
              * (1 + calcium / (1 * U + calcium))),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, l_glutamate_inner), spend(1, sulfinoalanine_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, l_glutamate_inner), form(1, sulfinoalanine_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, l_glutamate_outer), form(1, sulfinoalanine_inner), form(1, drive)],
        publish_extent=True,
    )


loaded_forward_70967 = cell.stock(matrix, "carrier_pair_70967_forward", U)
loaded_reverse_70967 = cell.stock(matrix, "carrier_pair_70967_reverse", U)
parts: tuple[Component, ...] = (
    Exchange70967(
        carrier=carrier,
        l_glutamate_outer=l_glutamate_outer,
        l_glutamate_inner=l_glutamate_inner,
        sulfinoalanine_outer=sulfinoalanine_outer,
        sulfinoalanine_inner=sulfinoalanine_inner,
        drive=drive,
        calcium=calcium,
        loaded_forward=loaded_forward_70967,
        loaded_reverse=loaded_reverse_70967,
    ).named("met_exchange_70967"),
    Access(pool=loaded_forward_70967, ceiling=2 / T).named("met_loaded_forward_70967_access"),
    Access(pool=loaded_reverse_70967, ceiling=2 / T).named("met_loaded_reverse_70967_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_70967: 0 * U,
    loaded_reverse_70967: 0 * U,
}
