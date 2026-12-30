"""APC2 can move matrix pyrophosphate in exchange for ADP.

Q9BV35, PMID 15123600. Use the APC2 population of l03_slc25a24 on the inner mitochondrial
membrane. Assume rapid outer membrane equilibration. Binding requires
external calcium with a borrowed 1 U midpoint. Calcium does not cross.
Occupied sites compete with MgATP import for matrix phosphate. The
human reconstitution motivates substrate pairing, without providing
a calibrated cellular direction or a rate for this comparison.

Diphosphate from matrix tRNA charging or POLRMT can reach cytosolic
pyrophosphate turnover. Both phosphorus atoms travel as one unit.
ADP can supply oxidative phosphorylation. Do not charge a proton
or convert PPi to two free phosphates in this exchange.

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
from runs.contributions.l03_rars2 import ppi as ppi_inner
from runs.contributions.l03_slc25a24 import apc2 as carrier
from runs.contributions.l05_dtd1 import ppi as ppi_outer
from runs.contributions.l10_exchange import adp_c as adp_outer
from runs.contributions.l10_exchange import adp_m as adp_inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange73671(Component):
    source = (
        "RHEA:73671. Forward ADP inward for PPi outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    adp_outer: Stock = reads_amount(U)
    adp_inner: Stock = reads_amount(U)
    ppi_outer: Stock = reads_amount(U)
    ppi_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * adp_outer / (half + adp_outer)
              * ppi_inner / (half + ppi_inner)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, adp_outer), spend(1, ppi_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_outer), form(1, ppi_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, adp_inner), form(1, ppi_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * adp_inner / (half + adp_inner)
              * ppi_outer / (half + ppi_outer)
              * calcium / (1 * U + calcium)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, adp_inner), spend(1, ppi_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_inner), form(1, ppi_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, adp_outer), form(1, ppi_inner)],
        publish_extent=True,
    )


loaded_forward_73671 = cell.stock(matrix, "carrier_pair_73671_forward", U)
loaded_reverse_73671 = cell.stock(matrix, "carrier_pair_73671_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73671(
        carrier=carrier,
        adp_outer=adp_outer,
        adp_inner=adp_inner,
        ppi_outer=ppi_outer,
        ppi_inner=ppi_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73671,
        loaded_reverse=loaded_reverse_73671,
    ).named("met_exchange_73671"),
    Access(pool=loaded_forward_73671, ceiling=2 / T).named("met_loaded_forward_73671_access"),
    Access(pool=loaded_reverse_73671, ceiling=2 / T).named("met_loaded_reverse_73671_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_73671: 0 * U,
    loaded_reverse_73671: 0 * U,
}
