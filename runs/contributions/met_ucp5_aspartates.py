"""UCP5 exchanges sulfate against distinct D- and L-aspartate pools.

O95258, PMID 31356773. Use the intermembrane sulfate from SUOX and retain a separate
matrix sulfate. Assume phosphate and amino acids equilibrate rapidly
across the outer membrane. Reserve the same UCP5 sites as sulfite
exchange. Omit proton leak. A reconstituted sulfate midpoint does
not determine the rate or energetic cost of these mixed exchanges.

Matrix L-aspartate can come from GOT2. Cytosolic D-aspartate
exchanges with a separate matrix cohort, initially empty. No matrix
racemase or D-isomer transamination is assumed. Hold electrical
effects of mixed-valence exchange fixed in the encounter scale.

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
from runs.contributions.l01_aspg import asp as l_aspartate_outer
from runs.contributions.l01_gphn import sulfate as sulfate_outer
from runs.contributions.l03_got2 import aspartate as l_aspartate_inner
from runs.contributions.l03_ucp5 import active as carrier
from runs.contributions.l03_ucp5 import sulfate as sulfate_inner
from runs.contributions.l08_eaat3_asp import d_in as d_aspartate_outer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange73399(Component):
    source = (
        "RHEA:73399. Forward sulfate inward for D-aspartate outward. "
        "Assume shared 2 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 0.25/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    sulfate_outer: Stock = reads_amount(U)
    sulfate_inner: Stock = reads_amount(U)
    d_aspartate_outer: Stock = reads_amount(U)
    d_aspartate_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.25 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(0.25 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * sulfate_outer / (half + sulfate_outer)
              * d_aspartate_inner / (half + d_aspartate_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, sulfate_outer), spend(1, d_aspartate_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, sulfate_outer), form(1, d_aspartate_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, sulfate_inner), form(1, d_aspartate_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * sulfate_inner / (half + sulfate_inner)
              * d_aspartate_outer / (half + d_aspartate_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, sulfate_inner), spend(1, d_aspartate_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, sulfate_inner), form(1, d_aspartate_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, sulfate_outer), form(1, d_aspartate_inner)],
        publish_extent=True,
    )


class Exchange73395(Component):
    source = (
        "RHEA:73395. Forward sulfate inward for L-aspartate outward. "
        "Assume shared 2 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 0.25/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    sulfate_outer: Stock = reads_amount(U)
    sulfate_inner: Stock = reads_amount(U)
    l_aspartate_outer: Stock = reads_amount(U)
    l_aspartate_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.25 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(0.25 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * sulfate_outer / (half + sulfate_outer)
              * l_aspartate_inner / (half + l_aspartate_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, sulfate_outer), spend(1, l_aspartate_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, sulfate_outer), form(1, l_aspartate_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, sulfate_inner), form(1, l_aspartate_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * sulfate_inner / (half + sulfate_inner)
              * l_aspartate_outer / (half + l_aspartate_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, sulfate_inner), spend(1, l_aspartate_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, sulfate_inner), form(1, l_aspartate_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, sulfate_outer), form(1, l_aspartate_inner)],
        publish_extent=True,
    )


d_aspartate_inner = cell.stock(matrix, "d_aspartate", U)
loaded_forward_73399 = cell.stock(matrix, "carrier_pair_73399_forward", U)
loaded_reverse_73399 = cell.stock(matrix, "carrier_pair_73399_reverse", U)
loaded_forward_73395 = cell.stock(matrix, "carrier_pair_73395_forward", U)
loaded_reverse_73395 = cell.stock(matrix, "carrier_pair_73395_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73399(
        carrier=carrier,
        sulfate_outer=sulfate_outer,
        sulfate_inner=sulfate_inner,
        d_aspartate_outer=d_aspartate_outer,
        d_aspartate_inner=d_aspartate_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73399,
        loaded_reverse=loaded_reverse_73399,
    ).named("met_exchange_73399"),
    Exchange73395(
        carrier=carrier,
        sulfate_outer=sulfate_outer,
        sulfate_inner=sulfate_inner,
        l_aspartate_outer=l_aspartate_outer,
        l_aspartate_inner=l_aspartate_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73395,
        loaded_reverse=loaded_reverse_73395,
    ).named("met_exchange_73395"),
    Access(pool=loaded_forward_73399, ceiling=2 / T).named("met_loaded_forward_73399_access"),
    Access(pool=loaded_reverse_73399, ceiling=2 / T).named("met_loaded_reverse_73399_access"),
    Access(pool=loaded_forward_73395, ceiling=2 / T).named("met_loaded_forward_73395_access"),
    Access(pool=loaded_reverse_73395, ceiling=2 / T).named("met_loaded_reverse_73395_access"),
)
start: dict[Stock, Quantity] = {
    d_aspartate_inner: 0 * U,
    loaded_forward_73399: 0 * U,
    loaded_reverse_73399: 0 * U,
    loaded_forward_73395: 0 * U,
    loaded_reverse_73395: 0 * U,
}
