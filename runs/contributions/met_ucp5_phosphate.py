"""UCP5 couples intermembrane sulfate to matrix phosphate.

O95258, PMID 31356773. Use the intermembrane sulfate from SUOX and retain a separate
matrix sulfate. Assume phosphate and amino acids equilibrate rapidly
across the outer membrane. Reserve the same UCP5 sites as sulfite
exchange. Omit proton leak. A reconstituted sulfate midpoint does
not determine the rate or energetic cost of these mixed exchanges.

Phosphate export competes with ATP synthase. Moving a sulfate
anion does not oxidize sulfite or reduce any respiratory cofactor.
The alternative dicarboxylate carrier keeps its own exchange sites.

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
from runs.contributions.l01_gphn import sulfate as sulfate_outer
from runs.contributions.l03_ucp5 import active as carrier
from runs.contributions.l03_ucp5 import sulfate as sulfate_inner
from runs.contributions.l10_nak import phosphate_c as pi_outer
from runs.contributions.l10_respiration import phosphate as pi_inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange71631(Component):
    source = (
        "RHEA:71631. Forward sulfate inward for Pi outward. "
        "Assume shared 2 U midpoints and symmetric 0.1/T encounters, "
        "0.5/T retreat and 0.25/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    sulfate_outer: Stock = reads_amount(U)
    sulfate_inner: Stock = reads_amount(U)
    pi_outer: Stock = reads_amount(U)
    pi_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.1 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(0.25 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * sulfate_outer / (half + sulfate_outer)
              * pi_inner / (half + pi_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, sulfate_outer), spend(1, pi_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, sulfate_outer), form(1, pi_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, sulfate_inner), form(1, pi_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * sulfate_inner / (half + sulfate_inner)
              * pi_outer / (half + pi_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, sulfate_inner), spend(1, pi_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, sulfate_inner), form(1, pi_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, sulfate_outer), form(1, pi_inner)],
        publish_extent=True,
    )


loaded_forward_71631 = cell.stock(matrix, "carrier_pair_71631_forward", U)
loaded_reverse_71631 = cell.stock(matrix, "carrier_pair_71631_reverse", U)
parts: tuple[Component, ...] = (
    Exchange71631(
        carrier=carrier,
        sulfate_outer=sulfate_outer,
        sulfate_inner=sulfate_inner,
        pi_outer=pi_outer,
        pi_inner=pi_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_71631,
        loaded_reverse=loaded_reverse_71631,
    ).named("met_exchange_71631"),
    Access(pool=loaded_forward_71631, ceiling=2 / T).named("met_loaded_forward_71631_access"),
    Access(pool=loaded_reverse_71631, ceiling=2 / T).named("met_loaded_reverse_71631_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_71631: 0 * U,
    loaded_reverse_71631: 0 * U,
}
