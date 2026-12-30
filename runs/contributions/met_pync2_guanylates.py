"""SLC25A36 couples CTP supply to matrix guanylates.

Q96CQ1, PMID 25320081. Model an inner membrane exchange with rapid equilibration between
the intermembrane space and cytosol. Use the same sites as the CMP
counterexchange in l03_slc25a36 and deoxynucleotides in l08_pync2.
Available CTP feeds POLRMT and TRNT1. Reconstitution does not set the
rates of these mixed exchanges. Omit uniport and assume a constant
electrical driving contribution. Do not assign the flux to SLC25A33.

GTP can instead enter MOCS1. GDP joins the pool shared with MTO1
and GMP can be supplied by REXO2. Keep all three ribonucleotides
separate from the dGMP route. Exchange moves an intact phosphate
chain with each nucleoside and leaves the base unchanged.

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
from runs.contributions.l03_mto1 import gdp as gdp_inner
from runs.contributions.l03_pde1a import gmp as gmp_outer
from runs.contributions.l03_rexo2 import gmp as gmp_inner
from runs.contributions.l03_slc25a36 import active as carrier
from runs.contributions.l03_slc25a36 import ctp_m as ctp_inner
from runs.contributions.l10_cyclase import gdp as gdp_outer
from runs.contributions.l10_cyclase import gtp as gtp_outer
from runs.contributions.l12_mocs1 import gtp as gtp_inner
from runs.contributions.l12_sgpl1 import ctp as ctp_outer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange73619(Component):
    source = (
        "RHEA:73619. Forward CTP inward for GTP outward. "
        "Assume shared 0.5 U midpoints and symmetric 1/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    ctp_outer: Stock = reads_amount(U)
    ctp_inner: Stock = reads_amount(U)
    gtp_outer: Stock = reads_amount(U)
    gtp_inner: Stock = reads_amount(U)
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
              * gtp_inner / (half + gtp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, ctp_outer), spend(1, gtp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_outer), form(1, gtp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_inner), form(1, gtp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * ctp_inner / (half + ctp_inner)
              * gtp_outer / (half + gtp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, ctp_inner), spend(1, gtp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_inner), form(1, gtp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_outer), form(1, gtp_inner)],
        publish_extent=True,
    )


class Exchange73623(Component):
    source = (
        "RHEA:73623. Forward CTP inward for GDP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    ctp_outer: Stock = reads_amount(U)
    ctp_inner: Stock = reads_amount(U)
    gdp_outer: Stock = reads_amount(U)
    gdp_inner: Stock = reads_amount(U)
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
              * gdp_inner / (half + gdp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, ctp_outer), spend(1, gdp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_outer), form(1, gdp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_inner), form(1, gdp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * ctp_inner / (half + ctp_inner)
              * gdp_outer / (half + gdp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, ctp_inner), spend(1, gdp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_inner), form(1, gdp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_outer), form(1, gdp_inner)],
        publish_extent=True,
    )


class Exchange73627(Component):
    source = (
        "RHEA:73627. Forward CTP inward for GMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    ctp_outer: Stock = reads_amount(U)
    ctp_inner: Stock = reads_amount(U)
    gmp_outer: Stock = reads_amount(U)
    gmp_inner: Stock = reads_amount(U)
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
              * gmp_inner / (half + gmp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, ctp_outer), spend(1, gmp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_outer), form(1, gmp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_inner), form(1, gmp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * ctp_inner / (half + ctp_inner)
              * gmp_outer / (half + gmp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, ctp_inner), spend(1, gmp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_inner), form(1, gmp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_outer), form(1, gmp_inner)],
        publish_extent=True,
    )


loaded_forward_73619 = cell.stock(matrix, "carrier_pair_73619_forward", U)
loaded_reverse_73619 = cell.stock(matrix, "carrier_pair_73619_reverse", U)
loaded_forward_73623 = cell.stock(matrix, "carrier_pair_73623_forward", U)
loaded_reverse_73623 = cell.stock(matrix, "carrier_pair_73623_reverse", U)
loaded_forward_73627 = cell.stock(matrix, "carrier_pair_73627_forward", U)
loaded_reverse_73627 = cell.stock(matrix, "carrier_pair_73627_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73619(
        carrier=carrier,
        ctp_outer=ctp_outer,
        ctp_inner=ctp_inner,
        gtp_outer=gtp_outer,
        gtp_inner=gtp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73619,
        loaded_reverse=loaded_reverse_73619,
    ).named("met_exchange_73619"),
    Exchange73623(
        carrier=carrier,
        ctp_outer=ctp_outer,
        ctp_inner=ctp_inner,
        gdp_outer=gdp_outer,
        gdp_inner=gdp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73623,
        loaded_reverse=loaded_reverse_73623,
    ).named("met_exchange_73623"),
    Exchange73627(
        carrier=carrier,
        ctp_outer=ctp_outer,
        ctp_inner=ctp_inner,
        gmp_outer=gmp_outer,
        gmp_inner=gmp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73627,
        loaded_reverse=loaded_reverse_73627,
    ).named("met_exchange_73627"),
    Access(pool=loaded_forward_73619, ceiling=2 / T).named("met_loaded_forward_73619_access"),
    Access(pool=loaded_reverse_73619, ceiling=2 / T).named("met_loaded_reverse_73619_access"),
    Access(pool=loaded_forward_73623, ceiling=2 / T).named("met_loaded_forward_73623_access"),
    Access(pool=loaded_reverse_73623, ceiling=2 / T).named("met_loaded_reverse_73623_access"),
    Access(pool=loaded_forward_73627, ceiling=2 / T).named("met_loaded_forward_73627_access"),
    Access(pool=loaded_reverse_73627, ceiling=2 / T).named("met_loaded_reverse_73627_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_73619: 0 * U,
    loaded_reverse_73619: 0 * U,
    loaded_forward_73623: 0 * U,
    loaded_reverse_73623: 0 * U,
    loaded_forward_73627: 0 * U,
    loaded_reverse_73627: 0 * U,
}
