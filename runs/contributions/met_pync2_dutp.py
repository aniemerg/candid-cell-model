"""SLC25A36 exchanges matrix dUTP for CTP.

Q96CQ1, PMID 25320081. Model an inner membrane exchange with rapid equilibration between
the intermembrane space and cytosol. Use the same sites as the CMP
counterexchange in l03_slc25a36 and deoxynucleotides in l08_pync2.
Available CTP feeds POLRMT and TRNT1. Reconstitution does not set the
rates of these mixed exchanges. Omit uniport and assume a constant
electrical driving contribution. Do not assign the flux to SLC25A33.

Use the rapidly exchanging nucleocytosolic dUTP of l10_rnr_udp
on the external side. Matrix dUTP competes with the mitochondrial
dUTPase. Its return to the outside can feed the separate nuclear
dUTPase. The cytidine nucleotide retains ribose throughout.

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
from runs.contributions.l01_cdadc1 import dutp as dutp_outer
from runs.contributions.l03_dut_m import dutp as dutp_inner
from runs.contributions.l03_slc25a36 import active as carrier
from runs.contributions.l03_slc25a36 import ctp_m as ctp_inner
from runs.contributions.l12_sgpl1 import ctp as ctp_outer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange73591(Component):
    source = (
        "RHEA:73591. Forward CTP inward for dUTP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    ctp_outer: Stock = reads_amount(U)
    ctp_inner: Stock = reads_amount(U)
    dutp_outer: Stock = reads_amount(U)
    dutp_inner: Stock = reads_amount(U)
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
              * dutp_inner / (half + dutp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, ctp_outer), spend(1, dutp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_outer), form(1, dutp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, ctp_inner), form(1, dutp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * ctp_inner / (half + ctp_inner)
              * dutp_outer / (half + dutp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, ctp_inner), spend(1, dutp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_inner), form(1, dutp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, ctp_outer), form(1, dutp_inner)],
        publish_extent=True,
    )


loaded_forward_73591 = cell.stock(matrix, "carrier_pair_73591_forward", U)
loaded_reverse_73591 = cell.stock(matrix, "carrier_pair_73591_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73591(
        carrier=carrier,
        ctp_outer=ctp_outer,
        ctp_inner=ctp_inner,
        dutp_outer=dutp_outer,
        dutp_inner=dutp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73591,
        loaded_reverse=loaded_reverse_73591,
    ).named("met_exchange_73591"),
    Access(pool=loaded_forward_73591, ceiling=2 / T).named("met_loaded_forward_73591_access"),
    Access(pool=loaded_reverse_73591, ceiling=2 / T).named("met_loaded_reverse_73591_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_73591: 0 * U,
    loaded_reverse_73591: 0 * U,
}
