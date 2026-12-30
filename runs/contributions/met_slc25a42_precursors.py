"""SLC25A42 exchanges dephospho-CoA and dADP against ADP.

Q86VD7, PMID 19429682. Use the mitochondrial inner membrane population delivered through
TIM22 in l03_slc25a42. Each occupied carrier is unavailable for CoA
exchange. Assume rapid outer membrane diffusion and fixed membrane
potential. The substrate panel does not establish cellular preference.

Imported dephospho-CoA can support matrix COASY, withholding its
cytosolic precursor from DCAKD. Do not remove a phosphate during
transport. The dADP alternative draws from ribonucleotide reduction
and exchanges against ribose ADP. Keep the matrix dADP cohort distinct
from dAMP and leave further use open.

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
from runs.contributions.l03_coasy import precursor as dephospho_coa_inner
from runs.contributions.l03_slc25a42 import active as carrier
from runs.contributions.l05_txnrd1 import dadp as dadp_outer
from runs.contributions.l10_exchange import adp_c as adp_outer
from runs.contributions.l10_exchange import adp_m as adp_inner
from runs.contributions.l12_dcakd import precursor as dephospho_coa_outer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Exchange72843(Component):
    source = (
        "RHEA:72843. Forward dephospho-CoA inward for ADP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    dephospho_coa_outer: Stock = reads_amount(U)
    dephospho_coa_inner: Stock = reads_amount(U)
    adp_outer: Stock = reads_amount(U)
    adp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * dephospho_coa_outer / (half + dephospho_coa_outer)
              * adp_inner / (half + adp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, dephospho_coa_outer), spend(1, adp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, dephospho_coa_outer), form(1, adp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, dephospho_coa_inner), form(1, adp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * dephospho_coa_inner / (half + dephospho_coa_inner)
              * adp_outer / (half + adp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, dephospho_coa_inner), spend(1, adp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, dephospho_coa_inner), form(1, adp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, dephospho_coa_outer), form(1, adp_inner)],
        publish_extent=True,
    )


class Exchange72855(Component):
    source = (
        "RHEA:72855. Forward dADP inward for ADP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    dadp_outer: Stock = reads_amount(U)
    dadp_inner: Stock = reads_amount(U)
    adp_outer: Stock = reads_amount(U)
    adp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.25 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * dadp_outer / (half + dadp_outer)
              * adp_inner / (half + adp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, dadp_outer), spend(1, adp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, dadp_outer), form(1, adp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, dadp_inner), form(1, adp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * dadp_inner / (half + dadp_inner)
              * adp_outer / (half + adp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, dadp_inner), spend(1, adp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, dadp_inner), form(1, adp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, dadp_outer), form(1, adp_inner)],
        publish_extent=True,
    )


dadp_inner = cell.stock(matrix, "dadp", U)
loaded_forward_72843 = cell.stock(matrix, "carrier_pair_72843_forward", U)
loaded_reverse_72843 = cell.stock(matrix, "carrier_pair_72843_reverse", U)
loaded_forward_72855 = cell.stock(matrix, "carrier_pair_72855_forward", U)
loaded_reverse_72855 = cell.stock(matrix, "carrier_pair_72855_reverse", U)
parts: tuple[Component, ...] = (
    Exchange72843(
        carrier=carrier,
        dephospho_coa_outer=dephospho_coa_outer,
        dephospho_coa_inner=dephospho_coa_inner,
        adp_outer=adp_outer,
        adp_inner=adp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_72843,
        loaded_reverse=loaded_reverse_72843,
    ).named("met_exchange_72843"),
    Exchange72855(
        carrier=carrier,
        dadp_outer=dadp_outer,
        dadp_inner=dadp_inner,
        adp_outer=adp_outer,
        adp_inner=adp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_72855,
        loaded_reverse=loaded_reverse_72855,
    ).named("met_exchange_72855"),
    Access(pool=loaded_forward_72843, ceiling=2 / T).named("met_loaded_forward_72843_access"),
    Access(pool=loaded_reverse_72843, ceiling=2 / T).named("met_loaded_reverse_72843_access"),
    Access(pool=loaded_forward_72855, ceiling=2 / T).named("met_loaded_forward_72855_access"),
    Access(pool=loaded_reverse_72855, ceiling=2 / T).named("met_loaded_reverse_72855_access"),
)
start: dict[Stock, Quantity] = {
    dadp_inner: 0 * U,
    loaded_forward_72843: 0 * U,
    loaded_reverse_72843: 0 * U,
    loaded_forward_72855: 0 * U,
    loaded_reverse_72855: 0 * U,
}
