"""PMP34 exchanges CoA species for peroxisomal AMP.

O43808, PMID 22185573. Use the peroxisomal PMP34 sites from l11_pmp34. The reconstituted
human carrier supports nucleotide and cofactor exchange. Select AMP
as the common partner. No ATP import is assigned. A site reserved
for this exchange is unavailable to ADP transport. Keep the membrane
sides distinct and leave the net direction to substrate availability.

Free CoA can support ACAA1 thiolysis. The acetyl-CoA product can
return an acetyl group to the cytosol. Preserve the thioester and the
phosphorylation state of each carrier substrate during passage.
Peroxisomal dephospho-CoA starts empty with no assigned kinase.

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
from runs.contributions.l01_naa80 import coa as coa_outer
from runs.contributions.l01_naa80 import donor as acetyl_coa_outer
from runs.contributions.l05_dtd1 import amp as amp_outer
from runs.contributions.l08_acot4 import acetyl as acetyl_coa_inner
from runs.contributions.l08_acot4 import coa as coa_inner
from runs.contributions.l11_pmp34 import carrier
from runs.contributions.l11_pmp34 import local_amp as amp_inner
from runs.contributions.l12_dcakd import precursor as dephospho_coa_outer
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell


class Exchange73095(Component):
    source = (
        "RHEA:73095. Forward CoA inward for AMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 1/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    coa_outer: Stock = reads_amount(U)
    coa_inner: Stock = reads_amount(U)
    amp_outer: Stock = reads_amount(U)
    amp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * coa_outer / (half + coa_outer)
              * amp_inner / (half + amp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, coa_outer), spend(1, amp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, coa_outer), form(1, amp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, coa_inner), form(1, amp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * coa_inner / (half + coa_inner)
              * amp_outer / (half + amp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, coa_inner), spend(1, amp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, coa_inner), form(1, amp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, coa_outer), form(1, amp_inner)],
        publish_extent=True,
    )


class Exchange73099(Component):
    source = (
        "RHEA:73099. Forward dephospho-CoA inward for AMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.25/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    dephospho_coa_outer: Stock = reads_amount(U)
    dephospho_coa_inner: Stock = reads_amount(U)
    amp_outer: Stock = reads_amount(U)
    amp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.25 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * dephospho_coa_outer / (half + dephospho_coa_outer)
              * amp_inner / (half + amp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, dephospho_coa_outer), spend(1, amp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, dephospho_coa_outer), form(1, amp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, dephospho_coa_inner), form(1, amp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * dephospho_coa_inner / (half + dephospho_coa_inner)
              * amp_outer / (half + amp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, dephospho_coa_inner), spend(1, amp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, dephospho_coa_inner), form(1, amp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, dephospho_coa_outer), form(1, amp_inner)],
        publish_extent=True,
    )


class Exchange73447(Component):
    source = (
        "RHEA:73447. Forward acetyl-CoA inward for AMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    acetyl_coa_outer: Stock = reads_amount(U)
    acetyl_coa_inner: Stock = reads_amount(U)
    amp_outer: Stock = reads_amount(U)
    amp_inner: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    loaded_forward: Stock = reads_amount(U)
    loaded_reverse: Stock = reads_amount(U)
    encounter = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    crossing = parameter(1 / T, nonnegative=True)
    load_forward = cycle(
        rate=(encounter * carrier
              * acetyl_coa_outer / (half + acetyl_coa_outer)
              * amp_inner / (half + amp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, acetyl_coa_outer), spend(1, amp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, acetyl_coa_outer), form(1, amp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, acetyl_coa_inner), form(1, amp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * acetyl_coa_inner / (half + acetyl_coa_inner)
              * amp_outer / (half + amp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, acetyl_coa_inner), spend(1, amp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, acetyl_coa_inner), form(1, amp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, acetyl_coa_outer), form(1, amp_inner)],
        publish_extent=True,
    )


dephospho_coa_inner = cell.stock(peroxisome, "dephospho_coa", U)
loaded_forward_73095 = cell.stock(peroxisome, "carrier_pair_73095_forward", U)
loaded_reverse_73095 = cell.stock(peroxisome, "carrier_pair_73095_reverse", U)
loaded_forward_73099 = cell.stock(peroxisome, "carrier_pair_73099_forward", U)
loaded_reverse_73099 = cell.stock(peroxisome, "carrier_pair_73099_reverse", U)
loaded_forward_73447 = cell.stock(peroxisome, "carrier_pair_73447_forward", U)
loaded_reverse_73447 = cell.stock(peroxisome, "carrier_pair_73447_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73095(
        carrier=carrier,
        coa_outer=coa_outer,
        coa_inner=coa_inner,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73095,
        loaded_reverse=loaded_reverse_73095,
    ).named("met_exchange_73095"),
    Exchange73099(
        carrier=carrier,
        dephospho_coa_outer=dephospho_coa_outer,
        dephospho_coa_inner=dephospho_coa_inner,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73099,
        loaded_reverse=loaded_reverse_73099,
    ).named("met_exchange_73099"),
    Exchange73447(
        carrier=carrier,
        acetyl_coa_outer=acetyl_coa_outer,
        acetyl_coa_inner=acetyl_coa_inner,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73447,
        loaded_reverse=loaded_reverse_73447,
    ).named("met_exchange_73447"),
    Access(pool=loaded_forward_73095, ceiling=2 / T).named("met_loaded_forward_73095_access"),
    Access(pool=loaded_reverse_73095, ceiling=2 / T).named("met_loaded_reverse_73095_access"),
    Access(pool=loaded_forward_73099, ceiling=2 / T).named("met_loaded_forward_73099_access"),
    Access(pool=loaded_reverse_73099, ceiling=2 / T).named("met_loaded_reverse_73099_access"),
    Access(pool=loaded_forward_73447, ceiling=2 / T).named("met_loaded_forward_73447_access"),
    Access(pool=loaded_reverse_73447, ceiling=2 / T).named("met_loaded_reverse_73447_access"),
)
start: dict[Stock, Quantity] = {
    dephospho_coa_inner: 0 * U,
    loaded_forward_73095: 0 * U,
    loaded_reverse_73095: 0 * U,
    loaded_forward_73099: 0 * U,
    loaded_reverse_73099: 0 * U,
    loaded_forward_73447: 0 * U,
    loaded_reverse_73447: 0 * U,
}
