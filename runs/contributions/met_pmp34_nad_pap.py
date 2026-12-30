"""PMP34 links free NAD+ and PAP transport to AMP availability.

O43808, PMID 22185573. Use the peroxisomal PMP34 sites from l11_pmp34. The reconstituted
human carrier supports nucleotide and cofactor exchange. Select AMP
as the common partner. No ATP import is assigned. A site reserved
for this exchange is unavailable to ADP transport. Keep the membrane
sides distinct and leave the net direction to substrate availability.

HSD17B4 can reduce incoming NAD+. Only the oxidized form crosses.
NUDT19 and NUDT7 release PAP from CoA. The reverse exchange can
deliver PAP for cytosolic BPNT1 while returning AMP. Retain the
3-prime and 5-prime phosphates. PAP is distinct from ADP and PAPS.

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
from runs.contributions.l01_hsd17b4 import nad as nad_inner
from runs.contributions.l05_dtd1 import amp as amp_outer
from runs.contributions.l06_ldh4 import nad as nad_outer
from runs.contributions.l06_nudt19 import pap as pap_inner
from runs.contributions.l11_pmp34 import carrier
from runs.contributions.l11_pmp34 import local_amp as amp_inner
from runs.contributions.l12_bpnt1 import pap as pap_outer
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell


class Exchange65424(Component):
    source = (
        "RHEA:65424. Forward NAD+ inward for AMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    nad_outer: Stock = reads_amount(U)
    nad_inner: Stock = reads_amount(U)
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
              * nad_outer / (half + nad_outer)
              * amp_inner / (half + amp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, nad_outer), spend(1, amp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, nad_outer), form(1, amp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, nad_inner), form(1, amp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * nad_inner / (half + nad_inner)
              * amp_outer / (half + amp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, nad_inner), spend(1, amp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, nad_inner), form(1, amp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, nad_outer), form(1, amp_inner)],
        publish_extent=True,
    )


class Exchange73451(Component):
    source = (
        "RHEA:73451. Forward PAP inward for AMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    pap_outer: Stock = reads_amount(U)
    pap_inner: Stock = reads_amount(U)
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
              * pap_outer / (half + pap_outer)
              * amp_inner / (half + amp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, pap_outer), spend(1, amp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, pap_outer), form(1, amp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, pap_inner), form(1, amp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * pap_inner / (half + pap_inner)
              * amp_outer / (half + amp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, pap_inner), spend(1, amp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, pap_inner), form(1, amp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, pap_outer), form(1, amp_inner)],
        publish_extent=True,
    )


loaded_forward_65424 = cell.stock(peroxisome, "carrier_pair_65424_forward", U)
loaded_reverse_65424 = cell.stock(peroxisome, "carrier_pair_65424_reverse", U)
loaded_forward_73451 = cell.stock(peroxisome, "carrier_pair_73451_forward", U)
loaded_reverse_73451 = cell.stock(peroxisome, "carrier_pair_73451_reverse", U)
parts: tuple[Component, ...] = (
    Exchange65424(
        carrier=carrier,
        nad_outer=nad_outer,
        nad_inner=nad_inner,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_65424,
        loaded_reverse=loaded_reverse_65424,
    ).named("met_exchange_65424"),
    Exchange73451(
        carrier=carrier,
        pap_outer=pap_outer,
        pap_inner=pap_inner,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73451,
        loaded_reverse=loaded_reverse_73451,
    ).named("met_exchange_73451"),
    Access(pool=loaded_forward_65424, ceiling=2 / T).named("met_loaded_forward_65424_access"),
    Access(pool=loaded_reverse_65424, ceiling=2 / T).named("met_loaded_reverse_65424_access"),
    Access(pool=loaded_forward_73451, ceiling=2 / T).named("met_loaded_forward_73451_access"),
    Access(pool=loaded_reverse_73451, ceiling=2 / T).named("met_loaded_reverse_73451_access"),
)
start: dict[Stock, Quantity] = {
    loaded_forward_65424: 0 * U,
    loaded_reverse_65424: 0 * U,
    loaded_forward_73451: 0 * U,
    loaded_reverse_73451: 0 * U,
}
