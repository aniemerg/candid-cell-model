"""PMP34 exchanges free FAD and FMN for AMP.

O43808, PMID 22185573. Use the peroxisomal PMP34 sites from l11_pmp34. The reconstituted
human carrier supports nucleotide and cofactor exchange. Select AMP
as the common partner. No ATP import is assigned. A site reserved
for this exchange is unavailable to ADP transport. Keep the membrane
sides distinct and leave the net direction to substrate availability.

FAD also supplies SLC25A32. FMN is shared with cytosolic flavin
loading. Only free flavins cross the peroxisome boundary. The local
stocks start empty. No prosthetic group is stripped from an enzyme.
Peroxisomal loading or conversion of free cofactors is unresolved.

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
from runs.contributions.l03_slc25a32 import outside as fad_outer
from runs.contributions.l05_dtd1 import amp as amp_outer
from runs.contributions.l08_riboflavin import fmn as fmn_outer
from runs.contributions.l11_pmp34 import carrier
from runs.contributions.l11_pmp34 import local_amp as amp_inner
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell


class Exchange73087(Component):
    source = (
        "RHEA:73087. Forward FAD inward for AMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 1/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    fad_outer: Stock = reads_amount(U)
    fad_inner: Stock = reads_amount(U)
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
              * fad_outer / (half + fad_outer)
              * amp_inner / (half + amp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, fad_outer), spend(1, amp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, fad_outer), form(1, amp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, fad_inner), form(1, amp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * fad_inner / (half + fad_inner)
              * amp_outer / (half + amp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, fad_inner), spend(1, amp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, fad_inner), form(1, amp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, fad_outer), form(1, amp_inner)],
        publish_extent=True,
    )


class Exchange73091(Component):
    source = (
        "RHEA:73091. Forward FMN inward for AMP outward. "
        "Assume shared 0.5 U midpoints and symmetric 0.5/T encounters, "
        "0.5/T retreat and 1/T passage. Both substrates required."
    )
    carrier: Stock = reads_amount(U)
    fmn_outer: Stock = reads_amount(U)
    fmn_inner: Stock = reads_amount(U)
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
              * fmn_outer / (half + fmn_outer)
              * amp_inner / (half + amp_inner)),
        per_cycle=[move(1, carrier, loaded_forward), spend(1, fmn_outer), spend(1, amp_inner)],
    )
    retreat_forward = cycle(
        rate=escape * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, fmn_outer), form(1, amp_inner)],
    )
    deliver_forward = cycle(
        rate=crossing * loaded_forward,
        per_cycle=[move(1, loaded_forward, carrier), form(1, fmn_inner), form(1, amp_outer)],
        publish_extent=True,
    )
    load_reverse = cycle(
        rate=(encounter * carrier
              * fmn_inner / (half + fmn_inner)
              * amp_outer / (half + amp_outer)),
        per_cycle=[move(1, carrier, loaded_reverse), spend(1, fmn_inner), spend(1, amp_outer)],
    )
    retreat_reverse = cycle(
        rate=escape * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, fmn_inner), form(1, amp_outer)],
    )
    deliver_reverse = cycle(
        rate=crossing * loaded_reverse,
        per_cycle=[move(1, loaded_reverse, carrier), form(1, fmn_outer), form(1, amp_inner)],
        publish_extent=True,
    )


fad_inner = cell.stock(peroxisome, "fad", U)
fmn_inner = cell.stock(peroxisome, "fmn", U)
loaded_forward_73087 = cell.stock(peroxisome, "carrier_pair_73087_forward", U)
loaded_reverse_73087 = cell.stock(peroxisome, "carrier_pair_73087_reverse", U)
loaded_forward_73091 = cell.stock(peroxisome, "carrier_pair_73091_forward", U)
loaded_reverse_73091 = cell.stock(peroxisome, "carrier_pair_73091_reverse", U)
parts: tuple[Component, ...] = (
    Exchange73087(
        carrier=carrier,
        fad_outer=fad_outer,
        fad_inner=fad_inner,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73087,
        loaded_reverse=loaded_reverse_73087,
    ).named("met_exchange_73087"),
    Exchange73091(
        carrier=carrier,
        fmn_outer=fmn_outer,
        fmn_inner=fmn_inner,
        amp_outer=amp_outer,
        amp_inner=amp_inner,
        calcium=calcium,
        loaded_forward=loaded_forward_73091,
        loaded_reverse=loaded_reverse_73091,
    ).named("met_exchange_73091"),
    Access(pool=loaded_forward_73087, ceiling=2 / T).named("met_loaded_forward_73087_access"),
    Access(pool=loaded_reverse_73087, ceiling=2 / T).named("met_loaded_reverse_73087_access"),
    Access(pool=loaded_forward_73091, ceiling=2 / T).named("met_loaded_forward_73091_access"),
    Access(pool=loaded_reverse_73091, ceiling=2 / T).named("met_loaded_reverse_73091_access"),
)
start: dict[Stock, Quantity] = {
    fad_inner: 0 * U,
    fmn_inner: 0 * U,
    loaded_forward_73087: 0 * U,
    loaded_reverse_73087: 0 * U,
    loaded_forward_73091: 0 * U,
    loaded_reverse_73091: 0 * U,
}
