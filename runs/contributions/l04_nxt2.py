"""CPX-2435 (inferred 2:2), doi:10.1038/s41467-025-61463-0.
Human testis interactions support NXT2 as a partner for NXF1.
Represent a conditional transcript in the existing CEP112 context
by CFAP61. This is a generic cargo example, not evidence of selective
transport or of a requirement for two heterodimers on every RNA.
Assume rapid adaptor exchange and immediate return of intact receptor
after export. Allow the conventional NXT1 pair to carry the same RNA.

Compare matched nuclear RNA and NXT1 with and without NXT2 for free
NXF1, other TAP cargo and CFAP61 available to CEP112. Count one of
each protein per pair, two of each in empty or loaded tetramer and
one message per loaded receptor. Do not also supply the same message
in the cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_nxf1 as export, l04_cep112 as target
from runs.contributions.l04_adar2 import HostDelivery
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class DoubleReceptor(Component):
    source = "Assume paired receptor association at 1/(U T), 4 T residence as for NXF1:NXT1."
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    join = cycle(rate=association * pair * pair,
                 per_cycle=[spend(2, pair), form(1, complete)])
    split = cycle(rate=release * complete,
                  per_cycle=[spend(1, complete), form(2, pair)])


free, pair, complete, incoming, first, second = (
    cell.stock(nucleus, name, U) for name in (
        "free_nxt2", "nxf1_nxt2", "paired_nxf1_nxt2", "cfap61_export_ready",
        "cfap61_nxf1_nxt1", "cfap61_paired_nxf1_nxt2",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=export.tap).named("nxf1_partner_access"),
    Access(pool=pair).named("nxt2_pair_access"),
    Access(pool=complete).named("nxt2_complete_access"),
    Access(pool=incoming).named("cfap61_export_access"),
    CapPartner(cap=export.tap, partner=free, occupied=pair, association=1 / (U * T),
               dissociation=0.25 / T).named("nxt2_tap_pair"),
    DoubleReceptor(pair=pair, complete=complete),
    # Match 1 T unit-input capture and 1 T transit across both receptors.
    *(HostDelivery(nuclear=incoming, receptor=receptor, loaded=bound,
                   message=target.targets["cfap61"][0]).named("cfap61_" + name)
      for name, receptor, bound in (("nxt1", export.pair, first), ("nxt2", complete, second))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, complete, incoming, first, second)}
