"""Reactome 99 R-HSA-9969523. Resolve the intermediate chains before
heavy-chain recruitment. For the resolved pulse supply separate chain
amounts and leave l10_dnai4.partners at zero. Any supplied prepacked
complements compete for the same DNAI4 and must exclude the loose sets.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_dnai4 import dnai4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntermediateChains(Component):
    source = (
        "One of each named chain per set. Lump association order and "
        "match the l10_dnai4 capture hazard at unit inputs. Assume a "
        "4 T residence, intermediate between capture and free DNAI4 loss. "
        "Only the free chain is subject to that loss."
    )
    ic3: Stock = reads_amount(U)
    ic4: Stock = reads_amount(U)
    ic7: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(trimer, capacity=limit * trimer, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    join = cycle(rate=capture * ic3 * ic4 * ic7,
                 per_cycle=[spend(1, ic3), move(1, ic4, trimer), spend(1, ic7)],
                 publish_extent=True)
    split = cycle(rate=release * trimer,
                  per_cycle=[form(1, ic3), move(1, trimer, ic4), form(1, ic7)])


dnai3 = cell.stock(cytosol, "free_dnai3", U)
dnai7 = cell.stock(cytosol, "free_dnai7", U)
trimer = cell.stock(cytosol, "dnai3_dnai4_dnai7", U)
assembly = IntermediateChains(ic3=dnai3, ic4=dnai4, ic7=dnai7, trimer=trimer)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dnai3, dnai7, trimer)}
