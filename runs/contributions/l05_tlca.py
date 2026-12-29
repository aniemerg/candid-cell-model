"""Human-GEM MAR01843 reversible bookkeeping, RHEA:14016.
PMC6682732 supports TLCA 3-sulfate identity. Reverse transfer is
a model assumption, not inferred human net flux. Optional hepatic
pulse after uptake. Capture draws free SULT2A1 from glycolithocholate
processing. Assume 1/(U T) capture and 1/T escape. Borrow 1/T and
1 U donor half scale from GLCA with PAP competition, buffered H+.
Assume 0.01/(U T) reverse scale to favour transfer from activated
donor. Preserve one bile salt per held complex and sulfate across
PAPS and product. Only free enzyme is exposed to loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l10_sult2a1 import active, pap, paps
from runs.contributions.l09_turnover import Access


class TaurolithocholateTransfer(Component):
    source = __doc__
    tlca: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    paps: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(0.01 / (U * T), nonnegative=True)
    _total = 1 * U + pap + paps
    capture = cycle(rate=bind * active * tlca,
                    per_cycle=[spend(1, active), spend(1, tlca), form(1, held)])
    release = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, active), form(1, tlca)])
    transfer = cycle(rate=forward * held * paps / _total,
                     per_cycle=[spend(1, held), spend(1, paps), form(1, active),
                                form(1, sulfate), form(1, pap)], publish_extent=True)
    return_sulfate = cycle(rate=reverse * active * sulfate * pap / _total,
                           per_cycle=[spend(1, active), spend(1, sulfate), spend(1, pap),
                                      form(1, held), form(1, paps)], publish_extent=True)


tlca = cell.stock(cytosol, "taurolithocholate", U)
held = cell.stock(cytosol, "sult2a1_tlca", U)
sulfate = cell.stock(cytosol, "taurolithocholate_3_sulfate", U)
reaction = TaurolithocholateTransfer(
    tlca=tlca,
    held=held,
    sulfate=sulfate,
    active=active,
    pap=pap,
    paps=paps,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=active).named("free_sult2a1_access"),
    Access(pool=held).named("sult2a1_tlca_access"),
)
start: dict[Stock, Quantity] = {
    tlca: 0 * U,
    held: 0 * U,
    sulfate: 0 * U,
}
