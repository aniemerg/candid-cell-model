"""PMID 21965678 implicates SENP1/2 in MTA1 desumoylation.
Resolve nuclear SENP1 occupation alongside the existing effective
SENP6 route. Restrict capture to free SUMO2- or SUMO3-tagged MTA1,
before HDAC2 engagement. One hydrolase and one tagged substrate per
intermediate, returning the same enzyme, free MTA1 and the matching
mature SUMO paralog. Water buffered.

Compare equal MTA1 and SUMO input at different SENP1 availability
for HDAC2 capture, pS2 output and competing SUMO1 precursor cleavage.
Count occupied among both enzyme and tag totals. No cleavage of an
attached SUMO chain or extra K509 modification implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_mta1_sumo as target
from runs.contributions.l10_senp import senp1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MtaHydrolysis(Component):
    source = "Borrow MtaEdit 1 T unit encounter and assume a 1 T catalytic residence for either tag."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * substrate,
                 per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    hydrolyze = cycle(rate=turnover * held,
                      per_cycle=[move(1, held, plain), form(1, enzyme), form(1, tag)], publish_extent=True)


parts: tuple[Component, ...] = (Access(pool=senp1).named("senp1_substrate_access"),)
start: dict[Stock, Quantity] = {}
for edit in target.parts:
    if not isinstance(edit, target.MtaEdit):
        continue
    label = edit.tagged.key.split(".")[-1]
    held = cell.stock(nucleus, "senp1_" + label, U)
    parts += (
        MtaHydrolysis(enzyme=senp1, substrate=edit.tagged, held=held, plain=edit.plain,
                      tag=edit.sumo).named("senp1_edit_" + label),
    )
    start[held] = 0 * U
