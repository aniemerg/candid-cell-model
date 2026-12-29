"""R-HSA-71726, cytosolic PPA1 dimer. Human structures PMID 33036755
support a metal-containing active site per chain. Select the functional
dimer form in Reactome. Each pairing event creates one dimer represented
by TWO site equivalents in l10_ppa1.active. Assume both sites competent
and no isolated-chain activity. Keep Mg implicit as in the PPi law.

Use an optional message pulse, reducing initial active sites or their
background replacement for a matched-chain comparison. Translation
makes only unassembled subunits. Existing site supply represents intact
background material. Existing loss retires dimer equivalents at half
the site flux. Track one PPi to two Pi in the original catalytic owner.
Hepatocyte total abundance (PMID 35579278) does not fix assembly state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l10_ppa1 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PpaAssembly(Component):
    source = (
        "Assume a 1/T fractional depletion of free chains at 1 U. "
        "Use a symmetry factor of one half and stable assembly."
    )
    chain: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    pair = cycle(rate=binding * chain * chain,
                 per_cycle=[spend(2, chain), form(2, sites)], publish_extent=True)


message, inactive, engaged, chain = (cell.stock(cytosol, "ppa1_" + key, U)
                                     for key in ("message", "short_tail", "engaged", "monomer"))
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("ppa1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_ppa1"),
    Access(pool=chain).named("ppa1_chain_access"),
    degradation(chain, 0.1 / T, source="Borrow existing site lifetime."),
    PpaAssembly(chain=chain, sites=active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, chain)}
