"""Conditional PAPST2 route for Golgi glycoconjugate sulfation.

Compare a colon-like PAPST2-rich pulse with PAPST1 at equal total sites.
Follow sulfated products and BPNT1 substrate. Each granted exchange
preserves the nucleotide sum on both sides of the Golgi membrane.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_gal3st1 import paps as lumen, pap as counter
from runs.contributions.l10_sult2b1 import paps, pap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PapstTwo(Component):
    source = (
        "Q9H1N7 RHEA:76063. PMID 16492677 human PAPST2 in yeast "
        "apparent PAPS Km 2.2 micromolar and human colon cell sulfation. "
        "Use PAPST1 bath scale of 1 micromolar cytosolic donor per U. "
        "Assume the same 1 U luminal PAP midpoint, 2/T turnover and "
        "net inward PAPS drive. Share PAP at the sum of both dilute "
        "PAP demands at unit carrier and saturating cytosolic donor."
    )
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(2.2 * U, within=(0.001, 1000))
    limit = parameter(4 / T, nonnegative=True)
    access = share(spent, capacity=limit * spent, grant=proportional)
    _rate = turnover * carrier * donor / (donor + half) * spent / (spent + 1 * U)
    exchange = cycle(rate=_rate, per_cycle=[move(1, donor, inside), move(1, spent, returned)],
                     publish_extent=True)


carrier = cell.stock(cytosol, "golgi_active_slc35b3", U)
route = PapstTwo(carrier=carrier, donor=paps, inside=lumen, spent=counter, returned=pap)
supply = synthesis(carrier, 0 * U / T, source="Optional PAPST2 pulse without continued insertion.")
loss = degradation(carrier, 0.05 / T, source="Match PAPST1 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
