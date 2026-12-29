"""PNLDC1 Q8NA58, PMID 27515512. Human enzyme poly(A) hydrolysis
supports 5'-AMP release. Model one terminal cleavage on an optional
ER-accessible polyadenylated message population, assuming cytosolic
exposure and buffered water and Mg. No target specificity, further
trimming or loss of translation competence inferred. Track the RNA
after one cleavage separately, not as a fully deadenylated product.

Compare equal eligible pulses with and without enzyme for cytosolic
AMP supply to adenylate kinase. RNA remains constant across tail
states and one terminal adenylate transfers to AMP per event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalHydrolysis(Component):
    source = "Assume one exposed end hydrolyzed in 1 T at 1 U active PNLDC1. Effective dilute regime."
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    shortened: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=cleavage * enzyme * intact,
                 per_cycle=[move(1, intact, shortened), form(1, product)], publish_extent=True)


active = cell.stock(cytosol, "er_surface_pnldc1", U)
incoming = cell.stock(cytosol, "er_exposed_polya_message", U)
shorter = cell.stock(cytosol, "er_polya_message_minus_one", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional active membrane enzyme pulse, insertion implicit."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime, slow relative to cleavage."),
    TerminalHydrolysis(enzyme=active, intact=incoming, shortened=shorter, product=amp).named("pnldc1_terminalhydrolysis"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, incoming, shorter)}
