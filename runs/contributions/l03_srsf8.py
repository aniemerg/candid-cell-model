"""Optional human CLK1 pulse with exon 4 inclusion or skipping.

Q9BRL6 872457 (IBA) supports a splicing role only. PMC11571805 links
SRSF8 to enhanced exon 4 inclusion in HCT116 cells. Pool the other
activators and repressors as baseline rates. PMID 41369414 reports
decay of the skipped form in human monocytes. Borrow preferential loss
as a hypothesis, leaving both mature forms eligible for export.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import expression_sources
from runs.contributions.l04_u1 import free_u1
from runs.contributions.transcription import actb
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CLK1Choice(Component):
    source = (
        "Assume one effective U1 per precursor. At 1 U SRSF8 double the "
        "inclusion request from a matched 0.5/T baseline. Release U1 "
        "on either decision. Other spliceosome capacity is buffered."
    )
    precursor: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    capture = parameter(4 / (U * T), nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    promotion = parameter(0.5 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    decay = parameter(1 / T, nonnegative=True)
    allocation = share(engaged, capacity=ceiling * engaged, grant=proportional)
    bind = cycle(rate=capture * particle * precursor,
                 per_cycle=[spend(1, particle), spend(1, precursor), form(1, engaged)])
    include = cycle(rate=(basal + promotion * factor) * engaged,
                    per_cycle=[spend(1, engaged), form(1, particle), form(1, included)])
    skip = cycle(rate=basal * engaged,
                 per_cycle=[spend(1, engaged), form(1, particle), form(1, skipped)])
    # Borrow ACTB transport for both. Assume stable full-length product over 4 T.
    export = flow(source=included, target=full, rate=actb.transport * included, publish_total=True)
    truncate = flow(source=skipped, target=short, rate=actb.transport * skipped, publish_total=True)
    clear = flow(source=short, target=external("rna_fragments"), rate=decay * short, publish_total=True)


active = cell.stock(nucleus, "active_srsf8", U)
precursor = cell.stock(nucleus, "clk1_precursor", U)
engaged = cell.stock(nucleus, "clk1_u1", U)
included = cell.stock(nucleus, "clk1_exon4_included", U)
skipped = cell.stock(nucleus, "clk1_exon4_skipped", U)
full = cell.stock(cytosol, "clk1_full_mrna", U)
short = cell.stock(cytosol, "clk1_short_mrna", U)
choice = CLK1Choice(precursor=precursor, particle=free_u1, engaged=engaged, factor=active,
                    included=included, skipped=skipped, full=full, short=short)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced activation at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T effective lifetime.")
parts: tuple[Component, ...] = (choice, supply, loss)
# Add 1 U precursor and compare with zero promotion. Include clearance
# in the RNA balance, and count engaged particles in the U1 balance.
start: dict[Stock, Quantity] = {
    active: 1 * U, precursor: 0 * U, engaged: 0 * U, included: 0 * U,
    skipped: 0 * U, full: 0 * U, short: 0 * U,
}


# SRSF8 (UniProt Q9BRL6) supplies the nucleus pool read by CLK1Choice.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "SRSF8", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
