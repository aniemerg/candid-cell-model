"""Mitochondrial message delivery to existing small subunits.

R03 P42704 267255 (mRNA binding, IDA). Beta-tubulin binding (267270)
does not establish that a matrix pool can compete for cortical tracks.
PMID 39134711, human mitoribosome cryo-EM and profiling, instead supports
LRPPRC-SLIRP delivery through small-subunit contacts and differential
dependence across mRNAs. Pool transcript identities. Assume a preassembled
delivery factor and a reusable message cohort with no loss over the pulse.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter,
    reads_amount, reads_flow, spend,
)
from runs.contributions.l03_mrps10 import small, synthesis
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixMessageDelivery(Component):
    source = (
        "PMID 39134711. Reversible loading of one effective template per "
        "carrier followed by contact-dependent delivery and reuse of both. "
        "Treat delivery flux per small subunit as a proxy for initiation. "
        "Half the reference output is assumed independent of this route, "
        "allowing unequal dependence without assigning transcript identity."
    )
    carrier: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ribosomes: Stock = reads_amount(U)
    output: Flow = reads_flow(U / T)
    # At 1 U each of carrier, template and ribosomes, 0.5 U loaded balances
    # loading (2 * 0.5 * 0.5) and delivery (1 * 0.5) in U/T. This restores
    # reference translation at that operating point. Synthetic coefficients.
    loading = parameter(2 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=loading * carrier * message,
                 per_cycle=[spend(1, carrier), spend(1, message), form(1, loaded)])
    deliver = cycle(rate=transfer * loaded * ribosomes,
                    per_cycle=[spend(1, loaded), form(1, carrier), form(1, message)],
                    publish_extent=True)
    # The original flow still spends matrix material for every product.
    initiation = control(target=output, replace=output.baseline * (0.5 + transfer * loaded * (1 * T)))


carrier = cell.stock(matrix, "lrpprc_slirp_free", U)
message = cell.stock(matrix, "matrix_template_free", U)
loaded = cell.stock(matrix, "lrpprc_slirp_template", U)
delivery = MatrixMessageDelivery(
    carrier=carrier, message=message, loaded=loaded, ribosomes=small, output=synthesis.make,
)
parts: tuple[Component, ...] = (delivery,)
start: dict[Stock, Quantity] = {carrier: 1 * U, message: 1 * U, loaded: 0 * U}
