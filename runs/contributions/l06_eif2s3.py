"""Assembly of a supplied eIF2 cohort before initiator tRNA delivery.

P41091 row 261313 (ISS) supports initiator tRNA binding by EIF2S3.
Row 261336 (IDA) and PMID 23063529 (human cell co-association) place
gamma in a heterotrimer and show that impaired beta association reduces
complex integrity. Model this upstream constraint on delivery. The ready
factor feeds l05_keops.delivery with tracked modified tRNA and the basal
l05_exchange route with implicit tRNA. Neither route uses isolated gamma.

Compare equal alpha-gamma and beta pulses with slower beta recruitment.
One new ready or spent trimer accounts for one of each supplied partner.
The original assembled cohort stays in the same ready/spent inventory.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_exchange import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EIF2Assembly(Component):
    source = (
        "PMID 23063529. Assume preassociated alpha-gamma, available GTP "
        "and negligible dissociation or protein turnover over one 4 T pulse. "
        "At 0.125 U of each partner (the reference eIF2 amount), assume "
        "initial fractional assembly of 1/T, like the exchange rate. "
        "The assembly order and kinetics are illustrative."
    )
    alpha_gamma: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    recruitment = parameter(8 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=recruitment * alpha_gamma * beta,
        per_cycle=[spend(1, alpha_gamma), spend(1, beta), form(1, trimer)],
        publish_extent=True,
    )


alpha_gamma = cell.stock(cytosol, "eif2_alpha_gamma", U)
beta = cell.stock(cytosol, "eif2_free_beta", U)
assembly = EIF2Assembly(alpha_gamma=alpha_gamma, beta=beta, trimer=ready)
parts: tuple[Component, ...] = (assembly,)
# No extra partners in the reference run. Background abundance is unknown.
start: dict[Stock, Quantity] = {alpha_gamma: 0 * U, beta: 0 * U}
