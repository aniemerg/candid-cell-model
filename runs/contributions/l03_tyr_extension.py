"""R-HSA-380170 supplies Tyr-tRNA via YARS2. Follow its use on the
PARS2 peptide tracer. R-HSA-5389845 and R-HSA-5419269 support
GTP hydrolysis during delivery and TSFM exchange. As for PARS2,
lump through release of spent tRNA, leaving translocation energy
implicit. The small subunit indexes available translating particles.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_pars2 import product as acceptor
from runs.contributions.l03_terminal_arg import ready, spent
from runs.contributions.l03_yars2 import charged, free, held
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TyrExtension(Component):
    source = "Borrow terminal Arg recapture 1/(U T). Assume dilute extension 0.1/(U² T)."
    recycled: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    particles: Stock = reads_amount(U)
    longer: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    reload = cycle(rate=capture * recycled * loaded,
                   per_cycle=[move(1, loaded, ternary), spend(1, recycled)], publish_extent=True)
    extend = cycle(rate=activity * particles * chain * ternary,
                   per_cycle=[move(1, chain, longer), move(1, ternary, carrier),
                              form(1, used), form(1, pi)], publish_extent=True)


product = cell.stock(matrix, "tyr_extended_peptide", U)
parts: tuple[Component, ...] = (
    TyrExtension(recycled=ready, loaded=charged, ternary=held, chain=acceptor, particles=small,
                 longer=product, carrier=free, used=spent, pi=phosphate),
    Access(pool=ready).named("recycled_tufm_gtp_access"),
    Access(pool=charged).named("matrix_tyrosyl_trna_access"),
    # Both leucine limbs of l03_lars2_elongation extend this chain.
    Access(pool=product).named("tyr_extended_peptide_access"),
)
# One TUFM:GTP from TSFM can support either terminal Arg or Tyr.
# Each extension restores one tRNA and transfers one GDP with TUFM.
start: dict[Stock, Quantity] = {product: 0 * U}
