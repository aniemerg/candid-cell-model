"""P09668. Use mature mini-chain-bearing cathepsin H in the lysosome.
PMID 14621998 distinguishes human mini-chain deletion endopeptidase.
Borrow preference for exposed Leu from porcine spleen oligopeptide
hydrolysis (PMID 3392049). Assume both the TAPL nine-residue tracer
and its first TPP1 triplet qualify. One cleavage supplies one leucine
to SLC38A9 and leaves eight or two residues still peptide-bound.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_zinc import acid, lysosome
from runs.contributions.l09_abcb9 import imported, residual
from runs.contributions.l09_ppt1 import lumen
from runs.contributions.l09_tpp1 import first
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Aminopeptidase(Component):
    source = (
        "Borrow TPP1 1/T service, 1 U acid permission midpoint and "
        "equal 1 U apparent Km for accessible peptides competing at "
        "one site. Buffer water. Pool identical octapeptides with PLBD1."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme * acid / (1 * U + acid) / (1 * U + nine + three)
    whole = cycle(rate=_rate * nine, per_cycle=[move(1, nine, eight), form(1, leucine)],
                  publish_extent=True)
    fragment = cycle(rate=_rate * three, per_cycle=[move(1, three, two), form(1, leucine)],
                     publish_extent=True)


enzyme = cell.stock(lysosome, "mature_ctsh", U)
dipeptide = cell.stock(lysosome, "ctsh_residual_dipeptide", U)
parts: tuple[Component, ...] = (
    Aminopeptidase(enzyme=enzyme, acid=acid, nine=imported, three=first,
                   eight=residual, two=dipeptide, leucine=lumen).named("ctsh_leucine"),
    Access(pool=first).named("tpp1_first_triplet_access"),
    # Cystatin F in l09_cst7 binds the mature enzyme beside the loss here.
    Access(pool=enzyme).named("mature_ctsh_access"),
    synthesis(enzyme, 0.1 * U / T, source="Assume equal mature enzyme supply to TPP1."),
    degradation(enzyme, 0.1 / T, source="Borrow TPP1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, dipeptide: 0 * U}
