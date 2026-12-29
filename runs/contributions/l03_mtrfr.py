"""Optional split human mitochondrial ribosome cohort.

Reactome R-HSA-9937403 and 9937374. Each initial split particle carries
one 39S, mRNA, peptidyl-tRNA, a second tRNA, MALSU1, the MIEF1 upstream
ORF microprotein and NDUFAB1. The initial pulse includes these bound
copies in addition to free pools. No intact mitochondrial fission
protein is charged. The second tRNA exits on rescue factor recruitment.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l06_mterf4 import mature_large
from runs.contributions.l10_acp import free
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixRescue(Component):
    source = (
        "Human cryo-EM PDB 7A5H, doi:10.1126/science.abc7782. Treat "
        "MTRFR and MTRES1 as one competent pair. Resolve hydrolysis before RNA "
        "release and recycling after binding. Assume water in excess, "
        "immediate 39S reuse and no loss of bound factors. At unit pair "
        "abundance give each stage one T like MTERF4 maturation, with "
        "free pair exits capped at two pools/T as for matrix ACP."
    )
    split: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    reusable: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    bind = cycle(
        rate=capture * split * pair,
        per_cycle=[spend(1, split), spend(1, pair), form(1, bound), form(1, trna)],
        publish_extent=True,
    )
    # PMID 33243891. Assume a 1 T interval after chain release
    # while the spent tRNA and both rescue factors remain on 39S.
    cleavage = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=cleavage * bound,
        per_cycle=[spend(1, bound), form(1, cleaved), form(1, peptide)],
        publish_extent=True,
    )
    recycle = cycle(
        rate=release * cleaved,
        per_cycle=[spend(1, cleaved), form(1, pair), form(1, reusable), form(1, carrier),
                   form(1, scaffold), form(1, message), form(1, trna)],
        publish_extent=True,
    )


split, pair, bound, scaffold, message, trna, peptide = (
    cell.stock(matrix, name, U) for name in (
        "split_39s_malsu1_mief1_mp_ndufab1", "mtrfr_mtres1", "mtrfr_mtres1_bound_39s",
        "released_malsu1_mief1_mp", "rescued_matrix_message", "released_matrix_trna",
        "aborted_matrix_peptide",
    )
)
cleaved = cell.stock(matrix, "mtrfr_mtres1_deacylated_39s", U)
rescue = MatrixRescue(cleaved=cleaved,
    split=split, pair=pair, bound=bound, reusable=mature_large, carrier=free,
    scaffold=scaffold, message=message, trna=trna, peptide=peptide,
)
parts: tuple[Component, ...] = (
    rescue,
    synthesis(pair, 0.1 * U / T, source="Balance translation, import and pairing at 1 U."),
    degradation(pair, 0.1 / T, source="Borrow NDUFAB1 free mean lifetime of 10 T."),
)
# Split + bound + released peptide counts the initial stalled population.
start: dict[Stock, Quantity] = {
    # At fixed pair supply vary recycling. Peptide minus completed
    # recycling counts sequestered 39S, pair, scaffold and ACP
    # after hydrolysis. Only recycled 39S can rejoin translation.
    cleaved: 0 * U, pair: 1 * U, split: 0 * U, bound: 0 * U, scaffold: 0 * U,
    message: 0 * U, trna: 0 * U, peptide: 0 * U,
}
