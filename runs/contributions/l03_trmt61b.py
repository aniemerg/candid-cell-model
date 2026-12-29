"""Q9BVS5 GO:0016433 and GO:0160107. PMID 23097428 reconstitutes
A58 methylation on human mt-tRNA Leu(UUR). PMID 27631568 identifies
16S m1A947. Supply an optional additional 16S cohort that enters
MTERF4 maturation after marking. This ordering is hypothetical and
does not impose obligatory marking on existing immature subunits.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_mrps10 import material, small
from runs.contributions.l06_mterf4 import mature_large
from runs.contributions.l06_mterf4 import immature
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CompetitiveMethylation(Component):
    source = (
        "Assume equal RNA affinities and rapid competitive occupancy. "
        "Use unit half saturation for each RNA alone and SAM. Choose "
        "one turnover per T at saturation to match the MTERF4 time "
        "scale. Allow four unit donor demands per T across writers."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    rrna: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    co1: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(4 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)
    mark_leu = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor) * trna / (1 * U + trna + rrna + co1),
        per_cycle=[spend(1, trna), spend(1, donor), form(1, marked), form(1, product)],
        publish_extent=True,
    )
    mark_lsu = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor) * rrna / (1 * U + trna + rrna + co1),
        per_cycle=[spend(1, rrna), spend(1, donor), form(1, particle), form(1, product)],
        publish_extent=True,
    )


    # Reactome R-HSA-9937508, human matrix poly(A)-MT-CO1 A1472.
    mark_co1 = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor) * co1 / (1 * U + trna + rrna + co1),
        per_cycle=[spend(1, co1), spend(1, donor), form(1, modified), form(1, product)],
        publish_extent=True,
    )


class Co1Output(Component):
    source = (
        "Li et al., Mol Cell 68, 993-1005 (2017), human mitochondrial "
        "coding-region m1A and translational repression. Assume half "
        "completion efficiency for A1472 alone, not a measured effect. "
        "Borrow MRPS10 output per material unit with 1 U of each subunit "
        "and template. Assume rapid subunit reuse, insertion and buffered "
        "energy. The extra template cohort shares finite peptide material "
        "with generic translation, capped at two pool equivalents per T."
    )
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    relative = parameter(0.5, nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    translate = cycle(
        rate=activity * ssu * lsu * (unmarked + relative * modified) * precursor,
        per_cycle=[spend(1, precursor), form(1, product)], publish_extent=True,
    )


active, trna, marked, rrna, co1, modified, protein = (
    cell.stock(matrix, name, U) for name in
    ("active_trmt61b", "mt_leu_uur_unmarked", "mt_leu_uur_m1a58", "lsu_before_m1a947",
     "poly_a_mt_co1", "poly_a_mt_co1_m1a1472", "new_mt_co1_subunit")
)
writer = CompetitiveMethylation(
    enzyme=active, donor=sam, product=sah, trna=trna, marked=marked,
    rrna=rrna, particle=immature, co1=co1, modified=modified,
)
output = Co1Output(ssu=small, lsu=mature_large, unmarked=co1, modified=modified,
                   precursor=material, product=protein)
parts: tuple[Component, ...] = (
    writer, output,
    synthesis(active, 0.05 * U / T, source="Balance unit competent oligomer delivery."),
    degradation(active, 0.05 / T, source="Borrow METTL8 mean life of 20 T."),
)
# Template sum stays fixed. The three methylation extents sum to SAH made here.
start: dict[Stock, Quantity] = {
    active: 1 * U, trna: 0 * U, marked: 0 * U, rrna: 0 * U,
    co1: 0 * U, modified: 0 * U, protein: 0 * U,
}
