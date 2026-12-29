"""RE-449872. Cytosolic acetaldehyde reaches the matrix aldehyde pool.

Reactome R-HSA-449872, in ethanol oxidation, carries acetaldehyde from
the cytosol into the mitochondrion, citing PMID 17567461; the event was
read from the queue record and the paper was not. The curators place it
as a black box event, with no transporter named.

Both pools are already here and both have owners. l10_dera makes
cytosolic acetaldehyde from deoxyribose 5-phosphate, and the matrix
pool of l03_etnppl, filled by ethanolamine-phosphate cleavage, is
oxidized to acetate by ALDH2 there and by ALDH1B1 in l03_aldh1b1. The
two never met, so cytosolic acetaldehyde had no mitochondrial fate and
matrix acetaldehyde had only one source.

Here the two pools equilibrate by passive passage, as l08_matrix_acetate
models for acetic acid, and the matrix aldehyde dehydrogenases pull on
the joint pool.

Another component sees what the event is for: acetaldehyde made in the
cytosol is cleared in the matrix, so ALDH2 and ALDH1B1 draw down the
cytosolic pool as well, each clearance spending matrix NAD and giving
NADH to complex I and acetate to the ACSS1 route of l03_sirt3, and
matrix acetaldehyde no longer rises without a cytosolic outlet.

Acetaldehyde is neutral and small, so no pH term or carrier is used,
unlike the acid transfer this file borrows from: passage is written as
equal in both directions. Permeability is assumed, not measured here.
Both pools start empty in their own modules, so the default cell is
unchanged. One molecule leaves one pool per molecule arriving in the
other. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_etnppl import aldehyde as inside
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dera import aldehyde as outside


class NeutralAldehydePassage(Component):
    source = (
        "Reactome R-HSA-449872 for the passage and its direction, with "
        "no transporter named there. Assumed: free permeation of a "
        "small neutral aldehyde with no charge or pH term, at the "
        "100/T permeability l08_matrix_acetate uses for the neutral "
        "fraction of acetic acid, applied in full and symmetrically, so "
        "the two pools equilibrate within a fraction of a T. Equal "
        "effective volumes and fixed membrane area, as in that module."
    )
    cyt: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    permeability = parameter(100 / T, nonnegative=True)
    entry = flow(source=cyt, target=matrix, rate=permeability * cyt, publish_total=True)
    exit_aldehyde = flow(source=matrix, target=cyt, rate=permeability * matrix, publish_total=True)


parts: tuple[Component, ...] = (
    NeutralAldehydePassage(cyt=outside, matrix=inside).named("l03b_acetaldehyde_passage"),
    Access(pool=outside).named("l03b_cytosolic_acetaldehyde_access"),
)
# Both pools keep their declarations, starts and other policies with
# their owners in l10_dera, l03_etnppl and l03_aldh1b1. Illustrative:
# pulse cytosolic acetaldehyde and compare matrix acetate, NADH and the
# cytosolic pool with the passage switched off.
start: dict[Stock, Quantity] = {}
