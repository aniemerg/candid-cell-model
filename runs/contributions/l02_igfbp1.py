"""P08833 PMID 1715565. Human HepG2-secreted phosphorylated IGFBP1
had sixfold higher IGF1 affinity than after dephosphorylation. Use the
ratio only. Keep extracellular input forms fixed and omit conversion,
proteolysis and integrin engagement. No tissue source inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PhosphoCarrier(ProteoglycanRetention):
    source = (
        "Borrow IGFBP2 capture 1/(U T) and dissociation 0.25/T for "
        "the unmarked form. Assume the entire affinity ratio reflects "
        "slower dissociation, giving 24 T marked residence."
    )


plain, marked, held, retained = states = tuple(
    cell.stock(cytosol, "outside_" + label, U) for label in (
        "igfbp1", "phospho_igfbp1", "igf1_igfbp1", "igf1_phospho_igfbp1",
    )
)
parts: tuple[Component, ...] = (
    PhosphoCarrier(core=plain, partner=released, bound=held).named("unmarked_igfbp1"),
    PhosphoCarrier(core=marked, partner=released, bound=retained, off=(0.25 / 6) / T).named("marked_igfbp1"),
    # l07_foxo3_igfbp1 now secretes the marked form and clears it, so IGF1
    # capture and clearance both draw it. Its one policy sits here.
    Access(pool=marked).named("outside_phospho_igfbp1_access"),
)
# Compare IGF1R capture at equal total carrier with different marked
# fractions. Both bound states retain one IGF1 and one matching carrier.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
