"""R-HSA-427394. Track one promoter-overlapping pRNA and the
remaining spacer material per processed IGS transcript. PMC5494521
Fig 2C, mouse cells, supports a DHX9 requirement without requiring
its ATPase activity. Transfer scaffolding to an optional somatic
human nucleolar cohort distinct from cytosolic OCT4 translation.
Buffer the unidentified cutting machinery. Compare equal IGS
pulses with varying nuclear DHX9 for NoRC capture and DNMT3B use.
Count bound guide in NoRC states. No nucleotide yield inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_norc_dnmt import guide
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SpacerProcessing(Component):
    source = "Assume 1 T unit encounter as for NoRC guide loading and 1 T cleavage as for FOS."
    precursor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=encounter * precursor * factor,
                    per_cycle=[move(1, precursor, held), spend(1, factor)])
    resolve = cycle(rate=processing * held,
                    per_cycle=[move(1, held, product), form(1, factor), form(1, remainder)],
                    publish_extent=True)


precursor, dhx9, held, remainder = (
    cell.stock(nucleus, key, U) for key in
    ("igs_rrna", "nucleolar_dhx9", "dhx9_igs_rrna", "igs_flank_sets")
)
parts: tuple[Component, ...] = (
    SpacerProcessing(precursor=precursor, factor=dhx9, held=held, product=guide, remainder=remainder),
    Access(pool=dhx9).named("nucleolar_dhx9_access"),
    synthesis(dhx9, 0.05 * U / T, source="Assume free nuclear supply balancing 0.5 U."),
    degradation(dhx9, 0.1 / T, source="Borrow cytosolic DHX9 10 T lifetime."),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, dhx9: 0.5 * U, held: 0 * U, remainder: 0 * U}
