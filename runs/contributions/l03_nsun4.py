"""Treat a pulse of 12S particles separately from existing assembly inputs.

Reactome R-HSA-6793057 (human mt-12S C841). UniProt Q96CB9 and
PMIDs 21531335, 23022348 distinguish the MTERF4-independent SSU role
from LSU maturation. Retain l06_mterf4 import of already paired chains. Resolve subsequent
exchange only while the imported dimer is off the large subunit.
The optional marked cohort proceeds to METTL17, an assumed ordering.
Other particles retain their previous paths because the requirement
for this particular mark in every assembly is unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_mterf4 import dimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_mettl17 import immature
from runs.contributions.l03_mettl8 import sah, sam
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmallSubunitMark(Component):
    source = (
        "R-HSA-6793057, one SAM to SAH per 5-methylcytidine. Borrow "
        "TRMT61B saturation turnover (1/T) and assumed 1 U donor and "
        "particle half-saturation amounts. METTL17 occupancy follows "
        "the transfer with intervening processing treated as fast."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    methylate = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor) * unmarked / (1 * U + unmarked),
        per_cycle=[spend(1, unmarked), spend(1, donor), form(1, marked), form(1, product)],
        publish_extent=True,
    )


class NsunPartition(Component):
    source = (
        "Q7Z6M4, CPX-885 and PMID 34135320. One NSUN4 per "
        "MTERF4. Assume reversible pairing at 1/(U T) with "
        "10 T residence matching free dimer retirement. Keep "
        "donor binding implicit until 12S methyl transfer. "
        "Only unpaired NSUN4 reaches C841 in this limiting case."
    )
    adaptor: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    assemble = cycle(rate=binding * adaptor * writer,
                     per_cycle=[spend(1, adaptor), spend(1, writer), form(1, complexed)],
                     publish_extent=True)
    dissociate = cycle(rate=release * complexed,
                       per_cycle=[spend(1, complexed), form(1, adaptor), form(1, writer)])


adaptor = cell.stock(matrix, "free_mature_mterf4", U)
active = cell.stock(matrix, "nsun4_for_small_subunit", U)
unmarked = cell.stock(matrix, "pre_ssu_unmodified_c841", U)
mark = SmallSubunitMark(enzyme=active, donor=sam, product=sah, unmarked=unmarked, marked=immature)
parts: tuple[Component, ...] = (
    mark,
    NsunPartition(adaptor=adaptor, writer=active, complexed=dimer),
    Access(pool=adaptor).named("unpaired_mterf4_access"),
    Access(pool=active).named("free_nsun4_access"),
    # The C841 mark here and ERAL1 binding in l03_eral1 both draw on the
    # unmodified pre-SSU particle.
    Access(pool=unmarked).named("l03b_pre_ssu_unmodified_access"),
    degradation(adaptor, 0.1 / T, source="Assume same free lifetime as the dimer."),
    synthesis(active, 0.05 * U / T, source="Assume delivery balances unit SSU-directed pool."),
    degradation(active, 0.05 / T, source="Borrow 20 T TRMT61B lifetime."),
)
start: dict[Stock, Quantity] = {adaptor: 0 * U, active: 1 * U, unmarked: 0 * U}
# At matched imported dimer vary free MTERF4. Compare SAH from
# C841 with 16S exposure. Count one NSUN4 on each bound dimer.
