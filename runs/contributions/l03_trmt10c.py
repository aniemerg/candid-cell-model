"""R-HSA-6787594. PMID 10529209, human mitochondrial Lys tRNA in
vitro, supports cloverleaf formation upon A9 methylation. PMID 25925575
and doi:10.1038/s41594-021-00637-y distinguish the TRMT10C–SDR5C1
methylation subcomplex from PRORP cleavage. Assume a processed RNA
pulse with A9 modification before PUS1, not an obligatory order.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l04_pus1 import precursor
from runs.contributions.l10_hsd17b10 import active as sdr5c1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReaderAssembly(Component):
    source = (
        "CPX-6155. Reserve one SDR5C1 tetramer and two TRMT10C "
        "chains before PRORP recruitment. Treat HSD17B10 activity "
        "units as free tetramers, unavailable for oxidation while "
        "bound. Assume concerted binding at 0.25 U/T with unit pools "
        "and 2 T residence, protecting bound subunits from free loss."
    )
    reader: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    bind = parameter(0.25 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=bind * reader * reader * partner,
                     per_cycle=[spend(2, reader), spend(1, partner), form(1, paired)])
    separate = cycle(rate=release * paired,
                     per_cycle=[spend(1, paired), form(2, reader), form(1, partner)])


class PurineNine(Component):
    source = (
        "CPX-6161. Assume mutually exclusive Ile and Lys binding at "
        "one productive site and independent SAM occupancy. Use unit "
        "RNA and donor midpoints and 1/T turnover per assembled reader "
        "to retain the dilute slope. No net NAD use."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    methylate = cycle(
        rate=activity * enzyme * unmarked / (1 * U + unmarked + competitor)
             * donor / (1 * U + donor),
        per_cycle=[spend(1, unmarked), spend(1, donor), form(1, folded), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "competent_trmt10c", U)
# Mathieson PMID 29449567 Data 2 row 5077, non-dividing primary human
# hepatocytes, 63.063 and 63.905 h, gene level. Use the mean at the
# local 10 min/T clock. Replaces a borrowed 10 T lifetime.
loss = 0.693147 / (63.484 * 6 * T)
unmarked = cell.stock(matrix, "mt_lys_before_m1a9", U)
paired = cell.stock(matrix, "trmt10c_pair_sdr5c1_tetramer", U)
ile = cell.stock(matrix, "mt_ile_before_m1g9", U)
writer = PurineNine(competitor=ile, enzyme=paired, donor=sam, product=sah,
                    unmarked=unmarked, folded=precursor).named("lys_trmt10c")
parts: tuple[Component, ...] = (
    ReaderAssembly(reader=active, partner=sdr5c1, paired=paired),
    Access(pool=active).named("free_trmt10c_access"),
    Access(pool=sdr5c1).named("free_sdr5c1_access"),
    # l03_rna19 also draws assembled readers into CPX-2240 with ELAC2.
    Access(pool=paired).named("trmt10c_sdr5c1_platform_access"),
    writer,
    synthesis(active, loss * (1 * U), source="Balance unit free TRMT10C."),
    degradation(active, loss, source="Whole-cell TRMT10C half-life proxy above."),
)
# Vary TRMT10C at fixed unit RNA input. Each SAH produced by this
# route accounts for one new PUS1 substrate destined for KARS1.
start: dict[Stock, Quantity] = {ile: 0 * U, paired: 0 * U, active: 1 * U, unmarked: 0 * U}


# Human TRMT10C, UniProtKB 2026_04 Q7L0Y3. Use shared matrix delivery for a reviewed human
# transit-peptide annotation. TOM, TIM23-PAM and MPP passage are assumed.
# CPX-6155. ReaderAssembly consumes two free TRMT10C chains and one HSD17B10 tetramer. The
# assembled reader supplies RNA modification.
expression_birth = expression_sources.replace_supply(
    parts, "TRMT10C", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
