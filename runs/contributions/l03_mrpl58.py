"""Q14197 RHEA:54448, PMID 20186120 and PMC4814080.
Select intact 55S stalled at a truncated message with open A
site. Assume soluble ICT1 acting in trans as in biochemical
release assays, separate from structural copies in ribosomes
and the split 39S cohort of MTRFR.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_hemk1 import active as hemk1
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_gtpbp6 import vacant
from runs.contributions.l03_rars2 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NonstopRelease(Component):
    source = (
        "Choose one peptidyl-tRNA Arg per stalled particle. Hydrolyze "
        "the ester (R-HSA-9937719). Buffer water and protons. Release "
        "RNA and factor before splitting. Borrow one T capture at unit "
        "inputs and split the one T residence equally across cleavage and dissociation."
    )
    enzyme: Stock = reads_amount(U)
    stalled: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    recruit = cycle(
        rate=binding * enzyme * stalled,
        per_cycle=[spend(1, enzyme), spend(1, stalled), form(1, bound)], publish_extent=True,
    )
    release = cycle(
        rate=turnover * bound,
        per_cycle=[move(1, bound, cleaved), form(1, peptide)], publish_extent=True,
    )
    depart = cycle(
        rate=off * cleaved,
        per_cycle=[spend(1, cleaved), form(1, enzyme), form(1, trna),
                   form(1, message), form(1, empty)], publish_extent=True,
    )


active, stalled, bound, peptide, message = (
    cell.stock(matrix, name, U) for name in (
        "free_ict1", "nonstop_55s_peptidyl_trna_arg", "ict1_on_55s",
        "truncated_peptide_ending_arg", "released_nonstop_message",
    )
)
spent = cell.stock(matrix, "ict1_on_deacylated_55s", U)
spent_marked = cell.stock(matrix, "methylated_ict1_on_deacylated_55s", U)
route = NonstopRelease(cleaved=spent, enzyme=active, stalled=stalled, bound=bound, trna=free,
                       peptide=peptide, message=message, empty=vacant)

class RescueFactorMark(Component):
    source = (
        "R-HSA-9937724, PMIDs 33878294, 27029019. PMID 35260756 "
        "identifies MRPL58 as a HEMK1 client. Assume free ICT1 is "
        "accessible with the same transfer rate as MTRF1L. Keep "
        "both forms active, count a single additional ICT1 per 55S."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=k * enzyme * bare * donor,
                     per_cycle=[move(1, donor, spent), move(1, bare, methyl)], publish_extent=True)


marked = cell.stock(matrix, "free_methylated_ict1", U)
engaged = cell.stock(matrix, "methylated_ict1_on_55s", U)
parts: tuple[Component, ...] = (
    RescueFactorMark(enzyme=hemk1, bare=active, methyl=marked, donor=sam, spent=sah),
    NonstopRelease(cleaved=spent_marked, enzyme=marked, stalled=stalled, bound=engaged, trna=free,
                   peptide=peptide, message=message, empty=vacant).named("methylated_ict1_rescue"),
    Access(pool=stalled).named("ict1_nonstop_access"),
    Access(pool=marked).named("marked_ict1_access"),
    degradation(marked, 0.1 / T, source="Assume unchanged free ICT1 lifetime."),
    route, Access(pool=active).named("ict1_access"),
    synthesis(active, 0 * U / T, source="Optional matrix ICT1 pulse."),
    degradation(active, 0.1 / T, source="Assume GTPBP6-like 10 T free lifetime."),
)
# Replace free tRNA with stalled cohort. Vary ICT1 and compare
# RARS2 charging and GTPBP6 splitting. Peptide extent minus departure
# counts cleaved particles still holding tRNA. Marked factor cycles between
# free and engaged until loss, without extra SAM on reuse.
start: dict[Stock, Quantity] = {x: 0 * U for x in (active, stalled, bound, peptide, message, marked, engaged, spent, spent_marked)}
