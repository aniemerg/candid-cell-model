"""Cyclin B1 presents mitotic CDK1 activity to cytosolic MTHFR.

PMID 24769206 supports T34 phosphorylation by CDK1-cyclin B1
and lower activity of mitotic immunocomplexes. Cyclin is regulatory.
PMID 29891918 ties multisite phosphorylation to increased inhibition
by SAM. Resolve one T34 phosphate per FAD-loaded subunit equivalent
as a marker of this cohort. Do not infer a T34-only effect size.
Keep l01_mthfr's fixed SAM background and assume a 30% rate reduction
under partial inhibition. Ignore dephosphorylation over a short pulse.

Compare active pair absent or 0.5 U with matched MTHFR and NADPH.
Follow methyl-THF available to MTR versus TYMS dTMP. No direct
histone readout. Count both forms against supply minus retirement.
One transfer spends ATP, returning ADP and retaining P on protein
through loss. Each reduction retains one folate and one carbon,
oxidizing one NADPH. Assume rapid proton exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l01_mthfr as fol
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MthfrT34(CadherinTailTransfer):
    source = "PMID 24769206. Assume 1/(U T) transfer with 1 U ATP midpoint."


class MitoticReduction(Component):
    source = "PMID 29891918. Retain 70% of effective basal activity at fixed SAM, illustrative."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    relative = parameter(0.7, within=(0, 1))
    reduce = cycle(rate=relative * fol.partition.reduction * enzyme * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


marked = cell.stock(cytosol, "mthfr_pt34", U)
parts: tuple[Component, ...] = (
    MthfrT34(kinase=pair, before=fol.mthfr, after=marked, atp=atp_c, adp=adp_c),
    RemodelerAccess(pool=fol.mthfr).named("mthfr_unmarked_access"),
    MitoticReduction(enzyme=marked, substrate=fol.methylene, product=fol.methyl,
                     donor=fol.nadph, spent=fol.nadp),
    degradation(marked, 0.05 / T, source="Match the 20 T unmodified MTHFR lifetime."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
