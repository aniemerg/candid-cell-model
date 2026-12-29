"""R-HSA-1604722. Select tissue kallikrein from the alternative
proteases. Compare MMP9 delivery to collagen turnover with and
without KLK1 in an extracellular matrix pulse. Distinguish full
prodomain equivalents from fragments released by staged cleavage.
No endostatin or TIMP input in this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_mmp9 import active
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KallikreinProcessing(MatrixProcessing):
    source = (
        "PMIDs 2557753 and 8253870. Transfer tissue kallikrein "
        "activation of endothelial gelatinase B from porcine evidence. "
        "Assume one productive complex per full precursor with net "
        "release into mature MMP9. Exact products unresolved, no "
        "specific intermediate assigned. Match 1 T unit capture and "
        "2 T lumped maturation used for the MMP route. Buffer water."
    )


klk1, precursor, held, pieces = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracellular_active_klk1", "extracellular_pro_mmp9", "klk1_pro_mmp9", "klk1_mmp9_prodomain_set",
))
parts: tuple[Component, ...] = (
    KallikreinProcessing(enzyme=klk1, precursor=precursor, held=held, mature=active,
                          peptide=pieces, turnover=0.5 / T),
    Access(pool=klk1).named("extracellular_klk1_access"),
    synthesis(klk1, 0 * U / T, source="Optional processed extracellular KLK1 input."),
    degradation(klk1, 0.05 / T, source="Illustrative 20 T free protease residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
