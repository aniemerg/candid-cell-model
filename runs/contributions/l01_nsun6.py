"""A mature cytosolic tRNA pulse competes with RNMT for methyl donors.

At fixed guanylated input compare RNMT extent with and without a pulse
of eligible tRNA-Cys. Count both tRNA states and one SAH for each new
methyl mark. Assume rapid nucleocytosolic SAM exchange as in PRMT5.
Do not infer any effect of the mark on charging or ribosome activity.

Q8TEA1 row 570403 and PMID 26160102 support human NSUN6 modification
of selected mature tRNAs at C72. Restrict input to eligible Cys species
and borrow the CMTR1 illustrative 1/T transfer hazard at 1 U active
enzyme and 4 U donor, with unsaturated binding and buffered protons.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CysMethylation(SmTransfer):
    source = "Q8TEA1. One SAM consumed per mature tRNA converted to m5C72."


active = cell.stock(cytosol, "active_nsun6", U)
bare = cell.stock(cytosol, "trna_cys_c72", U)
marked = cell.stock(cytosol, "trna_cys_m5c72", U)
writer = CysMethylation(enzyme=active, donor=sam, spent=sah, substrate=bare, product=marked)
parts: tuple[Component, ...] = (
    writer,
    synthesis(active, 0.1 * U / T, source="Assume steady unit active NSUN6."),
    degradation(active, 0.1 / T, source="Borrow illustrative 10 T RNMT lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, marked: 0 * U}
