"""Use the extracellular stock convention of l01_pcolce2.

R03 P13497 row 169864 GO:0004222 and UniProt P13497 identify
BMP1 as a metalloprotease. doi:10.1359/jbmr.2000.15.6.1189 discusses
pro-LOX processing alongside procollagen cleavage in cell clones.
Reuse free BMP1 for both routes. Ignore additional tolloid proteases.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import bmp1, collagen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MatrixProcessing(Component):
    source = (
        "P13497 and LOX EC 1.4.3.13. Assume removal of the propeptide "
        "activates a copper-loaded enzyme. Represent one exposed lysine "
        "per C-cleaved collagen equivalent. Implicit N processing, fibril "
        "accessibility, oxygen and water. Stop at aldehyde formation, "
        "before covalent crosslinking. Borrow 1/(U T) basal BMP1 scale."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    catalysis = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=cleavage * protease * precursor,
                     per_cycle=[spend(1, precursor), form(1, peptide), form(1, oxidase)])
    oxidize = cycle(rate=catalysis * oxidase * substrate,
                    per_cycle=[spend(1, substrate), form(1, aldehyde), form(1, peroxide),
                               form(1, ammonia)], publish_extent=True)


precursor = cell.stock(cytosol, "extracellular_prolox", U)
peptide = cell.stock(cytosol, "extracellular_lox_propeptide", U)
oxidase = cell.stock(cytosol, "extracellular_active_lox", U)
aldehyde = cell.stock(cytosol, "collagen_i_allysine", U)
peroxide = cell.stock(cytosol, "lox_extracellular_peroxide", U)
ammonia = cell.stock(cytosol, "lox_extracellular_ammonia", U)
route = MatrixProcessing(protease=bmp1, precursor=precursor, peptide=peptide,
                         oxidase=oxidase, substrate=collagen, aldehyde=aldehyde,
                         peroxide=peroxide, ammonia=ammonia)
parts: tuple[Component, ...] = (
    route,
    synthesis(precursor, 0 * U / T, source="Finite secreted precursor pulse only."),
    degradation(oxidase, 0.05 / T, source="Borrow 20 T extracellular BMP1 lifetime."),
)
# Supply pro-LOX alongside the optional procollagen I pulse. Unoxidized
# plus aldehyde-bearing collagen counts C-cleaved chains throughout.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (precursor, peptide, oxidase, aldehyde, peroxide, ammonia)
}
