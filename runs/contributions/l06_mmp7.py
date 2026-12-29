"""R-HSA-1592362. At matched ARFIP2-mediated export and no initial
active MMP7, vary MMP3 and follow cadherin processing. With preexisting
MMP7 compare the two processing routes. Each completed event adds one
active chain and a propeptide equivalent. Held precursor counts once
for MMP3 and once for MMP7 but remains unavailable for autocatalysis.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.contributions.l09_mmp3 import active as three
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arfip2_export import pro7, peptide, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrilysinMaturation(MatrixProcessing):
    source = (
        "PMID 7896811 human matrilysin activation, selecting MMP3 "
        "from the extracellular alternatives. Assume a productive "
        "encounter and lumped processing to the same activated pool. "
        "Match MMP9 final processing with 1 T capture at unit substrate "
        "and 2 T residence, water and metal cofactors buffered."
    )


bound = cell.stock(cytosol, "extracellular_mmp3_pro_mmp7", U)
parts: tuple[Component, ...] = (
    MatrilysinMaturation(enzyme=three, precursor=pro7, held=bound, mature=active,
                         peptide=peptide, turnover=0.5 / T),
    Access(pool=pro7).named("pericellular_pro_mmp7_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
