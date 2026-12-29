"""Q8NFA0. doi:10.1038/s41467-019-09437-x, human late
endosomal trafficking and RAB7 interaction with RILP. Select
a K191 monoubiquitinated GTP-bound receptor pulse. Approximate
weak RILP association by withholding this cohort until cleavage.
Count nucleotide in both Rab forms. No direct exchange or GTP
hydrolysis assigned to the deubiquitinase.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_mcc import gtp
from runs.contributions.l09_uchl3 import Deconjugation, ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RabRecovery(Deconjugation):
    source = (
        "Use the late-endosome-accessible USP32 fraction. Borrow "
        "UCHL3 mass action 1/(U T) for one isopeptide hydrolysis "
        "with water buffered. Assume no other modification, so the "
        "released Rab rejoins the shared GTP-bound pool directly."
    )


active = cell.stock(cytosol, "endosome_accessible_usp32", U)
tagged = cell.stock(cytosol, "rab7a_gtp_k191ub", U)
parts: tuple[Component, ...] = (
    RabRecovery(enzyme=active, adduct=tagged, peptide=gtp, free=ubiquitin),
    synthesis(active, 0.1 * U / T, source="Assume 1 U idle cohort as for UCHL3."),
    degradation(active, 0.1 / T, source="Borrow 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, tagged: 0 * U}
