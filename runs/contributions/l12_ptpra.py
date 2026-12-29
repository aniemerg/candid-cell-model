"""P18433 RHEA:10684. PMID 9535845 supports PTPalpha-mediated
relief of Fyn tail inhibition. In the neuronal l01_dab1 pulse designate
Fyn as the local Src family kinase and assume surface colocalization.
Keep the nephrin junction cohort separate. No direct DAB1 hydrolysis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dab1 import kinase
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FynActivation(Component):
    source = (
        "Assume one inhibitory phosphate per otherwise competent kinase "
        "and rapid access to DAB1 after removal. Match the DAB1 unit "
        "phosphorylation hazard at unit PTPRA. Buffer water, leaving "
        "rephosphorylation outside this finite pulse."
    )
    enzyme: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=activity * enzyme * inhibited,
                    per_cycle=[move(1, inhibited, active), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_surface_ptpra", U)
inhibited = cell.stock(cytosol, "reelin_fyn_inhibitory_py", U)
reaction = FynActivation(enzyme=enzyme, inhibited=inhibited, active=kinase, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0.05 * U / T, source="Assume effective surface delivery maintains one U."),
    degradation(enzyme, 0.05 / T, source="Borrow local SFK 20 T lifetime."),
)
# Replace an equal initial portion of the active SFK cohort by inhibited.
# l01_dab1 owns kinase supply and loss. Each activation releases one Pi.
start: dict[Stock, Quantity] = {enzyme: 1 * U, inhibited: 0 * U}
