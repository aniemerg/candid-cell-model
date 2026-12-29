"""PMID 29769720. Human binding and developmental model work
support RSPO2 antagonism of RNF43 without obligatory LGRs.
Select membrane-accessible ligand and reversible surface inhibition.
Assume occupied RNF43 cannot tag WNT3A-FZD-LRP6 or bind other
R-spondins until release. No extra WNT recruitment multiplier.

Compare l09_rnf43 marked and internalized receptor at fixed WNT3A
and absent LGR6. With LGR6 present the same ligand also recruits
ZNRF3. Include held once in ligand and ligase budgets. Use existing
RNF43 and extracellular RSPO2 allocations and free RNF43 loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l03_lgr6 import ligand
from runs.contributions.l09_rnf43 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DirectRspoAntagonism(ProteoglycanRetention):
    source = "Assume 1/(U T) capture and 2 T residence matching RSPO2 on ALK3."


held = cell.stock(cytosol, "surface_rnf43_rspo2", U)
parts: tuple[Component, ...] = (
    DirectRspoAntagonism(core=active, partner=ligand, bound=held, off=0.5 / T),
)
start: dict[Stock, Quantity] = {held: 0 * U}
