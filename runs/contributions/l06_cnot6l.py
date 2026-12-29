"""R-HSA-8948651 and PMID 22000013. Optional CNOT6L RNA pulse.

Select the shared miR-106a/b family cohort from l06_vapa. Assume one
effective occupied site per transcript and no slicing. Count held RNA
once in each of CNOT6L, guide, AGO2 and TNRC6C totals. Compare PTEN
and VAPA occupancy at matched guide supply as free CNOT6L changes.
No inference of physiologically sufficient target abundance. Track
free message attrition as in Translation. Assume temporary protection
during this brief occupancy comparison.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_vapa as competition, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CnotCapture(competition.PseudogeneCapture):
    source = (
        "Borrow PTEN-family 1/(U T) binding and 1/T release. No "
        "relative affinity or multiple occupancy inferred."
    )


message = cell.stock(cytosol, "cnot6l_mrna", U)
inactive = cell.stock(cytosol, "inactive_cnot6l_mrna", U)
held = cell.stock(cytosol, "cnot6l_ago2_mir106_tnrc6c", U)
parts: tuple[Component, ...] = (
    CnotCapture(loaded=competition.ready, target=message, held=held).named("cnot6l_mir106"),
    Access(pool=message).named("cnot6l_message_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("cnot6l_decay"),
)
start: dict[Stock, Quantity] = {message: 0 * U, inactive: 0 * U, held: 0 * U}

# R-HSA-8948583, PMID 22000013. Reuse the VAPA miR-17 cohort.
# One effective footprint excludes simultaneous occupation. Follow
# relief of the other CNOT6L binding demands as this guide increases.
held17 = cell.stock(cytosol, "cnot6l_ago2_mir17_tnrc6c", U)
start[held17] = 0 * U
parts += (CnotCapture(loaded=competition.ready17, target=message, held=held17).named("cnot6l_mir17"),)

# R-HSA-8948602, PMID 22000013. Reuse the VAPA miR-19a cohort.
# One effective footprint excludes simultaneous occupation. Follow
# relief of the other CNOT6L binding demands as this guide increases.
held19a = cell.stock(cytosol, "cnot6l_ago2_mir19a_tnrc6c", U)
start[held19a] = 0 * U
parts += (CnotCapture(loaded=competition.ready19, target=message, held=held19a).named("cnot6l_mir19a"),)

# R-HSA-8948612, PMID 22000013. Reuse the VAPA miR-19b cohort.
# One effective footprint excludes simultaneous occupation. Follow
# relief of the other CNOT6L binding demands as this guide increases.
held19b = cell.stock(cytosol, "cnot6l_ago2_mir19b_tnrc6c", U)
start[held19b] = 0 * U
parts += (CnotCapture(loaded=competition.ready19b, target=message, held=held19b).named("cnot6l_mir19b"),)

# R-HSA-8948623, PMID 22000013. Reuse the VAPA miR-20 cohort.
# One effective footprint excludes simultaneous occupation. Follow
# relief of the other CNOT6L binding demands as this guide increases.
held20 = cell.stock(cytosol, "cnot6l_ago2_mir20_tnrc6c", U)
start[held20] = 0 * U
parts += (CnotCapture(loaded=competition.ready20, target=message, held=held20).named("cnot6l_mir20"),)
