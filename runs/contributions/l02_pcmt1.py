"""Repair a supplied cytosolic L-isoAsp cohort, counting damaged sites.

P22061 205050-3 (IEA) and 205078-9 (TAS), 205081 (cytosol IDA).
Assume rapid nucleocytosolic donor exchange as in l04_prmt5. Each
attempt consumes one SAM even when hydrolysis restores the lesion.
Ignore racemization and other degradation. No added lesions by default.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RepairTransfer(SmTransfer):
    source = (
        "P22061 GO:0004719. Borrow 0.25/(U² T) from l04_prmt5 as an "
        "illustrative scale yielding 1/T at 4 U SAM and 1 U enzyme."
    )


class RepairOutcome(Component):
    source = (
        "doi:10.1038/srep06674 Fig. 1a discussion gives 15–30% normal "
        "Asp versus 70–85% isoAsp after spontaneous hydrolysis. Borrow "
        "20:80 for an unspecified protein cohort. Pool ester decay and "
        "succinimide hydrolysis at an assumed combined 1/T. Methanol implicit."
    )
    intermediate: Stock = reads_amount(U)
    normal: Stock = reads_amount(U)
    lesion: Stock = reads_amount(U)
    correct = parameter(0.2 / T, nonnegative=True)
    recur = parameter(0.8 / T, nonnegative=True)
    repair = flow(source=intermediate, target=normal, rate=correct * intermediate)
    retry = flow(source=intermediate, target=lesion, rate=recur * intermediate, publish_total=True)


enzyme = cell.stock(cytosol, "active_pcmt1", U)
lesion = cell.stock(cytosol, "protein_isoasp", U)
intermediate = cell.stock(cytosol, "isoasp_repair_intermediate", U)
normal = cell.stock(cytosol, "repaired_aspartate", U)
attempt = RepairTransfer(enzyme=enzyme, donor=sam, spent=sah, substrate=lesion, product=intermediate)
outcome = RepairOutcome(intermediate=intermediate, normal=normal, lesion=lesion)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume balanced cytosolic supply at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Assumed 10 T mean lifetime.")
parts: tuple[Component, ...] = (attempt, outcome, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, lesion: 0 * U, intermediate: 0 * U, normal: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_pcmt1 = measured_lifetime("PCMT1", enzyme)
parts = life_pcmt1.renew(parts)
start.update(life_pcmt1.start)
