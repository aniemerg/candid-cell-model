"""Q9HCE7, R-HSA-9009401. PMID 12738770 supports mouse direct binding.
PMID 25260729 links SMURF1 to RUNX2 ubiquitination and stability in
human dental pulp cells. Restrict the pulse to cytosolic RUNX2 and
hold upstream transcriptional feedback outside this interval. Compare
WWP1 capture at fixed HIVEP3 with and without active SMURF1.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_klhdc10 import TailCapture
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_wwp1 import HectTransfer, client, tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RunxBinding(TailCapture):
    source = (
        "Use only the one-client docking and product release equation "
        "of l09_klhdc10 for direct RUNX2 recognition. Match encounter "
        "and release to WWP1 at unit HIVEP3. Assume three HECT transfers "
        "per committed RUNX2 to compare the same tagged product."
    )


active = cell.stock(cytosol, "active_smurf1", U)
stages = tuple(cell.stock(cytosol, f"smurf1_runx2_ub_{i}", U) for i in range(4))
loaded = tuple(cell.stock(cytosol, f"ub_smurf1_runx2_ub_{i}", U) for i in range(3))
assembly = RunxBinding(client=client, ligase=active, bound=stages[0], finished=stages[3], product=tagged)
steps = tuple(
    HectTransfer(substrate=stages[i], donor=donor, intermediate=loaded[i],
                 product=stages[i+1]).named(f"smurf1_transfer_{i+1}")
    for i in range(3)
)
parts: tuple[Component, ...] = (
    assembly, *steps, Access(pool=client).named("runx2_access"),
    Access(pool=active).named("smurf1_access"),
    synthesis(active, 0.025 * U / T, source="Borrow WWP1 effective supply."),
    degradation(active, 0.1 / T, source="Borrow WWP1 free lifetime and bound protection."),
)
# Count one SMURF1 and RUNX2 per intermediate. Use only l09_wwp1
# downstream delivery and clearance for both sources of tagged RUNX2.
start: dict[Stock, Quantity] = {active: 0.25 * U, **{s: 0 * U for s in (*stages, *loaded)}}
