"""P63252 RHEA:29463. Conditional sarcolemmal Kir2.1 tetramers.
PMID 14724206, Kir2.1 patch currents in HEK293T cells, reports
outward block with 5–10 µM spermine or 10–100 µM spermidine.
Select illustrative scales 10 and 50 µM from those ranges. At an
assumed 1 mM/U cytosolic mapping these become 0.01 and 0.05 U.
They are not measured inhibition constants.

Compare potassium available to Na/K ATPase after the same cytosolic
K pulse with varied ATP13A2 delivery of spermine. Each transfer
relocates one K. Assume rapid nondepleting block and permissive PIP2.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_atp13a2 import spermine, spermidine
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Kir21(Component):
    source = (
        "Assume equal volumes and zero voltage as in Kir2.3. Apply "
        "competitive effective block to the outward component only. "
        "Borrow Kir2.3 reference permeability, omitting detailed "
        "voltage dependence, Mg block and multiple affinity states."
    )
    channels: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    spm: Stock = reads_amount(U)
    spd: Stock = reads_amount(U)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _load = 1 + spm / (0.01 * U) + spd / (0.05 * U)
    _rate = permeability * channels
    entry = flow(source=outside, target=inside, rate=_rate * downhill.of(outside, inside),
                 publish_total=True)
    exit_k = flow(source=inside, target=outside, rate=_rate * downhill.of(inside, outside) / _load,
                  publish_total=True)


active = cell.stock(cytosol, "sarcolemmal_kir21", U)
route = Kir21(channels=active, inside=potassium_in, outside=potassium_out,
              spm=spermine, spd=spermidine)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional surface tetramer pulse."),
    degradation(active, 0.1 / T, source="Borrow Kir7.1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
