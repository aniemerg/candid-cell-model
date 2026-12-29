"""Partial support for return of a transmembrane retrieval cohort.

Q96K49 row 617890 (IGI). PMID 26157166 reports partial rescue of
retrograde traffic by TMEM87B overexpression in VPS54-deficient cells.
Use residual GARP-independent access as a hypothesis. The CIMPR-related
AP5 cohort is motivated by PMC5806898. Neither direct cargo binding nor
a physical TMEM87B-AP5 interaction is established by these experiments.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_ap5 import mobile
from runs.contributions.l11_arl5b import membrane
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetrievalAccess(Component):
    source = (
        "Use membrane GARP not occupied by lipid bridges. Model effective "
        "tether availability before shared SNARE pairing. At reference "
        "0.25 U ready sets, pairing requests 0.5/T. Assume basal 20% "
        "capacity plus at most another 40% from TMEM87B. With 0.5 U "
        "GARP the original 0.5/T is available even without this support."
    )
    scaffold: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    carriers: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    recruitment = parameter(0.8 / (U * T), nonnegative=True)
    assistance = parameter(0.2 / T, nonnegative=True)
    hazard = basal + recruitment * garp + assistance * scaffold / (scaffold + 1 * U)
    access = share(carriers, capacity=hazard * carriers, grant=proportional)


scaffold = cell.stock(cytosol, "golgi_tmem87b", U)
tether = RetrievalAccess(scaffold=scaffold, garp=membrane, carriers=mobile)
supply = synthesis(scaffold, 0.1 * U / T, source="Assume steady Golgi delivery at 1 U.")
loss = degradation(scaffold, 0.1 / T, source="Borrow 10 T residence from NAGPA.")
parts: tuple[Component, ...] = (tether, supply, loss)
# Compare TMEM87B supply with depleted soluble GARP and a fixed AP5
# tracer. Delayed carriers remain mobile. Arrival feeds NAGPA sorting.
start: dict[Stock, Quantity] = {scaffold: 1 * U}
