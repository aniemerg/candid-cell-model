"""Q9UBX3 RHEA:71607 PMID 29211846. Choose malate and
divalent phosphate for electroneutral 1:1 countertransport
across the inner membrane, with buffered protonation equilibria.
Other dicarboxylates and sulfur substrates excluded.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_slc25a1 import malate_c, malate_m
from runs.contributions.l03_slc25a11 import DicarboxylateExchange
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MalatePhosphateExchange(DicarboxylateExchange):
    source = (
        "Assume fast outer membrane equilibration. Borrow SLC25A11 "
        "symmetric competition, unit midpoint amounts and one swap/T "
        "at saturation. Ignore membrane potential for matched charge."
    )


active = cell.stock(matrix, "inserted_slc25a10", U)
route = MalatePhosphateExchange(carrier=active, mal_c=malate_c, mal_m=malate_m,
                                counter_c=phosphate_c, counter_m=phosphate)
# PMID 29449567 Data 2 row 6185, human nondividing hepatocyte
# half-life mean of 214.992 and 229.711 h. Assume inserted carrier
# follows total protein at a local scale of 10 min/T.
loss = 0.693147 / (222.3515 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional inserted carrier pulse."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# Vary active carrier with cytosolic malate and matrix Pi. Each
# net import gives MDH2 one malate and costs ATP synthase one Pi.
start: dict[Stock, Quantity] = {active: 0 * U}
