"""Q9BYB0 SHANK3. The SPN domain sequesters active Rap1 and R-Ras.

PMID 28263956 (Lilja et al. 2017, Nat Cell Biol; structure of the
SHANK3 N-terminal region, cancer cells and neurons): the SPN domain is
a Ras-association domain with high affinity for GTP-bound Ras and Rap
proteins. SHANK1 and SHANK3 inhibit integrin activation by sequestering
active Rap1 and R-Ras through it, limiting the Rap1-RIAM-talin axis,
and SHANK3 silencing raises plasma-membrane Rap1 activity. This paper
is not in the UniProt reference list given with the item. It was read
because it names a partner and a consequence.

Free SHANK3 takes one membrane RAP1B-GTP (l05_rap1b) or one R-Ras-GTP
(l01_rras) into a held state and returns it unchanged. Held RAP1B-GTP
cannot recruit talin, and held R-Ras-GTP cannot dock PI3K. Held GTPases
also sit out GAP and intrinsic reset here, so sequestration delays
hydrolysis as well as signaling. That protection is an assumption.

SHANK3 also takes the receptor-associated GKAP and PSD-95 adapter sets
that l02_shank1 uses (Neuron S0896627300808090, Shank family with GKAP
and PSD-95 in heterologous cells and rat brain), so it competes with
SHANK1 for them. A docked SHANK3 is assumed not to hold a GTPase at the
same time, which makes the postsynaptic scaffold and Rap1 sequestration
draw on one SHANK3 pool. That exclusivity is not shown by either paper.

Off without SHANK3, which starts at zero. Compare talin-engaged beta1
tails, R-Ras PI3K output and SHANK1 docking across SHANK3 at matched
RAP1B. SHANK1 is reported to sequester Rap1 too and is left out here.
Each held or docked state counts once toward SHANK3 and its partner.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_rras import active as rras_on
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l02_shank1 import accessible
from runs.contributions.l05_rap1b import active as rap_on
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpnSequestration(TransContact):
    source = (
        "PMID 28263956, high-affinity SPN binding to GTP-bound Rap1 and "
        "R-Ras. No affinity is in the abstract. Assumed 1:1 with the "
        "1/(U T) capture of the borrowed contact class, the scale RAP1B "
        "uses for talin, and its 2 T residence. Equal handling of the two "
        "GTPases is an assumption."
    )


class AdapterDocking(TransContact):
    source = (
        "Neuron S0896627300808090 for the Shank family with GKAP and "
        "PSD-95. Borrow the 1/(U T) docking and 2 T residence that "
        "l02_shank1 gives SHANK1 on the same adapter sets. Cortactin "
        "trapping of docked SHANK3 is not added."
    )


free, held_rap, held_rras, docked = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_shank3", "shank3_rap1b_gtp", "shank3_rras_gtp", "shank3_docked",
    )
)
parts: tuple[Component, ...] = (
    SpnSequestration(receptor=free, sites=rap_on, occupied=held_rap).named("l06_shank3_rap1b_hold"),
    SpnSequestration(receptor=free, sites=rras_on, occupied=held_rras).named("l06_shank3_rras_hold"),
    AdapterDocking(receptor=free, sites=accessible, occupied=docked).named("l06_shank3_adapter_docking"),
    Access(pool=free).named("l06_available_shank3_access"),
    synthesis(free, 0 * U / T, source="Optional SHANK3 supply, neuronal or other. No Translation makes it yet."),
    degradation(free, 0.05 / T, source="Assumed 20 T free scaffold lifetime. Held and docked forms protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
