"""O94810. At matched folded GNB5 vary free RGS11 and compare the
G-alpha-o GTP reset with the GNB5 left for RGS6, RGS7 and RGS9.
RGS11 recruits one G-beta-5 from the shared CCT folding cohort
through its G-gamma-like domain. The dimer is the GAP. Each handoff
returns one CCT, and each reset keeps GDP on GNAO1, releases one
phosphate and retains the dimer. Retinal ON-bipolar context,
conditional on the RGS11 supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gnb5 import folded, cct, phosphate_c
from runs.contributions.l05_rgs6 import RgsSixAssembly
from runs.contributions.l11_gnao1 import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RgsElevenAssembly(RgsSixAssembly):
    source = (
        "PMID 9789084 (Snow 1998, purified proteins) the G-gamma-"
        "like domain of RGS11 binds G-beta-5 and the dimer "
        "accelerates G-alpha-o GTP hydrolysis. PMID 12606627 (GO "
        "IPI) G-beta-5 binding. No rate is taken from them. "
        "Borrowed from l05_rgs6: handoff from the folded GNB5 "
        "cohort at 1/(U T) with 1 T release from CCT, and the "
        "1/(U T) reset coefficient, as an equal-rate comparison "
        "among the R7 family. The membrane anchor RGS9BP holds "
        "this dimer in ON-bipolar dendrites. Its stock in this "
        "cell is ciliary, so anchoring is left out here, which is "
        "an unknown and not a zero. Water buffered."
    )


# Owned here: the RGS11 states. Folded GNB5, CCT, GNAO1 and phosphate
# keep their owners and policies (folded_gnb5_access in l05_rgs6).
regulator, held, dimer = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_rgs11", "rgs11_gnb5_cct", "rgs11_gnb5",
))
parts: tuple[Component, ...] = (
    RgsElevenAssembly(regulator=regulator, held=held, dimer=dimer, folded=folded, cage=cct,
                      loaded=active, resting=resting, pi=phosphate_c).named("l06_rgs11_gnb5_assembly"),
    synthesis(regulator, 0 * U / T, source="Optional RGS11 supply. No Translation makes it yet."),
    degradation(dimer, 0.05 / T, source="Borrow the RGS6 dimer 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
