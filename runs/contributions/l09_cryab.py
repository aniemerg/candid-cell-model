"""P02511. PMID 12468532 phosphomimetic interaction assays suggest
enhanced FBXO4 binding with S19/S45 modification. Select only the
high-affinity cohort. Borrow ERK-dependent S45 assignment from
PMID 10860771 and use existing cytosolic ERK2. S19 is preloaded.
No inference that these marks are universally required. Compare
exported pT286 cyclin D1 at equal SCF and FBXO4. CRYAB docks on
the Ser12-marked FBXO4 dimer made in l09_fbxo4_s12.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l06_rsk_riok2 import erk, atp_c, adp_c
from runs.contributions.l09_fbxo4 import receptor
from runs.contributions.l09_fbxo4_s12 import paired as fbxo4
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Licensing(MitfKinase):
    source = (
        "One S45 phosphate from ATP. Borrow RSK pathway effective "
        "1/(U² T) dilute transfer. Both marks remain attached through "
        "ligase assembly and eventual retirement."
    )


class CoRecognition(InhibitorBinding):
    source = (
        "Assume one accessible CRYAB chain per FBXO4 recognition "
        "unit. Oligomer contacts unresolved. Match SCF association "
        "1/(U T) and release 0.5/T. Protect assembled receptor."
    )


primed, dual = (cell.stock(cytosol, name, U) for name in ("cryab_p19", "cryab_p19_p45"))
parts: tuple[Component, ...] = (
    Licensing(enzyme=erk, before=primed, after=dual, atp=atp_c, adp=adp_c).named("cryab_s45"),
    CoRecognition(inhibitor=dual, partner=fbxo4, bound=receptor).named("cryab_fbxo4"),
    Access(pool=receptor).named("cryab_fbxo4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (primed, dual)}
