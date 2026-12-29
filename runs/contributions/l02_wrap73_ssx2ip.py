"""UPB-Q9P2S5-Q9Y2D8. WRAP73 (Wdr8) at the mother centriole recruits
SSX2IP, which then holds a spindle microtubule end.

PMID 26545777 (Hori et al. 2015, Biochem Biophys Res Commun; human
cells, mass spectrometry, super-resolution imaging and knockdown):
Wdr8 localizes constitutively to the centrosome, enriched at the
proximal end of the mother centriole; hMsd1/SSX2IP, a conserved
spindle anchoring protein, is a Wdr8 interactor and the two form a
complex and partially colocalize; knocking down either gives the same
mitotic defect, short and misoriented spindle microtubules; and Wdr8
depletion reduces recruitment of SSX2IP to the mitotic centrosome,
while the converse is not true.

Coded here: one centriolar WRAP73 takes one competent SSX2IP from the
pool l12_ssx2ip supplies for its satellite and CEP290 route, and the
pair then captures one terminal microtubule equivalent, the anchoring
step the ninein routes of l12_ccdc120 and l12_pcnt_nin use. So WRAP73
supply moves SSX2IP from the satellite route to a centrosomal
anchoring one and adds a competitor for microtubule ends, and the
asymmetry of the knockdowns is kept: WRAP73 is not recruited by
SSX2IP here. The SSX2IP pool and the microtubule pool each had
several spenders and no allocation policy; one is added for each with
its owner.

Assumed: one SSX2IP per WRAP73, 1/(U T) encounter and 2 T residence
as for the other centriolar contacts, and the ninein end capture of
1/(U T) with 4 T retention. Nothing was measured. Spindle length and
orientation are the published readout and are not stocks, so the
phenotype is not claimed; only the anchored count changes. WRAP73 is
absent by default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ssx2ip import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProximalRecruitment(SkaPairing):
    source = (
        "PMID 26545777 complex formation and Wdr8-dependent SSX2IP "
        "recruitment. Assume one SSX2IP per centriolar WRAP73, 1/(U T) "
        "encounter and 2 T residence, the l01_ska2 values used for "
        "other proximal contacts. No affinity reported."
    )


class SpindleAnchor(BAF45Binding):
    source = (
        "PMID 26545777 names SSX2IP a spindle anchoring protein. Borrow "
        "the ninein end capture of l12_ccdc120 and l12_pcnt_nin: "
        "1/(U T) and 4 T retention, one terminal microtubule "
        "equivalent per site. No anchoring force or length inferred."
    )


wrap73, pair, anchored = states = tuple(cell.stock(cytosol, name, U) for name in (
    "centriolar_wrap73", "wrap73_ssx2ip", "wrap73_ssx2ip_end",
))
parts: tuple[Component, ...] = (
    Access(pool=wrap73).named("l02_wrap73_access"),
    Access(pool=pair).named("l02_wrap73_ssx2ip_access"),
    ProximalRecruitment(first=wrap73, second=available, pair=pair).named("l02_wrap73_ssx2ip_pairing"),
    SpindleAnchor(scaffold=pair, partner=polymer, assembled=anchored,
                  release=0.25 / T).named("l02_wrap73_ssx2ip_anchor"),
    synthesis(wrap73, 0 * U / T, source="Conditional centriolar WRAP73 supply. Assumed."),
    degradation(wrap73, 0.05 / T, source="Assume a 20 T lifetime, as for other centriolar factors."),
)
# Pair counts one WRAP73 and one SSX2IP; anchored also one terminal
# microtubule equivalent. Vary WRAP73 and compare anchored ends with
# the satellite CEP290 route at matched SSX2IP.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
