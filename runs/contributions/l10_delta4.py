"""MAR02493 downstream of the C22 TECR step. Compare delivery to
ELOVL2 and ER lipin when FADS2 also acts on 22:5 n-3. Direct delta-4
retains C22, unlike elongation and shortening, using only one NADH
and one oxygen for desaturation. The LPA reaction transfers one DHA
and releases one CoA. No mixing with matrix or peroxisomal DHA-CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_gpat3 import OleoylLPAAcylation, lpa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ctdnep1 import pa
from runs.contributions.l10_elovl2 import dpa
from runs.contributions import l10_eicosatriene as er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DirectDHA(er.LinoleoylDesaturation):
    source = (
        "PMC4550368 human cell FADS2 study supports direct delta-4 "
        "activity. Tissue contribution uncertain. Compare rate zero "
        "with borrowed delta-8 coefficient 1/(U³ T) at dilute load, "
        "buffered water and protons, implicit b5 recycling."
    )


class DHAIncorporation(OleoylLPAAcylation):
    source = (
        "PMID 29284664 myoblast differentiation supports preferential "
        "DHA incorporation by LPAAT3. Assume human AGPAT3 at the ER, "
        "accessible 1-oleoyl LPA, and mixed PA product available to "
        "lipin. Borrow GPAT3 low-load coefficient 1/(U² T)."
    )


dha = cell.stock(cytosol, "docosahexaenoyl_coa", U)
active = cell.stock(cytosol, "er_active_agpat3", U)
direct = DirectDHA(sites=er.fads2, substrate=dpa, product=dha, donor=er.nadh,
                   spent=er.nad, oxidant=er.oxygen, rate=0 / (U * U * U * T))
parts: tuple[Component, ...] = (
    direct, Access(pool=dpa).named("n3_dpa_coa_access"),
    # AGPAT3 here and AGPAT4 in l10_agpat4_dha both spend this DHA-CoA.
    Access(pool=dha).named("cytosolic_dha_coa_access"),
    DHAIncorporation(active=active, donor=dha, acceptor=lpa, product=pa, released=er.coa),
    synthesis(active, 0 * U / T, source="Optional differentiated cohort."),
    degradation(active, 0.05 / T, source="Borrow GPAT3 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, dha: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_agpat3 = measured_lifetime("AGPAT3", active)
parts = life_agpat3.renew(parts)
start.update(life_agpat3.start)
