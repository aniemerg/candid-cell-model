"""Compare OSBP transfer and endosomal PI4P at equal OCRL supply
with and without Rab6 capture. Bound holds one GTP-Rab6A and OCRL.
Golgi hydrolysis preserves one lipid and releases one phosphate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_inpp5b_rab8 import RabEightRecruitment, RecruitedFivePhosphatase
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_inpp5b import bis, pip, phosphate_c
from runs.contributions.l11_pip4k2b import ocrl
from runs.contributions.l11_ric1 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiCapture(RabEightRecruitment):
    source = (
        "R-HSA-1675824. PMC1553191 GTP-Rab6A binding and Rab-mediated "
        "OCRL targeting. Assume exchange via rapid cytosolic transit "
        "from the existing endosomal cohort with turnover only there. "
        "Borrow INPP5B 1/(U T) recruitment and 2 T residence. One "
        "Rab6A per OCRL with hydrolysis of Rab GTP only upon release."
    )


class GolgiOcrl(RecruitedFivePhosphatase):
    source = (
        "PMID 7761412. Borrow recruited INPP5B transfer activity "
        "of 1/(U T) for Golgi-bound OCRL without assigning Rab5 "
        "activation measurements to Rab6. Buffer water."
    )


bound = cell.stock(cytosol, "golgi_rab6a_gtp_ocrl", U)
parts: tuple[Component, ...] = (
    GolgiCapture(first=mobile, second=ocrl, pair=bound),
    Access(pool=ocrl).named("exchangeable_ocrl_access"),
    GolgiOcrl(localized=bound, substrate=bis, product=pip, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
