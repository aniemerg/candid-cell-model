"""MAR03747. Compare cytosolic BCAT1 against intact valine
import via SLC25A44 at equal valine input. Either route can feed the
same matrix BCKDH, but cytosolic transamination returns glutamate
outside the matrix. Count one C5 skeleton until decarboxylation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_bckdha import kiv
from runs.contributions.l05_dus2 import valine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_bcat1 import LeucineTransamination, active, keto, glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ValineTransamination(LeucineTransamination):
    source = (
        "P54687 RHEA:24814. Use valine and ketoisovalerate in "
        "leucine and KIC ports. Borrow symmetric 0.5/(U² T) from "
        "l10_bcat1 assuming both amino acids below saturation."
    )


class KetoisovalerateEntry(Component):
    source = (
        "PMID 3346211 intact rat heart mitochondrial KIV metabolism "
        "motivates finite access. Assume net inward transfer during "
        "matrix oxidation with 1 T mean transit. No carrier assigned."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    uptake = flow(source=outside, target=inside, rate=transit * outside, publish_total=True)


cytosolic = cell.stock(cytosol, "ketoisovalerate", U)
parts: tuple[Component, ...] = (
    ValineTransamination(active=active, leu=valine, oxoglutarate=keto, kic=cytosolic, glu=glutamate),
    KetoisovalerateEntry(outside=cytosolic, inside=kiv),
    Access(pool=cytosolic).named("cytosolic_kiv_access"),
)
start: dict[Stock, Quantity] = {cytosolic: 0 * U}
