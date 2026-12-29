"""P16260, reverse RHEA:72839. PMID 40925986 human cultured
cell data support mitochondrial import of free CoASH. Choose
that interval over alternative dephospho-CoA export (PMID
36316571). ADP identity and 1:1 coupling are by analogy to
SLC25A42, unresolved by the cellular abundance measurements.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_slc25a42 import CoAEntry, external_coa, matrix_coa
from runs.contributions.l03_timm9 import TIMCarrierDelivery, slots, timm22
from runs.contributions.l10_exchange import adp_c, adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternativeCoAEntry(CoAEntry):
    source = (
        "Assume rapid outer membrane equilibration, no slippage "
        "and TIMM22 insertion. Choose 1 U for both unmeasured "
        "half responses and borrow 1/T maximum per inserted site."
    )


precursor, held, engaged, active = (
    cell.stock(matrix, name, U) for name in (
        "ims_slc25a16_precursor", "tim_bound_slc25a16", "timm22_slc25a16", "inserted_slc25a16",
    )
)
delivery = TIMCarrierDelivery(free=slots, client=precursor, held=held, gate=timm22,
                              engaged=engaged, inserted=active).named("slc25a16_import")
transport = AlternativeCoAEntry(carrier=active, outside=external_coa, inside=matrix_coa,
                                counter=adp_m, released=adp_c, k_coa=1 * U, k_adp=1 * U)
# PMID 29449567 Data 2 row 6187, human nondividing hepatocytes
# 72.195 and 78.411 h. Map mean to inserted pool at 10 min/T.
loss = 0.693147 / (75.303 * 6 * T)
parts: tuple[Component, ...] = (
    delivery, transport,
    synthesis(precursor, 0 * U / T, source="Optional TOM-presented cohort."),
    degradation(active, loss, source="Hepatocyte protein half-life proxy above."),
)
# At equal SLC25A42 input add precursor and compare BCKDH acyl
# release. Each additional swap trades one matrix ADP for one CoASH.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, held, engaged, active)}
