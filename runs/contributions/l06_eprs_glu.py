"""Compare glutamate partition into GCL and Glu-tRNA at matched EPRS1
abundance. Changing ligase supply also changes PAT1-fed proline charging.
One glutamate per charged tRNA and one AMP plus PPi per transfer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_pat1 import ProlineCharging, ligase
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlutamylCharging(ProlineCharging):
    source = (
        "Reactome R-HSA-379861 and UniProt P07814 human bifunctional "
        "EPRS1. Assume independent catalytic domains, both active in the "
        "same molecules. Borrow proline site coefficient 1/(U^3 T). "
        "Glutamate access shared through l06_cth. Keep EARS2 separate."
    )


free = cell.stock(cytosol, "free_trna_glu", U)
charged = cell.stock(cytosol, "charged_trna_glu", U)
parts: tuple[Component, ...] = (
    GlutamylCharging(ligase=ligase, free=glutamate, empty=free, charged=charged,
                     atp=atp_c, released=amp, phosphate=ppi),
)
# Unit acceptor pulse matched to proline.
start: dict[Stock, Quantity] = {free: 1 * U, charged: 0 * U}
