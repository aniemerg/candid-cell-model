"""Optional oocyte context only. Substitute unmarked MEK1 for an
equal amount of the preactivated MEK1 input. Follow ERK2 at fixed
DUSP activity without inferring a developmental outcome.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_mlk1 import MlkOneActivation
from runs.contributions.l12_pak5 import substrate, mek1, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MosActivation(MlkOneActivation):
    source = (
        "P00540 PMID 34779126 human MOS and vertebrate oocyte ERK "
        "readouts. Assume the MEK1 branch, with the same two retained "
        "phosphates per activated MEK1 as l12_pak5. Borrow paired "
        "MAP2K transfer 0.5/(U² T) from l10_mlk1. Buffer Mg and H+. "
        "The shared MEK1 pool drives the l10_dusp7 ERK2 relay."
    )


active = cell.stock(cytosol, "active_oocyte_mos", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U/T, source="Optional appearance of active cytosolic MOS."),
    degradation(active, 0.1/T, source="Borrow illustrative 10 T MLK1 lifetime."),
    MosActivation(kinase=active, substrate=substrate, product=mek1, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {active: 0 * U}
