"""Supply a preformed C16 diacid cohort after omega oxidation.
Compare competing FATP2a activation with varying PPi clearance.
Each monoester holds one CoA, with one AMP and one PPi formed.
Leave the thioester available for transport without assuming direct
passage across the peroxisomal membrane.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DicarboxylateActivation(Component):
    source = (
        "Human-GEM 2.2.0 MAR05334. PMID 4062873 rat microsomal C5-C16 "
        "activation, AMP and PPi feedback. Peak C12 activity 2 umol/min "
        "per g liver cannot calibrate human C16 turnover. Treat ACSL5 "
        "as a candidate only, with unresolved active identity. Interpret "
        "ER as cytosolic face as for FATP2a. Borrow its dilute scale "
        "and assume independent feedback at half activity for each "
        "unit product alone. Buffered Mg. Ignore second activation."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    coenzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(0.25 / (U * U * U * T), nonnegative=True)
    _feedback = (1 * U / (1 * U + amp)) * (1 * U / (1 * U + ppi))
    ligate = cycle(rate=turnover * enzyme * acid * coenzyme * atp * _feedback,
                   per_cycle=[spend(1, acid), move(1, coenzyme, ester), move(1, atp, amp), form(1, ppi)],
                   publish_extent=True)


active = cell.stock(cytosol, "microsomal_dicarboxylyl_coa_synthetase", U)
acid = cell.stock(cytosol, "er_face_hexadecanedioate", U)
ester = cell.stock(cytosol, "er_face_hexadecanedioyl_coa", U)
parts: tuple[Component, ...] = (
    DicarboxylateActivation(enzyme=active, acid=acid, coenzyme=coa, ester=ester,
                           atp=atp_c, amp=amp, ppi=ppi),
    synthesis(active, 0 * U / T, source="Optional microsomal activity pulse."),
    degradation(active, 0.05 / T, source=(
        "Borrow FATP2a 20 T lifetime. PMID 29449567 hepatocyte ACSL5 "
        "74.144 and 78.578 h cannot resolve this activity or T."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, acid, ester)}
