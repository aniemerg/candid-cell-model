"""O95528. Reconstituted GLUT10 and human fibroblast endomembranes
support dehydroascorbate transport (PMID 27153185). Model an ER-localized
cohort using the cytosol-indexed ER convention from l10_adpgk.
The 0.28 mM result for 2-deoxyglucose (PMID 11592815) supplies no
DHA affinity or direct measurement of native glucose transport here.

A cytosolic DHA pulse can enter the ER or consume GSH through
CLIC1 and GSTO2. Count both oxidized pools plus reduced ascorbate
in the vitamin balance. No luminal reduction or matrix transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_clic1 import dha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndomembraneDha(Component):
    source = (
        "Assume reversible facilitation at equal effective volumes. "
        "Choose 1 U half saturation and 1/T limiting turnover to match "
        "the GSTO2 unit-input flux of 0.5 U/T with initially empty ER."
    )
    carrier: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = turnover * carrier / (half + bulk + lumen)
    enter = flow(source=bulk, target=lumen, rate=_rate * bulk, publish_total=True)
    exit_er = flow(source=lumen, target=bulk, rate=_rate * lumen, publish_total=True)


carrier = cell.stock(cytosol, "er_glut10", U)
lumen = cell.stock(cytosol, "er_dehydroascorbate", U)
route = EndomembraneDha(carrier=carrier, bulk=dha, lumen=lumen)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Pulse the ER-localized carrier fraction only."),
    degradation(carrier, 0.1 / T, source="Borrow AXER illustrative 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, lumen: 0 * U}
