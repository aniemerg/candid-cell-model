"""Human-GEM 2.2.0 MAR06847 (CC BY 4.0).
Vary local carnitine at matched succinyl-CoA input. Compare
succinate release by ACOT4 and PAP production by NUDT19.
CROT preserves one C4 diacid in carnitine ester when freeing
CoA, allowing reversal without extracellular exchange.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_acot4 import succinyl
from runs.contributions.l08_crot_c4 import ShortCrot, active, carnitine, coa, peroxisome
from runs.nuclear_inventory import cell


class SuccinylTransfer(ShortCrot):
    source = (
        "MAR06847 Q9UKG9 model assignment. Extrapolate weak C4 "
        "hypothesis from butyryl to succinyl at 0.25/(U² T) both "
        "ways, retaining dilute shared CROT and local turnover."
    )


ester = cell.stock(peroxisome, "succinylcarnitine", U)
parts: tuple[Component, ...] = (
    SuccinylTransfer(enzyme=active, donor=succinyl, free=coa, carrier=carnitine, ester=ester),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
