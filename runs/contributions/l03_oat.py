"""P04181 RHEA:25160. The PLP-loaded matrix enzyme transfers the
terminal amino group of ornithine to 2-oxoglutarate. In a common
matrix volume the two-by-two concentration ratio equals the amount
ratio. PMC5372011 reports apparent K of 50–70 at 25 C and pH 7.1.
Borrow 60 assuming total rapidly equilibrating P5C/GSA approximates
the assay product. Matrix pH, temperature and cyclization can shift it.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_cps1 import ornithine
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l05_aldh4a1 import p5c
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OrnithineTransfer(Component):
    source = (
        "P04181. Dilute reversible approximation. Assume 0.5/T forward "
        "at unit OAT and ketoacid to match ALDH4A1 use. Cap combined "
        "ornithine withdrawal by OTC and OAT at 3/T."
    )
    enzyme: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    rate_constant = parameter(0.5 / (U * U * T), nonnegative=True)
    access = share(orn, capacity=limit * orn, grant=proportional)
    forward = cycle(
        rate=rate_constant * enzyme * orn * keto,
        per_cycle=[spend(1, orn), spend(1, keto), form(1, aldehyde), form(1, glu)],
        publish_extent=True,
    )
    reverse = cycle(
        rate=rate_constant * enzyme * aldehyde * glu / 60,
        per_cycle=[spend(1, aldehyde), spend(1, glu), form(1, orn), form(1, keto)],
        publish_extent=True,
    )


active = cell.stock(matrix, "plp_loaded_oat", U)
reaction = OrnithineTransfer(enzyme=active, orn=ornithine, keto=alpha_ketoglutarate,
                             aldehyde=p5c, glu=glutamate)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume delivery of 1 U steady holoenzyme."),
    degradation(active, 0.1 / T, source="Borrow ALDH4A1 mean lifetime of 10 T."),
)
# At fixed ORC input and carbamoyl phosphate, compare OTC output.
# Net forward extent removes one ornithine and delivers one P5C/GSA.
start: dict[Stock, Quantity] = {active: 1 * U}
