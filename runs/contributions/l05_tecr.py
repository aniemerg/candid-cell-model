"""Two ER reductions share the TECR enzyme and cytosolic NADPH.

Q9NZ01 row 724484 IDA and GO:0005789. PMID 25049234 (HeLa and yeast
studies) supports reduction of trans-2-hexadecenoyl-CoA to palmitoyl-CoA
during sphingosine turnover. Human-GEM MAR02194 supplies the C18 elongation
reaction. Model only TECR, omitting TECRL. The HACD2 product represents C18 and the added C16 pulse is supplied
on the cytosolic face. No untracked transfer from peroxisomal oxidation.

At equal C18 input compare a C16 substrate pulse to a separate NADPH
demand such as l05_spr reduction. Assume low occupancy as in l02_hacd1, so competition acts through
finite NADPH. The shared carnitine route can consume palmitoyl-CoA.
Each extent spends one NADPH. Buffer protons and retain both CoA moieties
on their respective products.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l02_hacd1 import tecr as active
from runs.contributions.l06_scd5 import stearoyl
from runs.contributions.l12_hsd17b12 import enoyl as c18
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EnoylReduction(Component):
    source = (
        "Q9NZ01 RHEA:14473. Borrow the l02_hacd1 low occupancy rate "
        "for both chain lengths, 1/T demand at unit enzyme and NADPH. "
        "No additional enzyme synthesis or degradation."
    )
    enzyme: Stock = reads_amount(U)
    c16: Stock = reads_amount(U)
    c18: Stock = reads_amount(U)
    palmitoyl: Stock = reads_amount(U)
    stearoyl: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    common = activity * enzyme * reduced
    salvage = cycle(
        rate=common * c16,
        per_cycle=[move(1, c16, palmitoyl), move(1, reduced, oxidized)],
        publish_extent=True,
    )
    elongate = cycle(
        rate=common * c18,
        per_cycle=[move(1, c18, stearoyl), move(1, reduced, oxidized)],
        publish_extent=True,
    )


c16 = cell.stock(cytosol, "trans_2_hexadecenoyl_coa", U)
tecr = EnoylReduction(
    enzyme=active, c16=c16, c18=c18, palmitoyl=acyl_c, stearoyl=stearoyl,
    reduced=nadph, oxidized=nadp,
)
parts: tuple[Component, ...] = (tecr,)
start: dict[Stock, Quantity] = {c16: 0 * U}
