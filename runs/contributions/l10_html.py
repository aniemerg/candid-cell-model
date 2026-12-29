"""MAR06980. At fixed methylated lysine input follow TMLHE product
to the cytosolic ALDH9A1 and BBOX1 route. One C9 hydroxytrimethyllysine
gives C7 trimethylaminobutyraldehyde plus C2 glycine. Count preloaded
gamma-butyrobetaine separately from newly delivered precursor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l03_tmlhe import precursor
from runs.contributions.l05_shmt1 import shmt1, glycine
from runs.contributions.l10_aldh9a1 import tmabal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxylysineCleavage(Component):
    source = (
        "doi:10.1038/s41467-024-47466-3 Fig 5. Human SHMT1 on "
        "(2S,3S)-HTML, Km 3.79 mM, kcat 0.122/s, no THF requirement. "
        "Assume 1 mM/U and weak side activity 0.1/T for PLP-loaded "
        "enzyme in low serine occupancy limit. No s-to-T mapping. "
        "Assume net matrix exit with 1 T mean residence under "
        "cytosolic clearance, without assigning a carrier."
    )
    matrix_pool: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    turnover = parameter(0.1 / T, nonnegative=True)
    km = parameter(3.79 * U, within=(0.001, 1000))
    export = flow(source=matrix_pool, target=substrate, rate=delivery * matrix_pool, publish_total=True)
    cleave = cycle(rate=turnover * enzyme * substrate / (km + substrate),
                   per_cycle=[move(1, substrate, aldehyde), form(1, amino)], publish_extent=True)


html = cell.stock(cytosol, "hydroxytrimethyllysine_2s3s", U)
parts: tuple[Component, ...] = (
    HydroxylysineCleavage(matrix_pool=precursor, substrate=html, enzyme=shmt1,
                          aldehyde=tmabal, amino=glycine),
)
start: dict[Stock, Quantity] = {html: 0 * U}
