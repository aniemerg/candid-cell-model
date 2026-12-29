"""MAR04737. Compare catalase demand and NADH available to LDH
at fixed CRYM input. One C6 backbone through P6C and its open
semialdehyde, one O2 to peroxide and one NAD+ to NADH per passage.
No assumption of entry into the separate matrix aminoadipate pool.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l06_crym import pipecolate
from runs.contributions.l06_pipox import active as pipox, oxygen, peroxide, product as sarcosine
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PipecolatePassage(Component):
    source = (
        "PMID 10772957 human peroxisomal PIPOX. Assume rapid substrate "
        "entry and P6C exit, buffered water and H+, and low pipecolate "
        "occupancy alongside sarcosine. Borrow l06_pipox 1 U midpoints "
        "and 1/T turnover. Treat cytosolic P6C and open semialdehyde as "
        "rapidly interconverting. Borrow l11_aldh7a1 human enzyme scale "
        "PMID 20207735, apparent 169 µM at 100 µM/U and Vmax relative "
        "to nonanal, applied to total accessible substrate. Hepatocyte "
        "protein half-life does not resolve cytosolic isoform or T."
    )
    oxidase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activity = parameter((276.2 / 364.9) / (U * T), nonnegative=True)
    form_p6c = cycle(
        rate=turnover * oxidase * substrate / (1 * U + substrate + competitor) * gas / (1 * U + gas),
        per_cycle=[move(1, substrate, intermediate), move(1, gas, peroxide)], publish_extent=True,
    )
    clear = cycle(
        rate=activity * enzyme * nad * intermediate / (1.69 * U + intermediate),
        per_cycle=[move(1, intermediate, product), move(1, nad, nadh)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_aldh7a1", U)
p6c = cell.stock(cytosol, "p6c_and_aminoadipic_semialdehyde", U)
acid = cell.stock(cytosol, "alpha_aminoadipate", U)
reaction = PipecolatePassage(oxidase=pipox, substrate=pipecolate, competitor=sarcosine,
                             gas=oxygen, peroxide=peroxide, intermediate=p6c,
                             enzyme=active, nad=nad, nadh=nadh, product=acid)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, p6c: 0 * U, acid: 0 * U}
