"""Q92930 and PMID 12221131 support Rabin8 exchange on Rab8.
Assign the reaction to Rab8B in a polarized epithelial pulse.
Test the PS-associated RAB3IP cohort before NDR2 relocalization,
assuming proximity to recycling tubules. No basal-body or rod TGN
enzyme is counted again. Preserve precursor routing and retirement
of downstream RAB3IP. Do not infer paralog-specific kinetics.

Supply GDP-bound Rab8B instead of GTP preload. Compare MICAL1
occupancy and cadherin delivery across NDR2 pulses. Each Rab8B
holds one guanine nucleotide including both GTP-bound assemblies.
Only exposed active switch resets. Hydrolysis water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l12_rab8b_graf import rab
from runs.contributions.l12_stk38l import precursor, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TubularExchange(Component):
    source = (
        "Borrow basal RAB8A exchange 1/(U² T) and lump intrinsic "
        "and GAP-mediated hydrolysis at 0.25/T. Return phosphate explicitly."
    )
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    load = cycle(rate=exchange * enzyme * resting * donor, publish_extent=True,
                 per_cycle=[move(1, resting, active), move(1, donor, displaced)])
    reset = cycle(rate=off * active, per_cycle=[move(1, active, resting), form(1, pi)])


resting = cell.stock(cytosol, "tubular_rab8b_gdp", U)
parts: tuple[Component, ...] = (
    Access(pool=rab).named("tubular_rab8b_access"),
    TubularExchange(enzyme=precursor, resting=resting, active=rab, donor=gtp, displaced=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {resting: 0 * U}
