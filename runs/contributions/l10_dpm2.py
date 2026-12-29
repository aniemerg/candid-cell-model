"""O94777. Compare a DPM2 pulse before versus after DPM1 arrival.
Count one DPM2 and one DPM3 per pair and per resulting mature trimer.
Use only free subunits outside the preassembled GPI-GnT cohort.
Follow GDP-mannose competition with GMDS and Dol-P-Man for PIG-M.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dpm3 import one, two, three, dpm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembranePair(Component):
    source = (
        "PMID 10835346 human DPM complex reconstitution supports "
        "DPM2 stabilization of DPM3 and distinct DPM1 and DPM2 "
        "interfaces on DPM3. Assume DPM2 can bind first, protecting "
        "free DPM3 from orphan loss until release at 0.5/T. Borrow "
        "l11_dpm3 encounter scale 1/(U T). Only DPM1-containing "
        "complexes catalyze transfer, using existing partial and full "
        "rates. Assume no DPM2 displacement from a mature trimer."
    )
    regulator: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * regulator * anchor,
                 per_cycle=[move(1, anchor, pair), spend(1, regulator)])
    unbind = cycle(rate=release * pair,
                   per_cycle=[move(1, pair, anchor), form(1, regulator)])
    complete = cycle(rate=binding * pair * catalytic,
                     per_cycle=[move(1, pair, mature), spend(1, catalytic)], publish_extent=True)


pair = cell.stock(cytosol, "er_dpm2_dpm3", U)
parts: tuple[Component, ...] = (
    MembranePair(regulator=two, anchor=three, pair=pair, catalytic=one, mature=dpm),
    Access(pool=two).named("er_dpm2_access"),
    Access(pool=pair).named("er_dpm2_dpm3_access"),
    synthesis(two, 0 * U / T, source="Optional supplemental regulatory subunit only."),
    degradation(two, 0.2 / T, source="Match free DPM3 assumed lifetime of 5 T."),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
