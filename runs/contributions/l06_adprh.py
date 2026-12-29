"""Compare ADPRM-dependent AMP recovery with varying active ARH1
and equal input of arginine-linked mono-ADP-ribose. Count one adenylate
on each marked protein, then in free ADP-ribose, then downstream AMP.
Do not infer ligase activity from an unmodified TRIM72 chain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_adprm import adpr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArginineReset(Component):
    source = (
        "P54922 RHEA:14885 PMID 30472116. PMID 30429362 supports "
        "TRIM72 as an ARH1 substrate in mouse heart. Assume compatible "
        "human soluble cargo with one accessible modified arginine, "
        "separate from active membrane sites. Buffer Mg and water. "
        "Illustrative 1 U midpoint with 1/T maximal turnover."
    )
    enzyme: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    liberated: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    release = cycle(rate=turnover * enzyme * modified / (half + modified),
                    per_cycle=[move(1, modified, plain), form(1, liberated)], publish_extent=True)


active = cell.stock(cytosol, "mg_loaded_adprh", U)
marked = cell.stock(cytosol, "soluble_trim72_arg_adpr", U)
plain = cell.stock(cytosol, "soluble_trim72_recovered", U)
parts: tuple[Component, ...] = (
    ArginineReset(enzyme=active, modified=marked, plain=plain, liberated=adpr),
    synthesis(active, 0 * U / T, source="Optional active cytosolic ARH1 input."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime as for free TRIM72."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, plain: 0 * U}
