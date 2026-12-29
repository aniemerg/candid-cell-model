"""MAR08486. Trace competing fate of ENT1-delivered adenosine.
At fixed adenine compare APRT access with varying ribose-1-phosphate.
One adenine unit and one ribose remain in either direction. ADA1
and ADK see residual cytosolic adenosine. No other PNP supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pnp import GuanosineExchange, active, phosphate_c, ribose
from runs.contributions.l08_ent1 import cyt
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mtap import adenine


class AdenosineExchange(GuanosineExchange):
    source = (
        "PMID 9305964 human native PNP inosine to adenosine kcat/Km "
        "ratio 350000. Scale dilute 1/(U² T) 6-oxo reference by its "
        "reciprocal at equal phosphate. Borrow l01_pnp twofold reverse "
        "bias only as an illustrative equilibrium assumption."
    )


parts: tuple[Component, ...] = (
    AdenosineExchange(enzyme=active, nucleoside=cyt, pi=phosphate_c, base=adenine,
                      ribose=ribose, forward=1 / (350000 * U * U * T),
                      reverse=2 / (350000 * U * U * T)),
    Access(pool=adenine).named("cytosolic_adenine_access"),
)
start: dict[Stock, Quantity] = {}
