"""Q7Z5B4 RIC3. Which client waits on RIC3, and what does release do?

UniProt function and PMIDs 12821669, 15504725 and 16120769
(heterologous mammalian cells and oocytes): RIC3 promotes subunit
assembly and functional surface expression of alpha7 nicotinic
receptors. GO:2000010 IDA, PMID 32204458, supports raised surface
localization. None gives a rate or a stoichiometry.

Client: the folded CHRNA7 chain that NACHO releases in l02_tmem35a.
One ER RIC3 holds one folded chain and presents it to a second
chain. That makes the same pair unit the unaided route makes, and
RIC3 is released for another round. Released pairs feed the
existing pentamer assembly, COPII export and surface channel. So
more RIC3 raises pairing at low chain levels, while a large excess
keeps chains in single holds, away from each other and from the
final chain that completes a pentamer. That gives the model an
optimum in RIC3 without adding an inhibitory rule.

RIC3 supply is conditional at zero, for a neuronal or
heterologous setting. Count CHRNA7 as before plus one chain in each
RIC3 hold, and RIC3 across free and holding forms. 5-HT3A, another
reported client, is not connected here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_tmem35a import folded, pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ric3Pairing(Component):
    source = (
        "Assumed rates. Unit capture and 2 T unproductive residence "
        "as for other ER holds. Assisted pairing at 2/(U T) against "
        "the unaided 0.5/(U T) of l02_tmem35a, an illustrative "
        "fourfold gain standing for 'promotes assembly'. RIC3 is "
        "returned at pairing. Order of binding is not established."
    )
    chaperone: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * chaperone * chain,
                 per_cycle=[move(1, chain, held), spend(1, chaperone)])
    drop = cycle(rate=off * held,
                 per_cycle=[move(1, held, chain), form(1, chaperone)])
    join = cycle(rate=pairing * held * chain,
                 per_cycle=[spend(1, held), spend(1, chain), form(1, pair), form(1, chaperone)],
                 publish_extent=True)


ric3, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_available_ric3", "chrna7_ric3_bound",
))
parts: tuple[Component, ...] = (
    Access(pool=ric3).named("l02_ric3_access"),
    Access(pool=held).named("l02_ric3_chrna7_access"),
    Ric3Pairing(chaperone=ric3, chain=folded, held=held, pair=pair).named("l02_ric3_alpha7_pairing"),
    synthesis(ric3, 0 * U / T, source="Conditional ER RIC3 supply."),
    degradation(ric3, 0.1 / T, source="Borrow the 10 T free lifetime used for NACHO."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
