"""Cytosolic PUDP can dephosphorylate 3'-AMP exported by APC2.

Q08623, PMID 20722631. Human PUDP has an apparent 3'-AMP Km of
1.5 mM compared with 0.38 micromolar for pseudouridine 5'-phosphate.
Borrow 100 micromolar/U from l03_pudp to obtain 15 U. This midpoint
is an assay value mapped to illustrative amount units. Assume turnover
at 0.1 of the illustrative 0.0038/T pseudouridine rate and 0.5/T
dissociation. Set association to (off + turnover) / midpoint, so a
single isolated binding branch has the selected steady-state Km.

Binding reserves one active PUDP and one 3'-AMP. The occupied enzyme
cannot hydrolyze pseudouridine monophosphate. Free sites retain their
existing supply and loss. Return both site and substrate on escape.
Hydrolysis releases one adenosine for ENT1 and one orthophosphate.
Buffer water and Mg. Assume no 5'-AMP use by this branch. The shared
cytosolic substrate can return to the matrix by APC2 exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pudp import active
from runs.contributions.l08_ent1 import cyt
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThreePrimeAdenylate(Component):
    source = (
        "Q08623, PMID 20722631. Km 1.5 mM mapped to 15 U. "
        "Assumed turnover and dissociation in 1/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    adenosine: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    half = parameter(15 * U, within=(0.001, 1000))
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.1 * 0.0038 / T, nonnegative=True)
    capture = cycle(
        rate=(off + turnover) * enzyme * substrate / half,
        per_cycle=[move(1, enzyme, held), spend(1, substrate)],
    )
    escape = cycle(
        rate=off * held,
        per_cycle=[move(1, held, enzyme), form(1, substrate)],
    )
    hydrolyze = cycle(
        rate=turnover * held,
        per_cycle=[move(1, held, enzyme), form(1, adenosine), form(1, phosphate)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "adenosine_3_monophosphate", U)
loaded = cell.stock(cytosol, "pudp_bound_3_prime_amp", U)
parts: tuple[Component, ...] = (
    ThreePrimeAdenylate(
        enzyme=active, substrate=free, held=loaded, adenosine=cyt, phosphate=phosphate_c,
    ).named("met_pudp_three_prime_amp"),
    Access(pool=free).named("met_cytosolic_3_prime_amp_access"),
    Access(pool=loaded, ceiling=4 / T).named("met_pudp_3_prime_amp_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, loaded: 0 * U}
