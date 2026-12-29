"""UPB-P42658-Q9NS61. DPP6 joins Kv4.2:KChIP2 channels as a third subunit.

PMID 18364354 (Soh and Goldstein 2008, J Biol Chem 283:15072; tandem
constructs and purified channels after overexpression, Xenopus
oocytes). Channels carry four Kv4.2 and four DPP6. DPP6 speeds
activation, inactivation and recovery from inactivation and raises
surface expression. The record says nothing about KChIP2. DPP6 and
KChIP2 are modeled as members of one channel through Kv4.2, shared
membership, with no direct contact between them.

Resting Kv4.2:KChIP2 channels of l08_kcnd2_kcnip2 take four surface
DPP6 and become a separate ternary cohort with its own resting, open
and inactive states. The ternary channel inactivates faster and
recovers, the binary one does not recover over a pulse. Opening is
imposed and off by default, as for the other Kv4 cohorts.

Either supply can limit: DPP6 at four per channel, or KChIP2 through
the number of binary channels. Compare potassium efflux and Na/K pump
demand across DPP6 at fixed Kv4.2 and KChIP2 with the opening rates
of both cohorts set equal. The DPP6 gain in surface expression and
faster activation are not modeled. DPP6 on Kv4.2 without KChIP2, and
on Kv4.3, are unknown here, not zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l08_kcnd2 import potassium_in, potassium_out
from runs.contributions.l08_kcnd2_kcnip2 import resting as binary
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TernaryOutward(Component):
    source = (
        "PMID 18364354. Measured: four DPP6 per channel of four "
        "Kv4.2. Qualitative: faster inactivation and recovery. No "
        "time constant was taken from it. Borrowed from l08_kcnd3: "
        "0.25/(U T) joining, 1/(U T) permeability and the 2/T "
        "closure, doubled here to 4/T as an assumed size for the "
        "DPP6 effect. Recovery at 1/T is assumed. Opening is an "
        "imposed rate, 0/T by default."
    )
    binary: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    depolarization = parameter(0 / T, nonnegative=True)
    closure = parameter(4 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * binary * partner,
                 per_cycle=[move(1, binary, resting), spend(4, partner)], publish_extent=True)
    open_gate = flow(source=resting, target=conducting, rate=depolarization * resting)
    inactivate = flow(source=conducting, target=inactive, rate=closure * conducting)
    recover = flow(source=inactive, target=resting, rate=recovery * inactive)
    efflux = flow(source=inside, target=outside, rate=permeability * conducting * inside,
                  publish_total=True)


dpp6, resting, conducting, inactive = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_dpp6", "resting_kv42_kcnip2_dpp6", "open_kv42_kcnip2_dpp6",
    "inactive_kv42_kcnip2_dpp6",
))
parts: tuple[Component, ...] = (
    TernaryOutward(binary=binary, partner=dpp6, resting=resting, conducting=conducting,
                   inactive=inactive, inside=potassium_in,
                   outside=potassium_out).named("l12_dpp6_kcnip2_ternary_channel"),
    Access(pool=dpp6).named("l12_surface_dpp6_access"),
    synthesis(dpp6, 0 * U / T, source="Optional surface DPP6 input."),
    degradation(dpp6, 0.05 / T, source="Assumed 20 T free surface lifetime, as for other free receptors here."),
)
# Each ternary state counts four Kv4.2, four KChIP2 and four DPP6. One
# external K is gained per internal K lost on efflux.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
