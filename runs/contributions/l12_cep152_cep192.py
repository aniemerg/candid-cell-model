"""UPB-O94986-Q8TEP8. CEP152 takes PLK4 from CEP192 and frees CEP192.

PMID 24997597 (Park et al. 2014, Nat Struct Mol Biol 21:696; crystal
structures, binding assays and human cells). The PLK4 cryptic polo box
binds CEP192 or CEP152, not both. CEP152 displaces CEP192, so PLK4
moves one way, from the inner CEP192 scaffold to the outer CEP152
scaffold where procentriole assembly starts. PMID 20852615 and
PMID 21059844 show that CEP152 binds PLK4 and is needed for centriole
duplication.

l05_stil starts from PLK4 already positioned and active at the
centriole. Add the step before it. An incoming PLK4 first sits on a
CEP192 set of l12_cep295. Free CEP152 of l02_ccdc78 then takes it,
which gives the positioned PLK4 of l05_stil and returns the CEP192
set to its other users: parent conversion in l12_cep295, the PCNT
pole scaffold in l01_cep192_pole and FBXL13 in l09_fbxl13.

Incoming PLK4 is a supplied input, absent by default. Compare STIL
docking and CEP192 available for the pole scaffold as CEP152 varies
at matched CEP192 and incoming PLK4. With CEP152 absent, PLK4 stays
on CEP192 and ties it up. Direct binding of CEP152 to CEP192 outside
this handover is not modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_ccdc78 import cep152
from runs.contributions.l05_stil import plk4
from runs.contributions.l12_cep295 import pcm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldSwitch(Component):
    source = (
        "PMID 24997597, qualitative order and exclusivity. Its "
        "measured affinities were not re-read and are not used. "
        "Assumed on the illustrative U, T scale: one PLK4 per CEP192 "
        "set, 1 T unit encounter and 2 T residence, and handover at "
        "1/(U T) with no reverse step. CEP152 is read and not held, "
        "because positioned PLK4 in l05_stil carries no scaffold "
        "count. That read is valid while PLK4 is scarce beside CEP152 "
        "and absorbs CEP152 occupancy by PLK4."
    )
    incoming: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(held, capacity=limit * held, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    handover = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * incoming * inner,
                 per_cycle=[move(1, incoming, held), spend(1, inner)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, incoming), form(1, inner)])
    switch = cycle(rate=handover * held * outer,
                   per_cycle=[move(1, held, positioned), form(1, inner)], publish_extent=True)


incoming = cell.stock(cytosol, "incoming_plk4", U)
held = cell.stock(cytosol, "cep192_plk4", U)
parts: tuple[Component, ...] = (
    ScaffoldSwitch(incoming=incoming, inner=pcm, held=held, outer=cep152,
                   positioned=plk4).named("l12_cep152_cep192_switch"),
)
# Incoming, held and positioned PLK4 keep one balance with the PLK4 states
# of l05_stil. Held counts one CEP192 set. The 0.1/T PLK4 loss in l05_stil
# acts on positioned kinase only.
start: dict[Stock, Quantity] = {incoming: 0 * U, held: 0 * U}
