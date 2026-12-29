"""O15344 and Q9UJV3. Competing MID dimers and alpha4 localization.

PMID 11806752 supports MID1 and MID2 homo- and heterodimerization
and alpha4 tethering. In a cytokinetic comparison interpret active
l12_mid1 and l01_mid2 inputs as assembled dimer units. Replace those
inputs by equivalent unpaired chains. Resolve only heterodimer-dependent
alpha4 retention on accessible polymer, assuming release before MID1
tagging. No E3 activity assigned to the mixed pair without evidence.

At equal MID1 vary MID2. Compare microtubule-associated alpha4, its
ubiquitination and astrin turnover. Count two corresponding chains
per homodimer including in occupied or retired states, one of each in
mixed and tethered states. Tethered also holds alpha4. Lattice provides
a position signal with negligible site depletion at dilute adaptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mid2 import active as second
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mid1 import active as first, alpha4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MidAssembly(Component):
    source = (
        "Assume stable dimers and equal encounter per chain pair, "
        "with half weight for like partners. Borrow alpha4 1 T unit "
        "capture, 1 U polymer half scale and 2 T residence."
    )
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    aa: Stock = reads_amount(U)
    bb: Stock = reads_amount(U)
    ab: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    join = parameter(1 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    single_a = cycle(rate=join * a * a / 2, per_cycle=[spend(2, a), form(1, aa)])
    single_b = cycle(rate=join * b * b / 2, per_cycle=[spend(2, b), form(1, bb)])
    pair = cycle(rate=join * a * b, per_cycle=[spend(1, a), spend(1, b), form(1, ab)])
    tether = cycle(rate=bind * ab * client * lattice / (1 * U + lattice),
                   per_cycle=[move(1, ab, held), spend(1, client)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, ab), form(1, client)])


a, b, ab, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "unpaired_mid1", "unpaired_mid2", "mid1_mid2_dimer", "microtubule_mid1_mid2_igbp1",
))
parts: tuple[Component, ...] = (
    MidAssembly(a=a, b=b, aa=first, bb=second, ab=ab, client=alpha4, lattice=polymer, held=held),
    Access(pool=a).named("mid1_pairing_access"),
    Access(pool=b).named("mid2_pairing_access"),
    Access(pool=alpha4).named("igbp1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
