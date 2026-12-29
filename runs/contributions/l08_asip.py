"""P42127 GO:0070996. Recombinant ASIP reduced alpha-MSH-stimulated
cAMP in human melanocytes (PMID 9182807). Model competition for one
site only. Basal activity and inverse agonism remain unresolved.

Use a closed surface cohort over a short pulse. Give alpha-MSH with
or without ASIP at fixed resting Gs and partner input (l12_adrb2).
Count free plus both occupied forms for MC1R, and each free ligand
plus its own complex. l06_adrb1 owns trimer allocation and cyclase.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import trimer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MelanocortinCompetition(Component):
    source = (
        "Assume equal association at 1/(U T) and 2 T mean occupancy for "
        "both ligands to isolate abundance effects. Borrow beta1 Gs exchange "
        "scale for agonist-bound receptor only. Ignore internalization."
    )
    free: Stock = reads_amount(U)
    agonist: Stock = reads_amount(U)
    antagonist: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    gs: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    bg: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=association * free * agonist,
                   per_cycle=[move(1, free, bound), spend(1, agonist)], publish_extent=True)
    block = cycle(rate=association * free * antagonist,
                  per_cycle=[move(1, free, blocked), spend(1, antagonist)], publish_extent=True)
    dissociate = cycle(rate=release * bound,
                       per_cycle=[move(1, bound, free), form(1, agonist)], publish_extent=True)
    unblock = cycle(rate=release * blocked,
                    per_cycle=[move(1, blocked, free), form(1, antagonist)], publish_extent=True)
    exchange = cycle(rate=activation * bound * gs * donor,
                     per_cycle=[move(1, gs, signal), form(1, bg), move(1, donor, released)],
                     publish_extent=True)


# Cytosolic bookkeeping for the membrane interface. External ligands
# are inaccessible to soluble metabolism. No default pigmentation pulse.
mc1r, msh, asip, occupied, inhibited = (
    cell.stock(cytosol, name, U) for name in
    ("surface_mc1r", "outside_alpha_msh", "outside_asip", "mc1r_msh", "mc1r_asip")
)
route = MelanocortinCompetition(free=mc1r, agonist=msh, antagonist=asip, bound=occupied,
                                blocked=inhibited, gs=trimer, signal=active, bg=partner,
                                donor=gtp, released=gdp)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {mc1r: 1 * U, msh: 0 * U, asip: 0 * U, occupied: 0 * U, inhibited: 0 * U}
