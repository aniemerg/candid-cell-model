"""Q0VDF9 PMID 16002468 and PMC3067906 support ribosome-associated
DNAJC2:HSPA14. Use ACTB as an illustrative cytosolic client. Do not
require mRAC for synthesis or direct contact between mRAC and PFD.
Free DNAJC2 is also available for the ZRF1 signaling pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_dnajc2 import mrac
from runs.contributions.l02_folding import pfd, on_pfd
from runs.contributions.translation import actb_engaged, free
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class RibosomalActinPass(Component):
    source = (
        "Assume one mRAC per selected translating ribosome. Keep 1/T "
        "translation completion with other folding factors buffered. "
        "Resolve a short post-release interval for this cohort with "
        "equal prefoldin capture and direct entry at unit carrier."
    )
    complex_: Stock = reads_amount(U)
    translating: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    fresh: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    complex_access = share(complex_, capacity=limit * complex_, grant=proportional)
    chain_access = share(fresh, capacity=limit * fresh, grant=proportional)
    recruit = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=recruit * complex_ * translating,
                 per_cycle=[move(1, translating, bound), spend(1, complex_)])
    finish = cycle(rate=turnover * bound,
                   per_cycle=[move(1, bound, ribosome), form(1, complex_), form(1, fresh)],
                   publish_extent=True)
    handoff = cycle(rate=capture * fresh * carrier,
                    per_cycle=[move(1, fresh, held), spend(1, carrier)], publish_extent=True)
    escape = flow(source=fresh, target=available, rate=release * fresh)


bound = cell.stock(cytosol, "mrac_actb_ribosome", U)
fresh = cell.stock(cytosol, "actb_after_mrac", U)
parts: tuple[Component, ...] = (
    RibosomalActinPass(complex_=mrac, translating=actb_engaged, bound=bound, ribosome=free,
                       fresh=fresh, carrier=pfd, held=on_pfd, available=actb_protein),
)
# Compare tubulin access to PFD at fixed ACTB template and varying
# HSPA14. Count bound among ribosomes and add finish to ACTB births.
start: dict[Stock, Quantity] = {bound: 0 * U, fresh: 0 * U}
