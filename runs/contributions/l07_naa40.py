"""Follow the existing H4C1 translation pulse to SETD8-accessible K20me0.

PMID 21935442 supports H4 N-terminal acetylation by human NAA40.
PMID 27338793 places new H4K20me0 on replicated chromatin. Assume
the pulse includes matched nascent chromatin capacity and H3 partners.
Treat soluble H4 as initiator-processed. Its N terminus is distinct
from K20 and from the unspecified acceptor in the separate NAA50 pulse.

Increasing NAA40 diverts shared acetyl-CoA from other transferases.
Both forms can be deposited with equal kinetics. The N-terminal label
is then unresolved, with no inferred effect on K20 methylation. Count
one new K20 position per deposited chain, independent of acetylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prdm2 import k20
from runs.contributions.l12_lsm11 import protein
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class H4Arrival(Component):
    source = (
        "Q86UY6 RHEA:50596, proton implicit. Borrow NAA80 unit-input "
        "hazard 1/T and assume import plus deposition on the 1 T HIRA "
        "handoff scale. Apply only to newly translated H4."
    )
    enzyme: Stock = reads_amount(U)
    fresh: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    handoff = parameter(1 / T, nonnegative=True)
    modify = cycle(rate=k * enzyme * fresh * acetyl,
                   per_cycle=[move(1, fresh, modified), spend(1, acetyl), form(1, spent)],
                   publish_extent=True)
    direct = flow(source=fresh, target=site, rate=handoff * fresh, publish_total=True)
    deliver = flow(source=modified, target=site, rate=handoff * modified, publish_total=True)


enzyme = cell.stock(cytosol, "active_naa40", U)
modified = cell.stock(cytosol, "new_soluble_h4_n_alpha_acetyl", U)
parts: tuple[Component, ...] = (
    H4Arrival(enzyme=enzyme, fresh=protein, acetyl=donor, spent=coa, modified=modified, site=k20),
    RemodelerAccess(pool=protein).named("new_h4_access"),
    RemodelerAccess(pool=modified).named("new_h4_nac_access"),
    degradation(modified, 0.1 / T, source="Match l12_lsm11 soluble H4 lifetime."),
    synthesis(enzyme, 0.05 * U / T, source="Borrow NAA80 reference arrival."),
    degradation(enzyme, 0.05 / T, source="Borrow NAA80 20 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, modified: 0 * U}
