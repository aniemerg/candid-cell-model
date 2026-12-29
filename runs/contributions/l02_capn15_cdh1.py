"""O75808 CAPN15. A ubiquitin-directed calpain that cuts surface
E-cadherin, diverting it from endocytosis.

PMID 41380969 (J Biol Chem 2026): CAPN15 is a non-proteasomal,
ubiquitin-directed calpain protease that regulates cell adhesion by
cleaving E-cadherin. That is the UniProt function statement as well.
PMID 32885237 reports biallelic CAPN15 variants with congenital eye
anomalies and neurodevelopmental deficits, a genetics record with no
step. Only the title and abstract of the first paper were read here,
so no cleavage site, rate or calcium midpoint is taken from it.

The client is the ubiquitinated surface E-cadherin of l01_hakai_exit,
the form carrying two phosphotyrosines and six ubiquitins after CBLL1
has finished with it: a ubiquitin-directed protease is given the
ubiquitinated substrate, which is the one state in this cell that
qualifies. Cleavage is calcium-dependent, as for a calpain, and uses
the same cytosolic calcium pool the other calcium-gated routes read.

What changes for another component: that same ubiquitinated pool is
what CadherinEntry carries into the early endosome in l01_hakai_exit,
so CAPN15 competes with internalization and lowers endosomal
E-cadherin and everything downstream of it. The pool had one consumer
and now has two, so its one policy is added in its owner's file.

The fragments keep their ubiquitin and phosphates here, since nothing
reports their release, so no ubiquitin returns to the charged pool:
that return is unknown, not zero, and the fragments are counted in one
stock rather than split into ectodomain and tail, which the abstract
does not resolve. Assumed: 1/(U T) cleavage at unit protease and
substrate, a 1 U calcium midpoint as for the other calcium gates
here, and a 20 T protease lifetime. CAPN15 is absent by default.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_hakai_exit import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UbiquitinDirectedCleavage(Component):
    source = (
        "PMID 41380969, title and abstract only. Assume 1/(U T) "
        "cleavage at unit protease and substrate with a 1 U calcium "
        "midpoint, the gate the other calcium-dependent routes in this "
        "cell use. One cut per molecule, water buffered, the protease "
        "retained. No site, rate or calcium requirement was taken."
    )
    protease: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    cleave = cycle(rate=activity * protease * client * calcium / (midpoint + calcium),
                   per_cycle=[spend(1, client), form(1, fragments)], publish_extent=True)


capn15 = cell.stock(cytosol, "active_capn15", U)
fragments = cell.stock(cytosol, "cdh1_capn15_fragments", U)
parts: tuple[Component, ...] = (
    Access(pool=capn15).named("l02_active_capn15_access"),
    UbiquitinDirectedCleavage(protease=capn15, client=surface, fragments=fragments,
                              calcium=calcium).named("l02_capn15_cdh1_cleavage"),
    synthesis(capn15, 0 * U / T, source="Conditional active CAPN15 cohort. Assumed."),
    degradation(capn15, 0.05 / T, source="Assume a 20 T active lifetime. Not measured."),
)
# Each fragment accounts for one E-cadherin with its two phosphates and
# six ubiquitins. Vary CAPN15 at matched calcium and compare endosomal
# E-cadherin with the fragment pool.
start: dict[Stock, Quantity] = {capn15: 0 * U, fragments: 0 * U}
