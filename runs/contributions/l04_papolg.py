"""Compete for short capped RNA at the NEXT and PAXT branch.

Q9BWT3 RHEA:11332. PMID 11431479 Table I reports apparent Km
0.051 micromolar for oligo(A)15 with full-length human PAP gamma
in a nonspecific Mn(II) assay. This is a primer constant, not an
ATP constant. Use saturable primer dependence only. Neither the
metal context nor U-to-concentration mapping supports a numeric fit.
HeLa PROMPT data in doi:10.1038/s41467-023-42620-9 support a role
for PAP gamma with PAXT. Model the final adenylate transfer on a
short-tailed subset of CBCA-bound PROMPTs. Prior tail synthesis and
exact PABPN1 binding threshold are unresolved. Count no extra CBC.

Compare 0.1 vs 1 U active PAP gamma with the same l04_cbca_prompt
short RNA and ATP. Follow NEXT recruitment and PAXT docking. One
extension yields one diphosphate and transfers one RNA to the PAXT
substrate pool. Added AMP remains in the body equivalent after decay.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_next as short, l04_paxt as long
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PromptExtension(Component):
    source = (
        "Q9BWT3. Assume half the CBCA pool accessible, half-response "
        "at 1 U eligible primer, 1/T maximal rate per enzyme at 1 U ATP "
        "like NEXT recruitment. Rapid nucleotide and PPi exchange."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    eligible = parameter(0.5, within=(0, 1))
    activity = parameter(1 / (U * T), nonnegative=True)
    _primer = eligible * substrate
    extend = cycle(
        rate=activity * enzyme * atp * _primer / (1 * U + _primer),
        per_cycle=[move(1, substrate, product), spend(1, atp), form(1, diphosphate)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_papolg", U)
route = PromptExtension(enzyme=active, substrate=short.cargo, product=long.cargo,
                        atp=atp_c, diphosphate=ppi)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Effective production and entry of active PAP gamma."),
    degradation(active, 0.1 / T, source="Borrow PAXT turnover time of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
