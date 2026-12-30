"""MAR04699. Select Q93088 BHMT, leaving BHMT2 on S-methylmethionine
(PMC2276374). A hepatic BHMT pulse takes betaine from ALDH7A1 and
returns dimethylglycine to matrix DMGDH. One donor methyl transfers to
homocysteine to supply MARS1. Exchange preserves each zwitterion and
allows the initial matrix dimethylglycine tracer to leave as well.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_betaine import betaine
from runs.contributions.l04_elp3 import met
from runs.contributions.l06_cbs import homocysteine
from runs.contributions.l09_dmgdh import dmg
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaineCycle(Component):
    source = (
        "PMID 9681996 recombinant human liver zinc-loaded BHMT Km 2.2 mM "
        "betaine and 4 micromolar homocysteine. Assume 1 mM/U and 1/T "
        "maximal turnover. PMID 8443213 rat liver mitochondrial diffusion "
        "suggests faster passage for dimethylglycine. Assume equal effective "
        "volumes, fixed potential and twofold exchange difference."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    methionine: Stock = reads_amount(U)
    source_m: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    target_m: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    slow = parameter(0.5 / T, nonnegative=True)
    fast = parameter(1 / T, nonnegative=True)
    supply = flow(source=source_m, target=donor, rate=slow * source_m)
    return_donor = flow(source=donor, target=source_m, rate=slow * donor)
    deliver = flow(source=product, target=target_m, rate=fast * product)
    export = flow(source=target_m, target=product, rate=fast * target_m)
    methylate = cycle(rate=turnover * enzyme * donor / (2.2 * U + donor)
                      * acceptor / (0.004 * U + acceptor),
                      per_cycle=[move(1, donor, product), move(1, acceptor, methionine)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_bhmt", U)
donor = cell.stock(cytosol, "betaine", U)
product = cell.stock(cytosol, "dimethylglycine", U)
route = BetaineCycle(enzyme=active, acceptor=homocysteine, methionine=met,
                     source_m=betaine, donor=donor, product=product, target_m=dmg)
# BHMT forms a 4-chain enzyme. Mature BHMT counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
bhmt_assembly = homomer(
    "BHMT", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q93088 (BHMT), RHEA:22336. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    Access(pool=donor).named("cytosolic_betaine_access"),
    Access(pool=dmg).named("matrix_dimethylglycine_access"),
    synthesis(bhmt_assembly.chain, 0 * U / T, source="Optional hepatic pulse, no replenishment."),
    degradation(active, 0.1 / T, source="Borrow BHMT2 free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, donor: 0 * U, product: 0 * U}


# BHMT delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "BHMT", bhmt_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *bhmt_assembly.parts)
start.update(bhmt_assembly.start)
