"""Can free ribose supply PRPP to NAMPT despite ATP competition?

Compare NAMPT extent during a matched nicotinamide pulse with and
without free ribose. Track pentose through R5P and its competing
mutase and isomerase routes, PRPP and NMN. Each ribose activated to
PRPP consumes two ATP, returning one ADP and one AMP.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l05_adprm import r5p
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PentoseActivation(Component):
    source = (
        "Q9H477 rows 683537 and 683561. PMID 17585908 recombinant human "
        "RBKS requires inorganic phosphate, treated as nonconsumed. "
        "PRPS1 EC 2.7.6.1 supplies PRPP assuming rapid nuclear exchange. "
        "Use illustrative common phosphate half-response 1 U and dilute "
        "1/T rates per site at unit ATP and sugar with saturating Pi. "
        "Buffer Mg and protons and omit nucleotide feedback."
    )
    kinase: Stock = reads_amount(U)
    synthetase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    half = parameter(1 * U)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    _available = atp * pi / (half + pi)
    capture = cycle(
        rate=phosphorylation * kinase * sugar * _available,
        per_cycle=[move(1, sugar, pentose), move(1, atp, adp)], publish_extent=True,
    )
    activate = cycle(
        rate=activation * synthetase * pentose * _available,
        per_cycle=[move(1, pentose, product), move(1, atp, amp)], publish_extent=True,
    )


rbks = cell.stock(cytosol, "active_rbks", U)
prps1 = cell.stock(cytosol, "active_prps1", U)
ribose = cell.stock(cytosol, "free_d_ribose", U)
route = PentoseActivation(
    kinase=rbks, synthetase=prps1, sugar=ribose, pentose=r5p, product=prpp,
    pi=phosphate_c, atp=atp_c, adp=adp_c, amp=amp,
)
# RBKS forms a 2-chain enzyme. Mature RBKS counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
rbks_assembly = homomer(
    "RBKS", cytosol, rbks, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q9H477 (RBKS), RHEA:13697, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Newly supplied PRPS1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_prps1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as prps1_location
from runs.nuclear_inventory import cell as prps1_inventory
from runs.contributions.l09_turnover import Access as prps1_access
prps1_unloaded = prps1_inventory.stock(prps1_location, "prps1_unloaded", U)
prps1_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    route,
    synthesis(rbks_assembly.chain, 0.05 * U / T, source="Assume steady unit RBKS."),
    degradation(rbks, 0.05 / T, source="Illustrative 20 T lifetime."),
    synthesis(prps1_unloaded, 0.05 * U / T, source="Assume steady unit PRPS1 sites."),
    degradation(prps1_unloaded, prps1_retirement, source="Borrow RBKS lifetime."),
)
start: dict[Stock, Quantity] = {rbks: 1 * U, prps1: 1 * U, ribose: 0 * U}


# RBKS delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "RBKS", rbks_assembly.chain, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *rbks_assembly.parts)
start.update(rbks_assembly.start)
start[prps1_unloaded] = 0 * U
parts = (*parts,
    prps1_access(pool=prps1_unloaded).named("bl_prps1_unloaded_access"),
)
