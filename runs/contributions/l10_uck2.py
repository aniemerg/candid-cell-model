"""A second salvage isoform shares one pocket between two nucleosides.

Compare UMP delivery to CMPK1 at fixed uridine and rising cytidine
from NT5C3A. Each salvage extent retains one pyrimidine and spends one
ATP or GTP. The competing UCK1 reactions keep their original dilute limits.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l02_dolichol import ump
from runs.contributions.l06_st6galnac2 import cytosolic_cmp
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_nt5c3a import cytidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NucleosideSelection(Component):
    source = (
        "Q9BZX2 RHEA:16825, PMID 11306702 recombinant human UCKs. "
        "Borrow UCK2 comparator Km values annotated to PMID 35583288 "
        "(uridine 207.3, cytidine 25.07 micromolar) using l11_nt5c3a "
        "scale 100 micromolar/U. Assume equal 1/T turnover, competitive "
        "occupancy, sufficient Mg and low feedback. MAR05301 RHEA:27651 "
        "and UniProt Q9BZX2 support GTP donation. Assume equal 1 U "
        "donor scales. At fixed nucleotide sum GTP can spare ATP "
        "while reducing GTP available to other consumers."
    )
    enzyme: Stock = reads_amount(U)
    u: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _u = u / (2.073 * U)
    _c = c / (0.2507 * U)
    _common = turnover * enzyme / (1 * U + atp + gtp) / (1 + _u + _c)
    _rate = _common * atp
    uridyl = cycle(rate=_rate * _u, per_cycle=[move(1, u, ump), move(1, atp, adp)], publish_extent=True)
    cytidyl = cycle(rate=_rate * _c, per_cycle=[move(1, c, cmp), move(1, atp, adp)], publish_extent=True)
    g_uridyl = cycle(rate=_common * gtp * _u,
                     per_cycle=[move(1, u, ump), move(1, gtp, gdp)], publish_extent=True)
    g_cytidyl = cycle(rate=_common * gtp * _c,
                      per_cycle=[move(1, c, cmp), move(1, gtp, gdp)], publish_extent=True)


active = cell.stock(cytosol, "active_uck2_sites", U)
reaction = NucleosideSelection(enzyme=active, u=uridine, c=cytidine, ump=ump,
                               cmp=cytosolic_cmp, atp=atp_c, adp=adp_c, gtp=gtp, gdp=gdp)
# UCK2 forms a 4-chain enzyme. Mature UCK2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
uck2_assembly = homomer(
    "UCK2", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9BZX2 (UCK2), RHEA:16825. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=cytidine).named("cytosolic_cytidine_access"),
    synthesis(uck2_assembly.chain, 0 * U / T, source="Optional UCK2 cohort at matched UCK1 supply."),
    degradation(active, 0.05 / T, source="Borrow UCK1 20 T illustrative lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# UCK2 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "UCK2", uck2_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *uck2_assembly.parts)
start.update(uck2_assembly.start)
