"""P51606 RHEA:19033. Reversible free-sugar exchange, distinct
from UDP-GlcNAc epimerization. Compare GNE and NAGK fluxes with
matched lysosomal GlcNAc or NPL-derived ManNAc and increasing
RENBP. Sum of both free sugars is unchanged by either direction.
ATP is an effector here. The existing kinases pay for phosphorylation.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_npl import mannac
from runs.contributions.l09_hexb import sugar
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FreeSugarExchange(Component):
    source = (
        "PMID 9990133 purified recombinant human dimer, apparent Km "
        "21.3 mM GlcNAc, 12.8 mM ManNAc, 0.13 mM ATP. Assume 1 mM/U "
        "locally and rapid effector exchange. Competing sugar occupancy "
        "with assumed equal 1/T turnover per active site. The resulting "
        "equilibrium ratio is illustrative, not independently measured."
    )
    enzyme: Stock = reads_amount(U)
    glc: Stock = reads_amount(U)
    man: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(1 / T, nonnegative=True)
    _g = glc / (21.3 * U)
    _m = man / (12.8 * U)
    _available = enzyme * atp / (0.13 * U + atp) / (1 + _g + _m)
    toward_gne = flow(source=glc, target=man, rate=forward * _available * _g, publish_total=True)
    toward_nagk = flow(source=man, target=glc, rate=reverse * _available * _m, publish_total=True)


active = cell.stock(cytosol, "active_renbp_sites", U)
# RENBP forms a 2-chain enzyme. Mature RENBP counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
renbp_assembly = homomer(
    "RENBP", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P51606 (RENBP), RHEA:19033, PMID 1723410, 9990133. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    FreeSugarExchange(enzyme=active, glc=sugar, man=mannac, atp=atp_c),
    Access(pool=mannac).named("free_mannac_access"),
    synthesis(renbp_assembly.chain, 0 * U / T, source="Optional competent dimer input in site equivalents."),
    degradation(active, 0.1 / T, source="Borrow 10 T NAGK lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# RENBP delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "RENBP", renbp_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *renbp_assembly.parts)
start.update(renbp_assembly.start)
