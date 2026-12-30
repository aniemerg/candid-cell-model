"""P51606 RHEA:19033. Reversible free-sugar exchange, distinct
from UDP-GlcNAc epimerization. Compare GNE and NAGK fluxes with
matched lysosomal GlcNAc or NPL-derived ManNAc and increasing
RENBP. Sum of both free sugars is unchanged by either direction.
ATP is an effector here. The existing kinases pay for phosphorylation.
"""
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
parts: tuple[Component, ...] = (
    FreeSugarExchange(enzyme=active, glc=sugar, man=mannac, atp=atp_c),
    Access(pool=mannac).named("free_mannac_access"),
    synthesis(active, 0 * U / T, source="Optional competent dimer input in site equivalents."),
    degradation(active, 0.1 / T, source="Borrow 10 T NAGK lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# RENBP (UniProt P51606, RHEA:19033) supplies the cytosol pool read by FreeSugarExchange.
# Assume effective cytosolic competence at chain release. Direct one chain to the free pool
# before assembly of 2 copies. Only the assembled pool supplies activity.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RENBP", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
