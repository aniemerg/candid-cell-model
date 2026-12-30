"""Q5VYK3, PMID 20682791. Human Ecm29 fragments bind rabaptin
and proteasomes through distinct regions. Imaging supports recruitment
to flotillin-positive endosomes. Assume accessible rabaptin within
Rabex5 complexes for this pulse. Temporarily remove that GEF from
other patches by localization, without assuming catalytic inhibition.
Compare TBC1D3-dependent Rab5 exchange and soluble RPS2 turnover at
fixed ECPAS input. Count one GEF and one proteasome slot per ternary
state. Local substrates and activity remain unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access, free
from runs.contributions.l11_tbc1d3 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EcpasRecruitment(MatrixContact):
    source = (
        "Assume GEF docking before recruitment of a free 26S-equivalent "
        "slot. Borrow TBC1D3 1 T unit encounters and 2 T residence. "
        "Use reversible recruitment and release in reverse order."
    )


adapter, docked, local = states = tuple(cell.stock(cytosol, name, U) for name in (
    "ecpas", "endosomal_ecpas_rabaptin_rabex", "endosomal_ecpas_rabaptin_rabex_26s",
))
parts: tuple[Component, ...] = (
    EcpasRecruitment(receptor=adapter, matrix=gef, bound=docked).named("ecpas_dock"),
    EcpasRecruitment(receptor=docked, matrix=free, bound=local).named("ecpas_recruit"),
    Access(pool=gef).named("rabex_rabaptin_access"),
    Access(pool=adapter).named("ecpas_free_access"),
    Access(pool=docked).named("ecpas_docked_access"),
    synthesis(adapter, 0 * U / T, source="Optional ECPAS pulse."),
    degradation(adapter, 0.1 / T, source="Borrow free GEF 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# Human ECPAS, UniProtKB 2026_04 Q5VYK3. Assume effective cytosolic competence at chain
# release.
# PMID 20682791. The free ECPAS adaptor docks on the rabaptin-containing GEF before
# recruitment of proteasome capacity. No independent enzyme activity is assigned to the
# adaptor.
expression_birth = expression_sources.replace_supply(
    parts, "ECPAS", adapter, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
