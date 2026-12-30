"""P36543 and Q6IB33, human V-ATPase cryo-EM PMID 33065002.
Each V1 contains three EG heterodimers. Assume E1 and G1 at all
sites for this supplementary endosomal cohort. Model independent
equivalent docking positions, with H and C1 arriving later. Order
and stability of assembly intermediates are assumptions.

Compare mRAVE pump recovery and proton transfer with equal G1,
V1 cores, H, C1 and V0 while changing free E1. Count one E1 per
free stalk, one and two per partial core and three from scaffold
onward including assembled pumps. Count free protein loss.
Hepatocyte total E1 (168000 copies/cell, PMID 35579278) and
half-lives 46.266/39.923 h (PMID 29449567) do not resolve spare
E1, endosomal fractions or conversion to U and T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_atp6v1h import scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeripheralStalks(Component):
    source = (
        "Borrow H recruitment 0.5/(U T) per vacant position and for EG "
        "formation. Assume stable dimers and cores during the pulse."
    )
    e: Stock = reads_amount(U)
    g: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    dock = parameter(0.5 / (U * T), nonnegative=True)
    dimerize = cycle(rate=dock * e * g, per_cycle=[move(1, e, pair), spend(1, g)])
    first = cycle(rate=3 * dock * core * pair, per_cycle=[move(1, core, one), spend(1, pair)])
    second = cycle(rate=2 * dock * one * pair, per_cycle=[move(1, one, two), spend(1, pair)])
    third = cycle(rate=dock * two * pair, per_cycle=[move(1, two, three), spend(1, pair)],
                  publish_extent=True)


e1, g1, stalk, core, one, two = (
    cell.stock(cytosol, name, U) for name in (
        "free_atp6v1e1", "free_atp6v1g1", "v1_e1_g1_stalk",
        "v1_a3b3df", "v1_a3b3df_eg", "v1_a3b3df_2eg",
    )
)
parts: tuple[Component, ...] = (
    PeripheralStalks(e=e1, g=g1, pair=stalk, core=core, one=one, two=two, three=scaffold),
    Access(pool=stalk).named("v1_stalk_access"),
    Access(pool=e1).named("atp6v1e1_access"),
    Access(pool=g1).named("atp6v1g1_access"),
    # G1 supply now comes from translation of the MITF-M-driven message in
    # l09_mitf_atp6v1g1 (R-HSA-9858924, PMID 26092939), which owns it; its
    # former zero-rate input here is removed so there is one owner. E1 keeps
    # its optional input until that gene gets a source.
    synthesis(e1, 0 * U / T, source="Optional supplementary pulse."),
    *(degradation(p, 0.1 / T, source="Borrow free H loss.") for p in (e1, g1)),
)
start: dict[Stock, Quantity] = {p: 0 * U for p in (e1, g1, stalk, core, one, two)}


# ATP6V1E1 (UniProt P36543, GO:0051117) supplies the cytosol pool read by PeripheralStalks.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ATP6V1E1", e1, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
