"""O43504 and Q9UHA4. Human pentamer PDB 6EHP supports LAMTOR2:3 and
LAMTOR4:5 on LAMTOR1. Select the ARL5-accessible cohort under
sustained amino acid input (doi:10.1038/s41467-018-07444-y).
Assume LAMTOR4:5 docks first on anchored LAMTOR1. Vacant
1:4:5 sets then capture preformed 2:3 dimers. Compare GARP
recruitment at fixed 1, 2, 3 and 4 with varying free 5.
Count 5 in free, 4:5, 1:4:5, pentamer and loss.
Only assembled Ragulator supports the existing exchange reaction.

At matched additional sets, LAMTOR2 and ARL5B-GDP, vary LAMTOR3
and compare TGN GARP and retrograde cargo. Track each 2 and 3
in free, paired, pentamer and loss, allowing for the independent
basal delivery of intact Ragulator already in l11_arl5b.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arl5b import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RagulatorAssembly(Component):
    source = (
        "Assume stable assembly in two encounters, each on the "
        "1 T scale of assisted GARP recruitment at unit partner."
    )
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair_up = cycle(rate=association * left * right, per_cycle=[move(1, left, pair), spend(1, right)])
    attach = cycle(rate=association * pair * anchor, per_cycle=[move(1, anchor, complete), spend(1, pair)],
                   publish_extent=True)


p14, mp1, pair, anchor = (cell.stock(cytosol, name, U) for name in (
    "free_lamtor2", "free_lamtor3", "lamtor2_lamtor3", "anchored_lamtor1_4_5",
))
lamtor4, lamtor5, distal, lamtor1 = (cell.stock(cytosol, name, U) for name in (
    "free_lamtor4", "free_lamtor5", "lamtor4_lamtor5", "vacant_membrane_lamtor1",
))
subunits = (p14, mp1, lamtor1, lamtor4, lamtor5)
parts: tuple[Component, ...] = (
    RagulatorAssembly(left=lamtor4, right=lamtor5, pair=distal,
                      anchor=lamtor1, complete=anchor).named("lamtor145"),
    RagulatorAssembly(left=p14, right=mp1, pair=pair, anchor=anchor, complete=gef).named("lamtor12345"),
    Access(pool=lamtor4).named("lamtor4_access"),
    Access(pool=lamtor5).named("lamtor5_access"),
    Access(pool=lamtor1).named("lamtor1_access"),
    Access(pool=p14).named("lamtor2_access"),
    Access(pool=mp1).named("lamtor3_access"),
    *(synthesis(p, 0 * U / T, source="Supplementary finite assembly pulse.") for p in subunits),
    *(degradation(p, 0.1 / T, source="Borrow intact Ragulator lifetime.") for p in subunits),
)
start: dict[Stock, Quantity] = {p: 0 * U for p in (*subunits, pair, anchor, distal)}


# LAMTOR2 (UniProt Q9Y2Q5, GO:0005085) supplies the cytosol pool read by RagulatorAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "LAMTOR2", p14, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# LAMTOR3 (UniProt Q9UHA4, GO:0005085) supplies the cytosol pool read by RagulatorAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_lamtor3 = expression_sources.replace_supply(
    parts, "LAMTOR3", mp1, route="rapid", existing_message=True,
)
parts = expression_birth_lamtor3.parts
start.update(expression_birth_lamtor3.start)


# LAMTOR4 (UniProt Q0VGL1, GO:0005085) supplies the cytosol pool read by RagulatorAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_lamtor4 = expression_sources.replace_supply(
    parts, "LAMTOR4", lamtor4, route="rapid", existing_message=True,
)
parts = expression_birth_lamtor4.parts
start.update(expression_birth_lamtor4.start)
