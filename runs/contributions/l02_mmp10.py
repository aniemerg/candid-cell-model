"""R-HSA-2485111. Restrict stromelysin-2 to denatured fragments.

Human P09238 lists gelatin I and III substrates and only weak
collagen III activity. Do not assume effective attack on intact
triple helices. Keep accounting in complete fragment sets produced
by MMP13 and MMP14. Leave the separately tracked MMP1 pieces out.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l02_mmp13 import CollagenaseThree, iii
from runs.contributions.l02_mmp15 import gelatin, peptides
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GelatinFormation(Component):
    source = (
        "Borrow 2 T type I denaturation. Share type I material with "
        "gelatinase A and allow concurrent active enzyme demands plus "
        "loss at unit inputs. Separate peptide sets by parent collagen."
    )
    free: Stock = reads_amount(U)
    native: Stock = reads_amount(U)
    unfolded: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    unfold = parameter(0.5 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    enzyme_access = share(free, capacity=limit * free, grant=proportional)
    substrate_access = share(first, capacity=limit * first, grant=proportional)
    expose = flow(source=native, target=unfolded, rate=unfold * native)


class GelatinCapture(CollagenaseThree):
    source = (
        "P09238. Use a 1 T productive encounter at unit enzyme and "
        "1 T processing per exposed set, matching the gelatinase A "
        "time scale. Count one occupied enzyme per effective set. "
        "Buffer water and metal cofactors."
    )


active, unfolded, product, held_i, held_iii = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "extracellular_active_mmp10", "matrix_type_iii_gelatin_sets",
        "matrix_type_iii_peptide_sets", "mmp10_gelatin_i", "mmp10_gelatin_iii",
    )
)
parts: tuple[Component, ...] = (
    GelatinFormation(free=active, native=iii, unfolded=unfolded, first=gelatin),
    GelatinCapture(free=active, substrate=gelatin, held=held_i,
                   product=peptides, finish=1 / T).named("mmp10_gelatin_i"),
    GelatinCapture(free=active, substrate=unfolded, held=held_iii,
                   product=product, finish=1 / T).named("mmp10_gelatin_iii"),
    synthesis(active, 0 * U / T, source="Optional processed stromelysin-2 input."),
    degradation(active, 0.05 / T, source="Match MMP2 extracellular lifetime."),
)
# Vary III fragment supply and compare type I gelatin remaining for
# MMP2. Include each held state in the corresponding gelatin lineage
# and both in total MMP10. No new intact substrate is formed.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
