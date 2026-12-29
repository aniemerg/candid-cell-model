"""Optional hepatic ER sterol pulse draws on the shared cytosolic NAD pool.

Each retained C27 skeleton yields one NADH during conversion. LDH and
other cytosolic oxidoreductases see the redox change. No mitochondrial
cofactor transfer is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolOxidation(Component):
    source = (
        "Q9H2F3 row 680036 EXP. Use 7-alpha-hydroxycholesterol and combine "
        "dehydrogenation with isomerization, proton buffered. PMC11648244 "
        "Table 2, recombinant HSD3B7 with excess 7-alpha-OHC: apparent "
        "NAD+ Km 45.8 micromolar. Assume access from cytosol at l12_impdh1 "
        "100 micromolar NAD+/U, hence 0.458 U. Outside excess sterol "
        "approximate substrate limitation independently. Assume half "
        "response at 0.5 U sterol and 1/T turnover comparable to KHK. "
        "No mapping from assay minutes to T."
    )
    enzyme: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    nad_half = parameter(0.458 * U, within=(0.001, 1000))
    sterol_half = parameter(0.5 * U, within=(0.001, 1000))
    convert = cycle(
        rate=turnover * enzyme * sterol / (sterol_half + sterol) * oxidized / (nad_half + oxidized),
        per_cycle=[move(1, sterol, ketone), move(1, oxidized, reduced)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_hsd3b7", U)
substrate = cell.stock(cytosol, "er_7alpha_hydroxycholesterol", U)
product = cell.stock(cytosol, "er_7alpha_hydroxycholest_4_en_3_one", U)
reaction = SterolOxidation(
    enzyme=active, sterol=substrate, ketone=product, oxidized=nad, reduced=nadh,
)
supply = synthesis(active, 0.1 * U / T, source="Assume ER delivery maintains one active U.")
loss = degradation(active, 0.1 / T, source="Synthetic 10 T residence exceeds oxidation timescale.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, product: 0 * U}
