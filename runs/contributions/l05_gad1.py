"""A GABA-producing state can supply the mitochondrial GABA pool.

R03 Q99259 row 634042 IDA and RHEA:17785. Use the same cytosolic
glutamate as vesicle filling and glutathione synthesis, under their shared
allocation. GABA joins the pool accessible to surface transport. Enzyme
coexpression is optional. No secretion, signaling or specific cell type.

PMC12236812, human cell mitochondrial transport assays, supports a
sideroflexin-dependent GABA route. Model one effective SFXN1 contribution
with other paralogs and competing solutes unresolved. PMID 38945283 found
no GABA transport by isolated human AGC isoforms. No AGC flux assigned.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l08_taut import inside as gaba
from runs.contributions.l08_vglut1 import glutamate
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamateDecarboxylation(Component):
    source = (
        "Q99259 GO:0004351. PLP-loaded GAD1 releases one CO2 per GABA. "
        "Buffer protons and assume 1/T clearance at 1 U active enzyme, "
        "comparable to VGLUT1 loading at unit luminal acid."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, product), form(1, co2)],
        publish_extent=True,
    )


class GabaUptake(Component):
    source = (
        "PMC12236812. Assume inward drive over an initial pulse. Pool "
        "outer membrane transit with effective inner membrane transport "
        "at an illustrative 0.5/T coefficient per U of carrier. Net uptake "
        "outside this regime and transporter stoichiometry remain unknown."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    transport = parameter(0.5 / (U * T), nonnegative=True)
    uptake = flow(source=outside, target=inside, rate=transport * carrier * outside, publish_total=True)


gad1 = cell.stock(cytosol, "active_gad1", U)
sfxn1 = cell.stock(matrix, "inner_membrane_sfxn1", U)
matrix_gaba = cell.stock(matrix, "gaba", U)
production = GlutamateDecarboxylation(enzyme=gad1, substrate=glutamate, product=gaba, co2=gas)
transport = GabaUptake(carrier=sfxn1, outside=gaba, inside=matrix_gaba)
parts: tuple[Component, ...] = (production, transport, *(
    process for protein in (gad1, sfxn1) for process in (
        synthesis(protein, 0 * U / T, source="No new synthesis in the supplied protein pulse."),
        degradation(protein, 0.1 / T, source="Assume slow loss with 10 T mean residence."),
    )
))
# Supply active GAD1 and SFXN1 explicitly to represent the selected state.
start: dict[Stock, Quantity] = {gad1: 0 * U, sfxn1: 0 * U, matrix_gaba: 0 * U}
