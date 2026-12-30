"""Supply the five-membered ketimine of the existing CRYM reaction."""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_crym import pyr2c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Dehydration(Component):
    source = (
        "Q96EM0 rows 607658 and 607664, PMID 22528483. Human C14orf149 "
        "dehydrates trans-3-hydroxy-L-proline to delta1-pyrroline-2-carboxylate. "
        "Omit racemization. Assume cytosolic substrate access, water release "
        "to buffer and rapid tautomerization. Keep the mitochondrial trans-4 "
        "isomer separate. Match CRYM's illustrative 1/T throughput at a "
        "saturating pulse with the same assumed 0.5 U half scale."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    convert = flow(source=substrate, target=product,
                   rate=turnover * enzyme * substrate / (substrate + 0.5 * U),
                   publish_total=True)


active = cell.stock(cytosol, "active_l3hypdh", U)
substrate = cell.stock(cytosol, "trans_3_hydroxyproline", U)
route = Dehydration(enzyme=active, substrate=substrate, product=pyr2c)
# L3HYPDH forms a 2-chain enzyme. Mature L3HYPDH counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
l3hypdh_assembly = homomer(
    "L3HYPDH", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q96EM0 (L3HYPDH), RHEA:10320. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(l3hypdh_assembly.chain, 0.1 * U / T, source="Assume replacement at unit active abundance.")
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime versus 1 T turnover.")
parts: tuple[Component, ...] = (route, supply, loss)
# At fixed P2C and NADPH, add 1 U substrate. Substrate + Pyr2C + CRYM
# five-membered reduction extent recovers the initial five-carbon pulse.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U}


# L3HYPDH delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "L3HYPDH", l3hypdh_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *l3hypdh_assembly.parts)
start.update(l3hypdh_assembly.start)
