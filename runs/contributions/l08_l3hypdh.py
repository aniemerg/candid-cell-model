"""Supply the five-membered ketimine of the existing CRYM reaction."""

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
supply = synthesis(active, 0.1 * U / T, source="Assume replacement at unit active abundance.")
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime versus 1 T turnover.")
parts: tuple[Component, ...] = (route, supply, loss)
# At fixed P2C and NADPH, add 1 U substrate. Substrate + Pyr2C + CRYM
# five-membered reduction extent recovers the initial five-carbon pulse.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U}


# L3HYPDH (UniProt Q96EM0, RHEA:10320) supplies the cytosol pool read by Dehydration.
# Assume effective cytosolic competence at chain release. Direct one chain to the free pool
# before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "L3HYPDH", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
