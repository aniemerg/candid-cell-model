"""Optional neuronal surface pulse. Compare equal GluN1/2B channels
at different STEP61 amounts. Count two of each subunit in each surface
or internalized tetramer, and one tracked Y1472 phosphate per initially
marked channel. Calcium entry transfers bath material to cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l03_grin1 as nmda
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StepInternalization(Component):
    source = (
        "PMID 20427654 and PMC4987792, neuronal STEP61 and GluN2B "
        "Y1472-dependent surface retention. Model effective removal of "
        "the last mark with one phosphate released. Pool AP2 recruitment "
        "and internalization, assume 2 T per step at unit active STEP61. "
        "No recycling during pulse. PMC6080888, recombinant GluN1/2B "
        "saturating open probability about 0.1. Borrow l03_grin1 rapid "
        "ligand occupancy, voltage assumption and open Ca throughput. "
        "Assume unchanged gating until internalization."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    probability = parameter(0.1, within=(0, 1))
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    _both = glutamate / (glutamate + 1 * U) * glycine / (glycine + 1 * U)
    erase = cycle(rate=activity * enzyme * marked,
                  per_cycle=[move(1, marked, exposed), form(1, pi)], publish_extent=True)
    remove = flow(source=exposed, target=internal, rate=uptake * exposed, publish_total=True)
    entry = flow(source=bath, target=calcium,
                 rate=conductance * bath * probability * _both * _both * (marked + exposed),
                 publish_total=True)


active, marked, exposed, internal = (
    cell.stock(cytosol, name, U) for name in (
        "membrane_active_step61", "surface_glun12b_py1472", "surface_glun12b", "internal_glun12b",
    )
)
parts: tuple[Component, ...] = (
    StepInternalization(enzyme=active, marked=marked, exposed=exposed, internal=internal,
                        pi=phosphate_c, glutamate=nmda.outside, glycine=nmda.glycine,
                        bath=nmda.bath, calcium=nmda.calcium),
    synthesis(active, 0 * U / T, source="Optional synapse-accessible STEP61 supply."),
    degradation(active, 0.05 / T, source="Assume effective lifetime tenfold uptake time."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, marked, exposed, internal)}
