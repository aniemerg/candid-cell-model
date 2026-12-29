"""Human-GEM MAR05411. doi:10.1038/s41586-026-11182-3,
cardiac mitochondrial MCT1 and matrix LDHB, mouse functional
evidence and human myocardial localization. Conditional cardiac
pulse only. No partition from whole-hepatocyte MCT1 data.

At fixed MPC compare PDC substrate and respiratory NADH as
matrix LDHB varies. Transport conserves lactate across faces,
spending one gradient unit per net entry. Oxidation converts one
lactate to one pyruvate, reducing one NAD. Buffer chemical protons.
No cytosolic NAD transfer. Assume low product loading and rapid
PDC and respiratory consumption over the oxidation pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import gradient, nad, nadh, substrate
from runs.contributions.l06_ldh4 import lactate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CardiacLactate(Component):
    source = (
        "Rapid outer membrane passage. Borrow 3.5 U lactate midpoint "
        "from peroxisomal MCT1, 2/T capacity and 8 U gradient reference "
        "from MPC. Assume equal volumes, symmetric substrate occupancy "
        "and buffered matrix protons. Treat gradient as finite drive "
        "units, not measured pH. Match LDHBx unit-input oxidation scale."
    )
    transporter: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(3.5 * U, within=(0.001, 1000))
    reference = parameter(8 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _scale = turnover * transporter / (half + cyt + local) / (drive + reference)
    uptake = cycle(rate=_scale * cyt * drive,
                   per_cycle=[move(1, cyt, local), spend(1, drive)], publish_extent=True)
    release = cycle(rate=_scale * local * reference,
                    per_cycle=[move(1, local, cyt), form(1, drive)], publish_extent=True)
    oxidize = cycle(rate=activity * enzyme * local * oxidized,
                    per_cycle=[move(1, local, keto), move(1, oxidized, reduced)], publish_extent=True)


carrier = cell.stock(matrix, "inner_membrane_mct1", U)
enzyme = cell.stock(matrix, "active_ldhb_tetramer", U)
local = cell.stock(matrix, "l_lactate", U)
route = CardiacLactate(transporter=carrier, enzyme=enzyme, cyt=lactate, local=local,
                       drive=gradient, keto=substrate, oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    route,
    *(process for pool in (carrier, enzyme) for process in (
        synthesis(pool, 0 * U / T, source="Optional mature cardiac mitochondrial pulse."),
        degradation(pool, 0.05 / T, source="Borrow illustrative organelle MCT1 residence."),
    )),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, enzyme: 0 * U, local: 0 * U}
