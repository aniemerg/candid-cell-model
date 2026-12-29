"""Q8N4Q1, Cell Metab S1550413115004106. CHCHD4 promotes the
MICU1:MICU2 disulfide in the mitochondrial intermembrane space.
Count one oxidized CHCHD4 per disulfide, explicitly retaining
the mixed intermediate before resolution. l02_gfer reoxidizes it.

Track one optional EMRE-containing pore receiving a sensor pair
before admission to the effective MICU-regulated cohort. Separate
from l03_smdt1 pores that already carry MICUs. Admission represents
completion of assembly, not permanent occlusion. Preserve the
shared calcium gate for reversible opening. Do not infer that
unregulated pores cannot conduct. Omit their flux during assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l03_uniporter import channels
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class SensorDisulfide(Component):
    source = (
        "Adopt TIM9 1/(U T) oxidation and EMRE unit assembly "
        "scale. Select ordered MICU1 capture and MICU2 resolution "
        "under permissive calcium. Use matrix as IMS index. Closed "
        "inputs. PMID 35579278 total CHCHD4 does not fix free oxidant."
    )
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    resolution = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * first * ox,
                    per_cycle=[move(1, first, mixed), spend(1, ox)])
    resolve = cycle(rate=resolution * mixed * second,
                    per_cycle=[move(1, mixed, sensor), spend(1, second), form(1, red)], publish_extent=True)
    complete = cycle(rate=assembly * sensor * pore,
                     per_cycle=[move(1, pore, active), spend(1, sensor)], publish_extent=True)


first, second, mixed, sensor, pore = states = tuple(cell.stock(matrix, name, U) for name in (
    "ims_micu1", "ims_micu2", "ims_chchd4_micu1", "ims_micu1_ss_micu2", "mcu_emre_waiting_micu",
))
parts: tuple[Component, ...] = (
    SensorDisulfide(ox=oxidized, red=reduced, first=first, second=second,
                    mixed=mixed, sensor=sensor, pore=pore, active=channels),
)
# Replace a channel fraction by pore and both MICUs. Compare calcium
# entry and TIM9 oxidation across MICU2 inputs. Include mixed once
# in both CHCHD4 and MICU1 totals, one sensor pair per completion.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
