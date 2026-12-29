"""P23258. Human gamma-TuRC cryo-EM (Wieczorek et al.,
doi:10.1016/j.cell.2019.12.007 and Consolati et al., Developmental
Cell 2020 Fig 6) supports five GCP2:GCP3 pairs plus four remaining
spokes. Assign all gamma sites to TUBG1. Treat l04_wbp11.rest as
reserved material, not a stable GCP6-free ring. Include two GCP4,
one GCP5 and accessory material in each additional set. Reserve one
of the four gamma chains for the GCP6 supplied by l04_wbp11.

Replace one rest pulse with five pairs, one accessory set and 14
folded nucleotide-bearing chains. Compare BRSK1 recruitment and
NME7 binding at limiting gamma. Count one gamma per half, two per
small complex, fourteen per rest and one per downstream gamma unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_wbp11 import rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmallComplex(Component):
    source = (
        "Assume independent equivalent sites on a GCP2:GCP3 pair. "
        "Borrow 1/(U T) assembly from GCP6 and assume 10 T single "
        "contact residence. Approximate reservation by mass action "
        "on ring-equivalent inputs. No structural order implied."
    )
    gamma: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    extras: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    allocation = share(gamma, capacity=limit * gamma, grant=proportional)
    exchange = share(half, capacity=limit * half, grant=proportional)
    use = share(small, capacity=limit * small, grant=proportional)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    first = cycle(rate=2 * on * pair * gamma, per_cycle=[move(1, pair, half), spend(1, gamma)])
    second = cycle(rate=on * half * gamma, per_cycle=[move(1, half, small), spend(1, gamma)])
    detach = cycle(rate=2 * off * small, per_cycle=[move(1, small, half), form(1, gamma)])
    release = cycle(rate=off * half, per_cycle=[move(1, half, pair), form(1, gamma)])
    reserve = cycle(rate=assembly * extras * (small / 5) * (gamma / 4),
                    per_cycle=[spend(5, small), spend(4, gamma), move(1, extras, complement)],
                    publish_extent=True)


gamma, pair, half, small, extras = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_tubg1", "gcp2_gcp3", "single_tubg1_gcp2_gcp3", "gamma_tusc", "gcp4_pair_gcp5_accessories",
    )
)
parts: tuple[Component, ...] = (
    SmallComplex(gamma=gamma, pair=pair, half=half, small=small, extras=extras, complement=rest),
    synthesis(gamma, 0 * U / T, source="Optional folded TUBG1 input."),
    degradation(gamma, 0.05 / T, source="Assume 20 T mean free lifetime and protection in complexes."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
