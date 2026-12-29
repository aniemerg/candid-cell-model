"""P11488. PMID 30068566, membrane-bound mammalian rod PDE6
interdependent model. Use the low first-occupancy activity limit.
Keep one PDE6A/B/G2 holoenzyme per state. Count one additional
GNAT1-GTP in the intermediate, two in the active state. Each
hydrolysis releases Pi and reforms one trimer with bound GDP as
in l03_rho, which owns the closed rod transducin cohort.

Vary the transducin pulse at fixed retinal and PDE6. Compare CNGB1
influx and GMP supply to GUK1. Use l08_cngb1 rapid equilibration
of outer segment nucleotides with bulk. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_rho import cilium, trimer, active, phosphate_c
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import cgmp
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RodPde(Component):
    source = (
        "Assume 1/T GTP hydrolysis per bound GNAT1 as for free active "
        "transducin. Model weaker second binding with half the capture "
        "coefficient and release only by hydrolysis. Use illustrative "
        "unit encounter rates and 1/T dilute cGMP loss at 1 U activated PDE6."
    )
    enzyme: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    clearance = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=binding * enzyme * alpha, per_cycle=[move(1, enzyme, one), spend(1, alpha)])
    second = cycle(rate=binding * one * alpha / 2, per_cycle=[move(1, one, two), spend(1, alpha)])
    deactivate = cycle(rate=2 * reset * two,
                       per_cycle=[move(1, two, one), form(1, resting), form(1, pi)], publish_extent=True)
    recover = cycle(rate=reset * one, per_cycle=[move(1, one, enzyme), form(1, resting), form(1, pi)])
    hydrolyze = flow(source=cyclic, target=linear, rate=clearance * two * cyclic, publish_total=True)


free, single, double = (
    cell.stock(cilium, label, U) for label in ("rod_pde6", "rod_pde6_gt_gtp", "rod_pde6_two_gt_gtp")
)
parts: tuple[Component, ...] = (
    RodPde(enzyme=free, one=single, two=double, alpha=active, resting=trimer, pi=phosphate_c,
           cyclic=cgmp, linear=gmp),
    Access(pool=free).named("rod_pde6_access"),
    Access(pool=single).named("rod_pde6_single_access"),
    Access(pool=active).named("rod_gnat1_gtp_access"),
    synthesis(free, 0 * U / T, source="Optional delivery of assembled rod PDE6."),
    degradation(free, 0.1 / T, source="Borrow free retinal cyclase lifetime. Protect occupied enzyme."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, single, double)}
