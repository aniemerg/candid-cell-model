"""Q9HBX8 GO:0004888, PMID 22615920. HEK293T LGR6 competition
IC50 for RSPO2 was 0.5 nM. Wnt3a reporter potentiation motivates an
effective increase in accessible Frizzled at fixed free LRP6. This
hypothesis lumps receptor turnover. Neither a direct LGR6-WNT3A
interaction nor a quantitative conversion of reporter to occupancy.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_dkk1 import receptor
from runs.contributions.l03_porcn import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpondinPulse(Component):
    source = (
        "Assume closed surface cohorts with 1:1 occupancy, DKK1-like "
        "encounter and release. IC50 does not establish Kd in U. "
        "Double baseline WNT3A capture at unit occupied LGR6, allocating "
        "LRP6 at the sum of basal Wnt and DKK1 unit-input hazards."
    )
    ligand: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    wnt: Stock = reads_amount(U)
    lrp: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(1 / (U * T), nonnegative=True)
    boost = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(lrp, capacity=ceiling * lrp, grant=proportional)
    bind = cycle(rate=binding * ligand * free,
                 per_cycle=[spend(1, ligand), spend(1, free), form(1, occupied)])
    unbind = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, free), form(1, ligand)])
    capture = cycle(rate=(basal + boost * occupied) * wnt * lrp,
                    per_cycle=[spend(1, wnt), spend(1, lrp), form(1, engaged)],
                    publish_extent=True)
    detach = cycle(rate=release * engaged,
                   per_cycle=[spend(1, engaged), form(1, lrp), form(1, wnt)])


ligand, free, occupied, engaged = (
    cell.stock(cytosol, name, U) for name in
    ("external_rspo2", "surface_lgr6", "rspo2_lgr6", "surface_wnt3a_fzd_lrp6")
)
pulse = SpondinPulse(ligand=ligand, free=free, occupied=occupied, wnt=outside,
                     lrp=receptor, engaged=engaged)
parts: tuple[Component, ...] = (pulse,)
# At fixed WNT3A secretion compare 0 vs 1 U RSPO2 for DKK1 access.
# Include engaged once in the LRP6 and secreted acylated ligand balances.
start: dict[Stock, Quantity] = {ligand: 0 * U, free: 1 * U, occupied: 0 * U, engaged: 0 * U}
