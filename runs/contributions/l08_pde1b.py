"""Q01064 RHEA:14653. Optional human PDE1B, PMID 14687666.
PMC1383661 summarizes Km ranges of 7–24 µM cAMP for PDE1B
and 1–5 µM cGMP for PDE1 enzymes. Use interior examples 15 and
3 µM at PDE4C's 1 µM/U scale. No splice-specific rates inferred.

Vary cGMP at fixed cAMP and calcium pulses. Compare PKA activation
and GUK1 recovery. Each hydrolysis returns one matching monophosphate.
Count four Ca and one MSRA-repaired calmodulin per active PDE site.
Track site equivalents. Retirement follows calmodulin release only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_msra import repaired
from runs.contributions.l08_pde9a import amp, camp, gmp, cgmp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PdeOneB(Component):
    source = (
        "Track CaM-dependent activity only. Borrow MYLK2 first-encounter "
        "loading approximation and 2 T active dwell. Assume equal 1/T "
        "saturated turnovers, competitive occupancy as in PDE9A, "
        "buffered water, divalent cofactors and protons."
    )
    available: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    guanyl: Stock = reads_amount(U)
    adenyl: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    kg = parameter(3 * U, within=(0.001, 1000))
    ka = parameter(15 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    activate = cycle(rate=binding * available * cam * ca,
                     per_cycle=[move(1, available, active), spend(1, cam), spend(4, ca)])
    reset = cycle(rate=release * active,
                  per_cycle=[move(1, active, available), form(1, cam), form(4, ca)])
    _rate = turnover * active / (1 + guanyl / kg + adenyl / ka)
    clear_g = flow(source=guanyl, target=gmp, rate=_rate * guanyl / kg, publish_total=True)
    clear_a = flow(source=adenyl, target=amp, rate=_rate * adenyl / ka, publish_total=True)


free = cell.stock(cytosol, "available_pde1b", U)
active = cell.stock(cytosol, "pde1b_ca4_cam", U)
route = PdeOneB(available=free, active=active, ca=calcium, cam=repaired, guanyl=cgmp, adenyl=camp,
                gmp=gmp, amp=amp)
parts: tuple[Component, ...] = (
    route, Access(pool=free).named("pde1b_access"),
    synthesis(free, 0 * U / T, source="Optional competent PDE1B pulse."),
    degradation(free, 0.05 / T, source="Assume PDE4A 20 T residence and 2/T free site access."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
