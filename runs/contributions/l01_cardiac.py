"""Optional cardiac cohort, distinct from cytoplasmic beta-actin.

Supply preassembled blocked units and compare calcium pulses at fixed ATP.
Blocked + permissive conserves regulatory units, free Ca + permissive
conserves the exchangeable Ca cohort. Only the shared ATP demand leaves
this module. No conversion from occupancy to force or beat frequency.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CardiacGate(Component):
    source = (
        "R03 CPX-3280 Description and 1:1:1 roster. PMID 8557674, labeled "
        "cardiac TnC in vitro, one regulatory calcium site. Lump the observed "
        "multiple transitions. At 1 U free Ca assume equal opening and "
        "closing hazards of 1/T, not a translation of isolated protein kinetics."
    )
    calcium: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    expose = cycle(rate=binding * closed * calcium,
                   per_cycle=[spend(1, closed), spend(1, calcium), form(1, permissive)])
    mask = cycle(rate=release * permissive,
                 per_cycle=[spend(1, permissive), form(1, closed), form(1, calcium)])


class CardiacMotor(Component):
    source = (
        "Yamada et al. doi:10.1038/s41467-019-14008-1 human cardiac thin "
        "filament cryo-EM. One tropomyosin spans seven actins. Treat all "
        "seven as potential encounters upon unmasking, without explicit "
        "strong binding or cooperative activation. One ATP per completed "
        "cycle, phosphate implicit. Assume dilute encounters at 0.1/(U² T) "
        "per head, site and ATP, giving 0.7 U/T at 1 U each of open units, "
        "heads and ATP before allocation to competing demands."
    )
    units: Stock = reads_amount(U)
    heads: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    encounter = parameter(0.1 / (U * U * T), nonnegative=True)
    hydrolyze = flow(source=atp, target=adp, rate=encounter * heads * (7 * units) * atp,
                     publish_total=True)


calcium = cell.stock(cytosol, "exchangeable_calcium", U)
blocked = cell.stock(cytosol, "cardiac_thin_unit_blocked", U)
permissive = cell.stock(cytosol, "cardiac_thin_unit_ca", U)
heads = cell.stock(cytosol, "cardiac_myosin_active_heads", U)
gate = CardiacGate(calcium=calcium, closed=blocked, permissive=permissive)
motor = CardiacMotor(units=permissive, heads=heads, atp=atp_c, adp=adp_c)
# Effective supply balances retirement at 1 U over a slow 100 T lifetime
# in this illustrative cardiac background. No sarcomeric substrate by default.
supply = synthesis(heads, 0.01 * U / T, source="Assume steady incorporation of competent heads.")
loss = degradation(heads, 0.01 / T, source="Assume head retirement slow relative to Ca gating.")
parts: tuple[Component, ...] = (gate, motor, supply, loss)
start: dict[Stock, Quantity] = {heads: 1 * U, blocked: 0 * U, permissive: 0 * U, calcium: 0 * U}
