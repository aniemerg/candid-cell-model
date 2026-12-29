"""Human-GEM MAR08112-14, MAR07909, MAR07911 and MAR07913. Q05932 mitochondrial FPGS, separate
from the cytosolic cohort in l06_fpgs. Treat the MTO1-derived
DHF pulse as monoglutamate. Track retention and glutamate demand
without assuming that a pentaglutamate is available to enzymes
parameterized for shorter tails. Buffer H+.

RH-10580. The curated human catalytic activity of Q05932 is
tetrahydrofolyl-(gamma-L-Glu)(n) + L-glutamate + ATP, and isoform 1 is
matrix and inner membrane. Only the dihydrofolate and 10-formyl tails
were followed here, so matrix THF, which DMGDH releases and SHMT2 and
the matrix one-carbon enzymes use, never competed for this enzyme.
One THF extension step is added to the same catalytic pool, with the
same midpoints and the same competition denominator. Longer THF tails
are not resolved: unknown, not zero. Matrix THF keeps the single
policy l07_shmt2 declares for it, which now covers this draw too.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_mthfd2l import formyl
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l03_mto1 import dhf
from runs.contributions.l09_dmgdh import thf
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixLigation(Component):
    source = (
        "Borrow l06_fpgs 1 U midpoints and one addition/T per site "
        "at saturation. Assume distributive release and equal affinities "
        "for all eligible folate tails, competing for a single catalytic pool."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    f1: Stock = reads_amount(U)
    f2: Stock = reads_amount(U)
    f3: Stock = reads_amount(U)
    f4: Stock = reads_amount(U)
    f5: Stock = reads_amount(U)
    f6: Stock = reads_amount(U)
    f7: Stock = reads_amount(U)
    t1: Stock = reads_amount(U)
    t2: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = (turnover * enzyme * donor / (1 * U + donor) * atp / (1 * U + atp)
                  / (1 * U + one + two + three + four + five + six
                     + f1 + f2 + f3 + f4 + f5 + f6 + t1))
    step1 = cycle(rate=_available * one,
                  per_cycle=[move(1, one, two), spend(1, donor),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    step2 = cycle(rate=_available * two,
                  per_cycle=[move(1, two, three), spend(1, donor),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    step3 = cycle(rate=_available * three,
                  per_cycle=[move(1, three, four), spend(1, donor),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    step4 = cycle(rate=_available * four,
                  per_cycle=[move(1, four, five), spend(1, donor),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    step5 = cycle(rate=_available * five,
                  per_cycle=[move(1, five, six), spend(1, donor),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    step6 = cycle(rate=_available * six,
                  per_cycle=[move(1, six, seven), spend(1, donor),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    # Assume MTHFD2L output enters as 10-formyl-THF monoglutamate.
    extend1 = cycle(rate=_available * f1,
                    per_cycle=[move(1, f1, f2), spend(1, donor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    extend2 = cycle(rate=_available * f2,
                    per_cycle=[move(1, f2, f3), spend(1, donor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    extend3 = cycle(rate=_available * f3,
                    per_cycle=[move(1, f3, f4), spend(1, donor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    extend4 = cycle(rate=_available * f4,
                    per_cycle=[move(1, f4, f5), spend(1, donor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    extend5 = cycle(rate=_available * f5,
                    per_cycle=[move(1, f5, f6), spend(1, donor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    extend6 = cycle(rate=_available * f6,
                    per_cycle=[move(1, f6, f7), spend(1, donor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    # RHEA:10580 with n = 1. The same site and midpoints as the other
    # tails, so the split follows the amounts of the three substrates.
    thf_step = cycle(rate=_available * t1,
                     per_cycle=[move(1, t1, t2), spend(1, donor),
                                move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_fpgs", U)
two, three, four, five, six, seven = (cell.stock(matrix, f"dhf_glu{n}", U) for n in range(2, 8))
f2, f3, f4, f5, f6, f7 = (cell.stock(matrix, f"ten_formyl_thf_glu{n}", U) for n in range(2, 8))
t2 = cell.stock(matrix, "thf_glu2", U)
parts: tuple[Component, ...] = (
    MatrixLigation(enzyme=active, donor=glutamate, one=dhf, two=two, three=three, four=four,
                   f1=formyl, f2=f2, f3=f3, f4=f4, f5=f5, f6=f6, f7=f7,
                   five=five, six=six, seven=seven, t1=thf, t2=t2,
                   atp=atp_m, adp=adp_m, pi=phosphate),
    synthesis(active, 0.05 * U / T, source="Assume balanced import at one U matrix sites."),
    degradation(active, 0.05 / T, source="Borrow cytosolic FPGS free lifetime."),
)
# Newly bound glutamate = two + f2 + 2*(three + f3) + 3*(four + f4) + 4*(five + f5) + 5*(six + f6) + 6*(seven + f7).
# At equal MTHFD2L input, FPGS diverts the short donor from MTFMT.
# Track longer tails as retained C1 carriers without assigning MTFMT affinity.
# This amount also counts ATP spent and glutamate diverted from EARS2.
start: dict[Stock, Quantity] = {active: 1 * U, two: 0 * U, three: 0 * U, four: 0 * U, five: 0 * U, six: 0 * U, seven: 0 * U}
start.update({tail: 0 * U for tail in (f2, f3, f4, f5, f6, f7)})
start[t2] = 0 * U
