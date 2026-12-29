"""Human-GEM MAR04152 RHEA:17664 PMID 9765291. Select Q9P2R7
with P53597 for the matrix adenine nucleotide reaction. Preserve
the GDP-specific heterodimer in l03_suclg1. Reverse the forward
l10_sucla2 stoichiometry with the same pool of assembled enzyme.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_sucla2 import active, succinyl, succinate, atp_m, adp_m, coa, phosphate


class AtpDrivenLigation(Component):
    source = (
        "Borrow SUCLG2 reverse occupancy scales of 0.5 U, one "
        "turnover/T at saturation and permissive Mg. Assume low "
        "opposing occupancy. Gross opposing rates are independent "
        "and unsuitable for equilibrium inference."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    ligate = cycle(rate=k * enzyme * acid / (half + acid) * coa / (half + coa) * atp / (half + atp),
                   per_cycle=[move(1, coa, acyl), move(1, atp, adp), form(1, pi), spend(1, acid)], publish_extent=True)


parts: tuple[Component, ...] = (
    AtpDrivenLigation(enzyme=active, acid=succinate, acyl=succinyl, coa=coa,
                      atp=atp_m, adp=adp_m, pi=phosphate),
)
# At equal succinate supply vary ATP and compare ALAS1 with
# complex II. Each reverse turn retains C4 and binds one CoA.
start: dict[Stock, Quantity] = {}
