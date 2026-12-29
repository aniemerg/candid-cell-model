"""Human-GEM MAR04152 RHEA:17664 PMID 9765291. Select Q9P2R7
with P53597 for the matrix adenine nucleotide reaction. Preserve
the GDP-specific heterodimer in l03_suclg1. Reverse the forward
l10_sucla2 stoichiometry with the same pool of assembled enzyme.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_itaconate import acid as itaconate, incoming
from runs.contributions.l10_sucla2 import ligase, active, succinyl, succinate, atp_m, adp_m, coa, phosphate


class AtpDrivenLigation(Component):
    source = (
        "Borrow SUCLG2 reverse occupancy scales of 0.5 U, one "
        "turnover/T at saturation and permissive Mg. Reserve the "
        "l10_sucla2 forward request first. MAR08663 itaconate and "
        "itaconyl use the remaining sites with tenfold weaker assumed "
        "binding as in l03_suclg1. No equilibrium fit."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    weight = parameter(0.1, nonnegative=True)
    k = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    _phosphorylation = adp / (adp + ligase.k_adp) * pi / (pi + ligase.k_pi)
    _busy = acyl / (acyl + ligase.k_donor) * _phosphorylation
    _load = coa / (half + coa) * atp / (half + atp) / (half + acid + weight * alternative)
    _use = _load * (acid + weight * alternative)
    _release = weight * ester / (ligase.k_donor + weight * ester) * _phosphorylation
    _remaining = k * enzyme * (1 - _busy) / (1 + _use * _release)
    charge = cycle(rate=_remaining * _load * weight * alternative,
                   per_cycle=[move(1, coa, ester), move(1, atp, adp), form(1, pi),
                              spend(1, alternative)], publish_extent=True)
    recover = cycle(rate=_remaining * _release,
                    per_cycle=[move(1, ester, coa), move(1, adp, atp), spend(1, pi),
                               form(1, alternative)], publish_extent=True)
    ligate = cycle(rate=_remaining * _load * acid,
                   per_cycle=[move(1, coa, acyl), move(1, atp, adp), form(1, pi), spend(1, acid)], publish_extent=True)


parts: tuple[Component, ...] = (
    AtpDrivenLigation(enzyme=active, acid=succinate, acyl=succinyl, coa=coa,
                      atp=atp_m, adp=adp_m, pi=phosphate, alternative=itaconate, ester=incoming),
)
# At equal succinate supply vary ATP and compare ALAS1 with
# complex II. Each reverse turn retains C4 and binds one CoA.
start: dict[Stock, Quantity] = {}
