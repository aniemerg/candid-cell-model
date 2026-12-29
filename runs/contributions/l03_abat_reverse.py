"""Human-GEM MAR04330 P80404 RHEA:30702. Reverse the two
existing half reactions l01_abat.donate and l12_upb1.donate.
Use the UPB1 malonate semialdehyde rather than the C4 succinate
semialdehyde. The GABA branch can also populate the same PMP sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_abat import plp, pmp, glutamate, alpha_ketoglutarate
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_upb1 import imported, aldehyde


class BetaAlanineReturn(Component):
    source = (
        "Assume reverse coefficients match each forward limb, "
        "1/(U T) for glutamate and 0.5/(U T) for C3 transfer. "
        "Preserve PLP and PMP occupancy without fitting equilibrium."
    )
    plp: Stock = reads_amount(U)
    pmp: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    accept = parameter(1 / (U * T), nonnegative=True)
    donate = parameter(0.5 / (U * T), nonnegative=True)
    capture = cycle(rate=accept * plp * glutamate,
                    per_cycle=[move(1, plp, pmp), move(1, glutamate, keto)], publish_extent=True)
    regenerate = cycle(rate=donate * pmp * aldehyde,
                       per_cycle=[move(1, pmp, plp), move(1, aldehyde, amino)], publish_extent=True)


parts: tuple[Component, ...] = (
    BetaAlanineReturn(plp=plp, pmp=pmp, glutamate=glutamate, keto=alpha_ketoglutarate,
                      aldehyde=aldehyde, amino=imported),
    Access(pool=pmp).named("abat_pmp_access"),
)
# At fixed GABA vary malonate semialdehyde. Each transferred
# amino group leaves PMP for beta-alanine or shared glutamate.
start: dict[Stock, Quantity] = {}
