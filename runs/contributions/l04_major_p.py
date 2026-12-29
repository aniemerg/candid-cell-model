"""CPX-26479 and doi:10.1038/s41422-019-0143-x. The resolved
P cohort contains PRKRIP1, SLU7, CDC40 and already docked DHX8.
Return all four at exon release, including PRKRIP1 as part of a
matched allotment. Earlier recycling of other set members unresolved.
Bypass the late DHX8 capture route for this cohort. EJC availability
and U5/U6 recycling remain handled by their existing owners.

Compare low and unit ATP on an equal resolved P pulse for free DHX8,
late factor availability and ILS disposal. Count one junction and
one intron opportunity separately through release. One illustrative
ATP per event with rapid nuclear exchange and water implicit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_major_star as star, l04_dhx8 as release, l04_pre_star as docking
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c


class CompletePRelease(Component):
    source = "Borrow 0.5 T P residence at 1 U ATP from JunctionRelease."
    assembled: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    slu7: Stock = reads_amount(U)
    prp17: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    lariat: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    exit_p = cycle(
        rate=activity * assembled * atp,
        per_cycle=[spend(1, assembled), form(1, enzyme), form(1, late), form(1, slu7),
                   form(1, prp17), form(1, junction), form(1, lariat), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


route = CompletePRelease(assembled=star.ligated, enzyme=release.active, late=docking.partners,
                         slu7=release.slu7, prp17=release.cdc40, junction=release.released,
                         lariat=release.ils, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
