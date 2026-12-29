"""Human-GEM MAR00057 adds the return direction. PMC9792894
supports free CoA countertransport. Preserve the forward reaction
and inserted AT-1 turnover in l02_slc33a1. Treat carrier amount
as active dimer equivalents. Reverse exchange is an assumption
from the reconstruction, not an observed net ER efflux.

At fixed luminal acetyl-CoA compare ATase capture and availability
for cytosolic NAA80 as free cytosolic CoA varies. One acetyl unit
returns per free CoA entering the lumen. Total CoA across free and
acetylated forms stays constant on each side during exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc33a1 import carrier, coa, donor, lumen_coa, lumen_donor
from runs.contributions.l09_turnover import Access


class DonorReturn(Component):
    source = (
        "Match dilute AT-1 forward exchange coefficient at equal effective "
        "volumes, buffered countercharge and unit exchange equilibrium "
        "constant. Use 2/T luminal access shared with the ATase cohort."
    )
    sites: Stock = reads_amount(U)
    acetyl_er: Stock = reads_amount(U)
    free_er: Stock = reads_amount(U)
    acetyl_c: Stock = reads_amount(U)
    free_c: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=exchange * sites * acetyl_er * free_c,
        per_cycle=[move(1, acetyl_er, acetyl_c), move(1, free_c, free_er)], publish_extent=True,
    )


route = DonorReturn(sites=carrier, acetyl_er=lumen_donor, free_er=lumen_coa,
                    acetyl_c=donor, free_c=coa)
parts: tuple[Component, ...] = (route, Access(pool=lumen_donor).named("er_acetyl_coa_access"))
start: dict[Stock, Quantity] = {}
