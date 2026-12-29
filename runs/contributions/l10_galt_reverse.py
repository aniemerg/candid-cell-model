"""At fixed cytosolic UDP-Gal, glucose-1-P from glycogen can
discharge UMP-GALT and return UDP-Glc to glycogen synthase.
Compare the two reverse extents with and without glucose-1-P.
Count held + free sites and include held in total uridyl groups.
Each half reaction retains one hexose and one enzyme site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_galt import free, held, gal1p, udp_galactose
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glycogen import udp_glucose


class ReverseGaltTransfer(Component):
    source = (
        "Human-GEM MAR04131, P07902. Human homodimer structure with "
        "covalent UMP and Glc-1-P PMID 27005423. Reuse l03_galt's "
        "closed 0.1 U site cohort. Match its two dilute second order "
        "coefficients for unit equilibrium ratios absent measured "
        "reverse rates. Allocate each site form across both directions."
    )
    vacant: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    glc: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    discharge = parameter(1 / (U * T), nonnegative=True)
    load = cycle(
        rate=capture * vacant * donor,
        per_cycle=[move(1, vacant, loaded), move(1, donor, gal)], publish_extent=True,
    )
    release = cycle(
        rate=discharge * loaded * glc,
        per_cycle=[move(1, loaded, vacant), move(1, glc, product)], publish_extent=True,
    )


reverse = ReverseGaltTransfer(
    vacant=free, loaded=held, donor=udp_galactose, gal=gal1p, glc=g1p, product=udp_glucose,
)
parts: tuple[Component, ...] = (
    reverse, Access(pool=free).named("vacant_galt_access"), Access(pool=held).named("ump_galt_access"),
)
start: dict[Stock, Quantity] = {}
