"""Two charge contexts with similar low-substrate efficiencies.

Q7Z7M9. PMC10629720 Table 2, human GalNAc-T5 with threonine
reporters. For +6 versus +3, Km is 629 vs 1520 micromolar and
kcat 120 vs 265 per minute. Retain both half-responses at assumed
1 mM per U and the turnover ratio. Use reporters independently of
native site identities. No extrapolation to serine efficiency.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_galnt1 import donor, initiated
from runs.contributions.l02_galnt16 import MucinInitiation
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class ChargeContextChoice(MucinInitiation):
    source = (
        "Reuse GALNT16 competition law and 1/T saturated reference "
        "at unit donor. Here peptide and primed denote two initially "
        "bare charge classes, respectively +6 and +3. Assume both "
        "new O sites can enter the shared core 1 pathway. Mn buffered."
    )


active = golgi_stock("active_galnt5")
plus_six = golgi_stock("galnt5_plus_six_reporter")
plus_three = golgi_stock("galnt5_plus_three_reporter")
route = ChargeContextChoice(enzyme=active, peptide=plus_six, primed=plus_three,
                            donor=donor, released=udp, product=initiated,
                            plain_half=0.629 * U, primed_half=1.52 * U, relative=265 / 120)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced Golgi delivery at 1 U."),
    degradation(active, 0.05 / T, source="Borrow T16 illustrative 20 T lifetime."),
)
# Compare UDP-GalNAc remaining for GALNT1 and C1GALT1 extension
# after equal dilute or concentrated single-class pulses. Count one
# UDP per initiated site. Larger Km accompanies larger turnover.
start: dict[Stock, Quantity] = {active: 1 * U, plus_six: 0 * U, plus_three: 0 * U}
