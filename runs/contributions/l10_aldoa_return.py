"""Human-GEM MAR04375, ALDOA P04075. Complete the reverse leg
omitted from the original l10_fbp2 product-poor pulse. At fixed DHAP
from ALDOB, GAP from triose exchange can now replenish FBP2 substrate
instead of entering GAPDH. Each event consumes two C3 phosphates
and returns one C6 bisphosphate. No additional ALDOA supply or
repeat of forward cleavage. ALDOB retains its original forward limit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_fbp2 import aldoa, dhap, gap, fbp


class AldolaseCondensation(Component):
    source = (
        "MAR04375 reversible balance. Assume dilute simultaneous "
        "substrate dependence with no explicit enzyme intermediate. "
        "Match the 0.5 U/T forward request in HexosePartition at unit "
        "enzyme and substrates. This chooses an illustrative 1 U "
        "DHAP*GAP/FBP ratio before allocation. No equilibrium calibration "
        "or hours/T mapping for hepatocyte lifetime PMID 29449567."
    )
    enzyme: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    hexose: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    condense = cycle(
        rate=activity * enzyme * ketone * aldehyde,
        per_cycle=[spend(1, ketone), spend(1, aldehyde), form(1, hexose)],
        publish_extent=True,
    )


route = AldolaseCondensation(enzyme=aldoa, ketone=dhap, aldehyde=gap, hexose=fbp)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
