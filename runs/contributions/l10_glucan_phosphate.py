"""R-HSA-3781024. Compare glycogen available to phosphorylase and
phosphate release as laforin varies at matched GYG1-GYS1 activity.
One UDP-glucose supplies one marked residue plus UMP. After repair
the two donor phosphates reside in UMP and free Pi. No free G1P
or extra ATP enters this addition.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_laforin import marked
from runs.contributions.l02_dolichol import ump
from runs.contributions.l10_glycogen import complex_gys1, extension, udp_glucose


class GlucanSideReaction(Component):
    source = (
        "PMID 21356517 glycogen synthase transfers the beta phosphate "
        "of UDP-glucose roughly once per 10000 additions. Use one "
        "side event per 9999 normal events sharing donor availability. "
        "Pool C2 and C3 monoesters. No C6 assignment. Assume preprimed "
        "ends with PTG permissive and no dependence on its occupancy "
        "beyond regulation of active synthase. Only GYS1 here."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ratio = parameter(1 / 9999, nonnegative=True)
    incorporate = cycle(rate=ratio * extension.activity * enzyme * donor,
                        per_cycle=[move(1, donor, product), form(1, released)], publish_extent=True)


parts: tuple[Component, ...] = (
    GlucanSideReaction(enzyme=complex_gys1, donor=udp_glucose, product=marked, released=ump),
)
start: dict[Stock, Quantity] = {}
