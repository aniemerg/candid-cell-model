"""Compare NAD availability to LDH and peroxide input to catalase
at fixed isomer total, varying oxygen. Keep ordinary 1,4-NADH out.
Sum both enzyme redox states. Each NAD recovered reduces one flavin,
each flavin reoxidation supplies one peroxide. Closed enzyme pulse.

Q5VYX0 RHEA:40395. Conditional intracellular full-length holoenzyme
with cytosolic access assumed. Exclude secreted protein, since PMID
25910647 found urinary renalase lacked FAD. No inferred isomer source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FlavinRecovery(Component):
    source = (
        "PMID 25531177 human renalase flavin reduction by 2- and "
        "6-dihydroNAD at 850 and 230 per second. Use only their ratio "
        "for the reductive half-reaction. Assume equal 1 U saturation "
        "scales with competitive occupancy, slower reduction set to "
        "1/T and reoxidation at 1/T at unit oxygen. Protons buffered."
    )
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    slow = parameter(1 / T, nonnegative=True)
    relative = parameter(850 / 230, nonnegative=True)
    regeneration = parameter(1 / (U * T), nonnegative=True)
    _rate = slow * oxidized / (1 * U + two + six)
    repair_two = cycle(rate=relative * _rate * two,
                       per_cycle=[move(1, two, product), move(1, oxidized, reduced)], publish_extent=True)
    repair_six = cycle(rate=_rate * six,
                       per_cycle=[move(1, six, product), move(1, oxidized, reduced)], publish_extent=True)
    reset = cycle(rate=regeneration * reduced * gas,
                  per_cycle=[move(1, reduced, oxidized), spend(1, gas), form(1, peroxide)],
                  publish_extent=True)


active, reduced, two, six = states = tuple(cell.stock(cytosol, name, U) for name in (
    "rnls_fad", "rnls_fadh2", "dihydro_nad_1_2", "dihydro_nad_1_6",
))
parts: tuple[Component, ...] = (
    FlavinRecovery(oxidized=active, reduced=reduced, two=two, six=six, product=nad,
                   gas=oxygen, peroxide=cytosolic),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l06_rnls_active_access"),
)
