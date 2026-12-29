"""Optional new IFT-A cohort upstream of TULP3 loading and CPLANE.

Reactome R-HSA-5617829. Human structures doi:10.1038/s41422-023-00778-3
support core IFT144/140/122 and peripheral IFT139/121/43 memberships.
Use these as putative assembly intermediates. Order and cytosolic location
are assumptions. Compare equal TULP3 and surface receptor pulses at
different IFT43 input. Count completed IFT-A as two complementary
inventories, one core site and one peripheral unit, never two complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_tulp3 import core
from runs.contributions.l12_cplane import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IftaTrimer(Component):
    source = (
        "Effective completion at one of each subunit, assuming rapid "
        "unresolved encounter steps. Choose one T at unit input, matching "
        "TULP3 loading. Assume stable proteins over this pulse."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    build = cycle(rate=assembly * first * second * third,
                  per_cycle=[spend(1, first), spend(1, second), spend(1, third), form(1, trimer)])


class IftaCompletion(Component):
    source = (
        "Assume paired maturation required for this added cohort only. "
        "At completion hand off both subunit groups to their respective "
        "existing pools. Subsequent co-movement is unresolved."
    )
    head: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=pairing * head * base,
                   per_cycle=[spend(1, head), spend(1, base), form(1, site), form(1, peripheral)],
                   publish_extent=True)


wdr19, ift140, ift122, ttc21b, wdr35, ift43, head, base = (
    cell.stock(cytosol, "ift_a_new_" + label, U)
    for label in ("wdr19", "ift140", "ift122", "ttc21b", "wdr35", "ift43", "core", "periphery")
)
parts: tuple[Component, ...] = (
    IftaTrimer(first=wdr19, second=ift140, third=ift122, trimer=head).named("ift_a_core_assembly"),
    IftaTrimer(first=ttc21b, second=wdr35, third=ift43, trimer=base).named("ift_a_peripheral_assembly"),
    IftaCompletion(head=head, base=base, site=core, peripheral=available),
)
# Each supplied chain equals free + its trimer + cumulative completion.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (wdr19, ift140, ift122, ttc21b, wdr35, ift43, head, base)
}
