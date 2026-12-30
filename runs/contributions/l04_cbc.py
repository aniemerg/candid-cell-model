"""Complete the finite CBC supply upstream of nuclear cap capture.

R-HSA-77094 specifies one CBP20 and one CBP80. The human structure
(PMID 11545740) supports a heterodimer binding a single cap. Assume
assembly persists over the short observation period. Reuse intact CBC
after release. No affinity, subunit turnover or preference for RNA class
inferred. Only extra free subunit pulses are tracked here.

At matched Am and short RNA inputs compare 0.1 vs 1 U free CBP20
against 0.5 U CBP80. Follow free CBC, SRRT recruitment, TAP loading
and cap delivery to nuclear decay. Include assembly extent alongside
existing initial CBC when counting shared heterodimers, including
those retained on RNA. Each free subunit falls by that same extent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_srrt import free
from runs.nuclear_inventory import cell, nucleus


class CbcAssembly(Component):
    source = "R-HSA-77094. Borrow 1/T capture at unit partners from SRRT recruitment."
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * small * large,
        per_cycle=[spend(1, small), spend(1, large), form(1, dimer)],
        publish_extent=True,
    )


cbp20 = cell.stock(nucleus, "free_ncbp2", U)
cbp80 = cell.stock(nucleus, "free_ncbp1", U)
assembly = CbcAssembly(small=cbp20, large=cbp80, dimer=free)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {cbp20: 0 * U, cbp80: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=cbp80).named("bl_l04_cbc_cbp80_access"),
)
