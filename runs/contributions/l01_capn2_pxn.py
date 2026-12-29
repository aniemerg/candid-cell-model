"""Compare intact two-site PXN marking and IPP occupancy under a
calcium pulse at matched calpain supply. Each cut yields one of each
fragment, so reconstruct parental PXN with intact species plus either
fragment lineage. Count each bound piece as one IPP contact.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_parva_pxn import PaxillinContact, pxn, free
from runs.contributions.l09_calpain import active, cleavage
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PaxillinSplit(Component):
    source = (
        "PMID 21270128, calpain cleavage between paxillin LD1 and LD2. "
        "Assign to CAPN2:CAPNS1 as in talin cleavage and borrow its "
        "1 T transfer at unit enzyme. Restrict to accessible unmarked "
        "PXN and omit further processing. Splitting separates Tyr31 and "
        "Tyr118, precluding the intact two-mark route. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    relative = parameter(1, nonnegative=True)
    cut = cycle(rate=relative * cleavage.activity * enzyme * intact,
                per_cycle=[spend(1, intact), form(1, first), form(1, second)], publish_extent=True)


class FragmentContact(PaxillinContact):
    source = (
        "PMID 18940607. Assume LD1 and remaining LD2/4 can independently "
        "contact PARVA after cleavage. One IPP per piece, parent contact "
        "kinetics, no beta1 capture while a fragment remains bound."
    )


first, second, held_n, held_c = (
    cell.stock(cytosol, name, U) for name in (
        "calpain_pxn_n", "calpain_pxn_c", "ipp_pxn_n", "ipp_pxn_c",
    )
)
parts: tuple[Component, ...] = (
    PaxillinSplit(enzyme=active, intact=pxn, first=first, second=second),
    FragmentContact(partner=first, scaffold=free, occupied=held_n).named("ipp_pxn_ld1"),
    FragmentContact(partner=second, scaffold=free, occupied=held_c).named("ipp_pxn_ld24"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, held_n, held_c)}
