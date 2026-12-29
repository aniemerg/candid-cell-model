"""PMID 24284069 mammalian ESCRT-I assembly. Choose VPS37B
with MVB12A and reserve VPS37A for the existing UBAP1 route. Vary
the available partner trio at fixed TSG101. Both MGRN1 and UBAP1
see less free TSG101 during assembly. No assumption that MVB12A
can substitute for UBAP1 in endosomal cargo selection.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_mgrn1 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MvbAssembly(Component):
    source = (
        "Assume a stable 1:1:1 MVB12A VPS28 VPS37B partner equivalent "
        "per TSG101, without resolving assembly order. Borrow 1 T at "
        "unit partner and 4 T residence from l11_ubap1, with identical "
        "exchange kinetics pending isoform-specific measurements."
    )
    tsg: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    assemble = cycle(rate=binding * tsg * partners,
                     per_cycle=[move(1, tsg, assembled), spend(1, partners)], publish_extent=True)
    split = cycle(rate=release * assembled,
                  per_cycle=[move(1, assembled, tsg), form(1, partners)])


partners = cell.stock(cytosol, "mvb12a_vps28_vps37b", U)
assembled = cell.stock(cytosol, "mvb12a_escrt_i", U)
parts: tuple[Component, ...] = (MvbAssembly(tsg=client, partners=partners, assembled=assembled),)
start: dict[Stock, Quantity] = {partners: 0 * U, assembled: 0 * U}
