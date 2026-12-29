"""JBC PII S0021925818984309, osteoclast attachment to purified bone
sialoprotein through alphaV-beta3. PMID 18620053 supports the preceding
collagen association. Test simultaneous access to one integrin site
on collagen-retained IBSP. No change to collagen kinetics when free.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_ibsp import bound
from runs.contributions.l02_tenascin import engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BoneContact(Component):
    source = (
        "Assume ordered release of integrin before collagen and matrix "
        "before talin. Borrow tenascin 1 T capture at unit inputs and "
        "2 T residence. Keep the 13 nM collagen affinity separate from "
        "unknown integrin affinity. No mineral binding in this pulse."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=limit * ligand, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[move(1, ligand, attached), spend(1, receptor)], publish_extent=True)
    detach = cycle(rate=release * attached,
                   per_cycle=[move(1, attached, ligand), form(1, receptor)])


attached = cell.stock(cytosol, "collagen_i_ibsp_avb3_talin", U)
parts: tuple[Component, ...] = (BoneContact(ligand=bound, receptor=engaged, attached=attached),)
# Vary IBSP and compare talin release with equal collagen and beta3.
# Count attached once in collagen, IBSP, alphaV-beta3 and talin totals.
start: dict[Stock, Quantity] = {attached: 0 * U}
