"""Added extracellular matrix on the same membrane as the beta1 tails.

CPX-1265 roster, 1 laminin-111 per nidogen-1, ECO:0005547. PMC2659255,
immobilized laminin-111 assay with nidogen-1 and collagen IV, motivates
a retained fraction when basement membrane acceptors are in excess.
PMID 16413178 recombinant binding panel supports alpha6beta1 recognition
of laminin-111. Restrict the beta1 comparison to this receptor context.
Nidogen determines retention here, not intrinsic integrin affinity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_krit1 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetainedLaminin(Component):
    source = (
        "Assume soluble laminin cannot sustain adhesion before capture. "
        "Represent one accessible adhesion site per retained complex. "
        "Use 1 T association at unit loads, 10 T matrix retention and 2 T "
        "adhesion lifetime matching talin residence. Rates synthetic. "
        "Release ligand before dissociating talin or losing matrix."
    )
    ligand: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capacity = parameter(3 / T, nonnegative=True)
    site_access = share(site, capacity=capacity * site, grant=proportional)
    tail_access = share(receptor, capacity=capacity * receptor, grant=proportional)
    linker_access = share(linker, capacity=capacity * linker, grant=proportional)
    assembly = parameter(1 / (U * T), nonnegative=True)
    loss = parameter(0.1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    retain = cycle(rate=assembly * ligand * linker,
                   per_cycle=[spend(1, ligand), spend(1, linker), form(1, site)])
    separate = cycle(rate=loss * site,
                     per_cycle=[spend(1, site), form(1, ligand), form(1, linker)])
    bind = cycle(rate=binding * site * receptor,
                 per_cycle=[spend(1, site), spend(1, receptor), form(1, occupied)])
    release = cycle(rate=escape * occupied,
                    per_cycle=[spend(1, occupied), form(1, site), form(1, receptor)])


# Surface bookkeeping follows l03_collagen_iv, with stage in the stock name.
laminin = cell.stock(cytosol, "extracellular_laminin111", U)
nidogen = cell.stock(cytosol, "extracellular_nidogen1", U)
site = cell.stock(cytosol, "matrix_cpx1265", U)
adhesion = cell.stock(cytosol, "cpx1265_beta1_talin", U)
retention = RetainedLaminin(ligand=laminin, linker=nidogen, site=site, receptor=attached,
                            occupied=adhesion)
parts: tuple[Component, ...] = (retention,)
# Add 1 U laminin for this context. Count adhesion in each matrix partner,
# beta1 and talin balance. Initial free nidogen is a synthetic shared supply.
start: dict[Stock, Quantity] = {laminin: 0 * U, nidogen: 1 * U, site: 0 * U, adhesion: 0 * U}
