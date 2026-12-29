"""P63208. Zheng et al. doi:10.1038/416703a shows one SKP1
bridging CUL1 and the F-box partner. PMID 12820959 supports the
beta-TrCP recognition complex. Preserve l12_apc_axin degron
recognition through assembled SCF-BTRC. This optional assembly
precedes DCUN1D5 activation, core exchange and F-box allocation.
Compare phospho-beta-catenin delivery at matched APC and CUL1
pulse with varying free SKP1. No new constitutive SCF supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_dcun1d5 import inactive
from runs.nuclear_inventory import cell, nucleus


class SkpDocking(Component):
    source = (
        "Represent productive encounters as a reversible core "
        "intermediate before F-box choice. This order follows the "
        "shared SCF abstraction and is not a structural inference. "
        "Borrow 1 T encounter at unit scaffold and 2 T residence "
        "from SCF assembly. Assume DCUN binding or neddylation "
        "protects against dissociation over this pulse."
    )
    adaptor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=binding * adaptor * scaffold,
                     per_cycle=[move(1, scaffold, core), spend(1, adaptor)], publish_extent=True)
    unbind = cycle(rate=release * core,
                   per_cycle=[move(1, core, scaffold), form(1, adaptor)])


adaptor = cell.stock(nucleus, "unassembled_skp1", U)
scaffold = cell.stock(nucleus, "unneddylated_cul1_rbx1", U)
# Each inactive, recruited or activated equivalent contains one of
# each input. Existing activated SCF turnover stays with its owners.
# PMID 29449567 total hepatocyte half-life cannot resolve free SKP1
# lifetime or map hours to T. Use a closed supplemental cohort.
parts: tuple[Component, ...] = (SkpDocking(adaptor=adaptor, scaffold=scaffold, core=inactive),)
start: dict[Stock, Quantity] = {adaptor: 0 * U, scaffold: 0 * U}
