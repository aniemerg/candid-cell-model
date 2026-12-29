"""Use l02_fkbp10 extracellular bookkeeping for the secreted type I cohort.

Each trimer leaving secreted is either decorated or C-cleaved. Each cleavage
adds one C-propeptide trimer, never a new collagen backbone. N-terminal
processing is unspecified. Count free PCPE-2 plus both complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_fkbp10 import secreted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ProcollagenCleavage(Component):
    source = (
        "Q9UKZ9 GO:0005518. doi:10.1038/s41467-023-43401-0 human BMP-1 "
        "cleavage assays and fibroblast findings motivate opposing routes. "
        "Assume exclusive 1:1 complexes, twofold faster processing of "
        "decorated trimers and inactive occupied BMP-1. Synthetic capture "
        "times at 1 U of 0.5 T for substrate and 1 T for enzyme, 2 T "
        "residence. Basal cleavage on the 1 T scale at unit free enzyme. "
        "Allow up to 4/T shared demand, without fitting measured affinities."
    )
    enzyme: Stock = reads_amount(U)
    pcpe: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    decorated: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    collagen: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    substrate_access = share(substrate, capacity=limit * substrate, grant=proportional)
    bound_access = share(decorated, capacity=limit * decorated, grant=proportional)
    enzyme_access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    modifier_access = share(pcpe, capacity=limit * pcpe, grant=proportional)
    decorate = parameter(2 / (U * T), nonnegative=True)
    inhibit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    enhancement = parameter(2, nonnegative=True)
    recruit = cycle(rate=decorate * pcpe * substrate,
                    per_cycle=[spend(1, substrate), spend(1, pcpe), form(1, decorated)])
    depart = cycle(rate=release * decorated,
                   per_cycle=[spend(1, decorated), form(1, substrate), form(1, pcpe)])
    block = cycle(rate=inhibit * pcpe * enzyme,
                  per_cycle=[spend(1, enzyme), spend(1, pcpe), form(1, inhibited)])
    recover = cycle(rate=release * inhibited,
                    per_cycle=[spend(1, inhibited), form(1, enzyme), form(1, pcpe)])
    basal = cycle(rate=activity * enzyme * substrate,
                  per_cycle=[spend(1, substrate), form(1, collagen), form(1, fragment)])
    assisted = cycle(rate=enhancement * activity * enzyme * decorated,
                     per_cycle=[spend(1, decorated), form(1, collagen), form(1, fragment), form(1, pcpe)])


bmp1 = cell.stock(cytosol, "extracellular_active_bmp1", U)
pcpe = cell.stock(cytosol, "extracellular_pcpe2", U)
decorated = cell.stock(cytosol, "procollagen_i_pcpe2", U)
inhibited = cell.stock(cytosol, "bmp1_pcpe2", U)
collagen = cell.stock(cytosol, "collagen_i_c_cleaved", U)
fragment = cell.stock(cytosol, "collagen_i_c_propeptide", U)
processing = ProcollagenCleavage(enzyme=bmp1, pcpe=pcpe, substrate=secreted, decorated=decorated,
                                 inhibited=inhibited, collagen=collagen, fragment=fragment)
supply = synthesis(bmp1, 0.025 * U / T, source="Assume secretion balancing 0.5 U free enzyme.")
loss = degradation(bmp1, 0.05 / T, source="Assume 20 T lifetime while free.")
parts: tuple[Component, ...] = (processing, supply, loss)
# Supply PCPE-2 independently of the upstream procollagen pulse.
start: dict[Stock, Quantity] = {
    bmp1: 0.5 * U, pcpe: 0 * U, decorated: 0 * U, inhibited: 0 * U, collagen: 0 * U, fragment: 0 * U,
}
