"""Set the l01_htt lumped fusion rate to zero for resolved release.
At equal distal BDNF vary exosome cargo and compare TrkB occupancy.
Each primed vesicle carries a mature dimer. Both primed and cis forms
hold one each of SNAP47, syntaxin1 and VAMP2. Reset returns VAMP2 to
the surface PICALM pool and produces phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_htt import distal, ligand
from runs.contributions.l08_vamp5 import snap
from runs.contributions.l09_turnover import Access
from runs.contributions import l11_ston2 as reset
from runs.contributions.l11_zdhhc17 import terminal, syntaxin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BdnfPriming(Component):
    source = (
        "Q5SQN1 PMC4439258 cortical neuron BDNF release depends on "
        "SNAP47 and synaptobrevin-2. Assume a competent syntaxin1 "
        "complex per BDNF vesicle with permissive SNAP25. Select "
        "surface SNAP47 as in exosome fusion. Borrow VAMP5 unit "
        "encounter scale and collapse assembly into one step."
    )
    cargo: Stock = reads_amount(U)
    snap: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(2 / (U * U * U * T), nonnegative=True)
    prime = cycle(rate=binding * cargo * snap * vamp * stx,
                  per_cycle=[move(1, cargo, loaded), spend(1, snap), spend(1, vamp), spend(1, stx)])


class BdnfFusion(Component):
    source = (
        "Assume a rapid permissive calcium sensor, 1 U half-scale "
        "as for SYT1 and maximal 1/T release as for HTT. Borrow "
        "STON2 NSF reset with one ATP equivalent and buffered water."
    )
    loaded: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    snap: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    fusion = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    fuse = cycle(rate=fusion * loaded * calcium / (calcium + 1 * U),
                 per_cycle=[move(1, loaded, released), form(1, cis)], publish_extent=True)
    split = cycle(rate=turnover * enzyme * cis * atp,
                  per_cycle=[move(1, cis, vamp), form(1, snap), form(1, stx), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)


loaded = cell.stock(cytosol, "bdnf_snap47_stx1_vamp2", U)
cis = cell.stock(cytosol, "cis_snap47_stx1_vamp2", U)
parts: tuple[Component, ...] = (
    Access(pool=distal).named("distal_bdnf_access"),
    Access(pool=snap).named("surface_snap47_access"),
    BdnfPriming(cargo=distal, snap=snap, vamp=terminal, stx=syntaxin, loaded=loaded),
    BdnfFusion(loaded=loaded, released=ligand, calcium=reset.calcium, cis=cis,
               enzyme=reset.nsf, snap=snap, vamp=reset.vamp, stx=syntaxin,
               atp=reset.atp_c, adp=reset.adp_c, pi=reset.phosphate_c),
)
start: dict[Stock, Quantity] = {loaded: 0 * U, cis: 0 * U}
