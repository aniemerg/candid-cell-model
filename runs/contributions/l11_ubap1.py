"""An explicit ESCRT-I pulse competes with retromer and MGRN1.

At fixed eligible ubiquitinated cargo compare retrieval and VPS4A
commitment. Count one TSG101, VPS28, VPS37A and UBAP1 in each free
tetramer and occupied tetramer. Include joint in both ESCRT and cargo totals.
The resident, rapidly exchanging background stays in l11_vps25.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_mgrn1 import client
from runs.contributions.l11_inpp4a import product as pi3p
from runs.contributions.l11_vps25 import assembled, selected
from runs.contributions.l11_vps26b import eligible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalSelection(Component):
    source = (
        "Reactome R-HSA-917730 PMID 22405001 human ESCRT-I 1:1:1:1 "
        "and UBAP1 ubiquitin recognition. Select VPS37A and one accessible "
        "cargo patch per tetramer. Assume stable partner trio and rapid "
        "PI3P equilibration. Borrow ESCRT-II unit association and 0.25/T "
        "release and 2/T access. R-HSA-917696 PMID 21757351 VPS28-VPS36 "
        "contact and GLUE recognition of PI3P. Assume 1 U PI3P midpoint, "
        "negligible lipid sequestration and one ESCRT-II retained per "
        "cargo-bearing ESCRT-I for 1 T before ESCRT-III selection. Total "
        "hepatocyte VPS28 counts do not resolve available partners."
    )
    tsg: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(tsg, capacity=limit * tsg, grant=proportional)
    complexes = share(acceptor, capacity=limit * acceptor, grant=proportional)
    sites = share(free, capacity=limit * free, grant=proportional)
    exits = share(occupied, capacity=limit * occupied, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    assemble = cycle(rate=binding * tsg * partners, per_cycle=[move(1, tsg, free), spend(1, partners)])
    dissociate = cycle(rate=release * free, per_cycle=[move(1, free, tsg), form(1, partners)])
    capture = cycle(rate=binding * free * cargo, per_cycle=[move(1, free, occupied), spend(1, cargo)])
    abort = cycle(rate=release * occupied, per_cycle=[move(1, occupied, free), form(1, cargo)])
    transit = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * occupied * acceptor * lipid / (1 * U + lipid),
                    per_cycle=[move(1, occupied, joint), spend(1, acceptor)], publish_extent=True)
    handoff = cycle(rate=transit * joint,
                    per_cycle=[move(1, joint, free), form(1, acceptor), form(1, product)], publish_extent=True)


partners, free, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "ubap1_vps28_vps37a", "free_ubap1_escrt_i", "cargo_ubap1_escrt_i",
    )
)
joint = cell.stock(cytosol, "cargo_ubap1_escrt_i_ii", U)
parts: tuple[Component, ...] = (
    EndosomalSelection(tsg=client, partners=partners, free=free, cargo=eligible, occupied=occupied,
                       acceptor=assembled, joint=joint, lipid=pi3p, product=selected),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partners, free, occupied, joint)}
