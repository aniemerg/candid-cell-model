"""Nuclear pre-40S modification before export, RHEA:62612.

Human METTL5:TRMT112 (PMID 31328227) installs 18S m6A1832.
PMID 33428944 Fig 3D reports apparent Km 1.1 uM for an RNA oligo
and 1 uM for SAM with purified heterodimer. Borrow those scales for
accessible late particles, assuming 1 U of each substrate corresponds
to 1 uM locally. Independent saturation is a modeling assumption.
Use 1/T relative to 2/T export, without mapping hours to T.

Use nuclear RIOK2 occupancy as a late assembly window. No obligatory
physical contact inferred. Return marked particles to the same exported
pool, retaining RIOK2. One methyl group per eligible particle, each
reducing SAM available to other writers. Ignore buffered protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions import l06_riok2 as rio, l07_kmt2a as donor
from runs.contributions.l06_bud23 import Bud23Assembly
from runs.contributions.l06_trmt112 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class A1832Modification(Component):
    source = "Q9NRN9. Use RIOK2's 4/T access ceiling and unchanged export hazard."
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    write = cycle(
        rate=turnover * enzyme * precursor / (precursor + 1.1 * U) * sam / (sam + 1 * U),
        per_cycle=[move(1, precursor, marked), move(1, sam, sah)], publish_extent=True,
    )
    export = flow(source=marked, target=exported, rate=rio.entry.transit * marked)


class Mettl5Assembly(Bud23Assembly):
    source = (
        "CPX-2850, PMID 31328227. TRMT112 stabilizes METTL5. Assume "
        "1:1 assembly before import, borrowing WBSCR22 unit encounter "
        "and transit delays of 1 T. Count one TRMT112 through retirement. "
        "Compare equal free cofactor with different METTL5 inputs for "
        "BUD23 assembly and m6A1832. Retain the pre-existing nuclear "
        "cohort. Without new TRMT112 supply active enzyme decays."
    )


protein = cell.stock(cytosol, "free_mettl5", U)
pair = cell.stock(cytosol, "mettl5_trmt112", U)
active = cell.stock(nucleus, "active_mettl5_trmt112", U)
marked = cell.stock(nucleus, "riok2_pre40s_m6a1832", U)
parts: tuple[Component, ...] = (
    A1832Modification(enzyme=active, precursor=rio.loaded, marked=marked,
                      exported=rio.exported, sam=donor.sam, sah=donor.sah),
    Mettl5Assembly(protein=protein, cofactor=free, assembled=pair, nuclear=active),
    Access(pool=protein).named("mettl5_access"),
    synthesis(protein, 0.1 * U / T, source="Redirect previous effective supply to free METTL5."),
    degradation(protein, 0.2 / T, source="Borrow unpaired WBSCR22 loss twice assembled loss."),
    degradation(active, 0.1 / T, source="Borrow WBSCR22 complex lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {protein: 0 * U, pair: 0 * U, active: 1 * U, marked: 0 * U}

