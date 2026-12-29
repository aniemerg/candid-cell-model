"""Optional late-endosomal MPR vesicles entering the common TGN SNARE queue.

Supply mobile vesicles and free RHOBTB3. Compare PHETA1 delivery and MPR
arrival with ATPase activity off. Mobile + docked + stripped + tethered + paired + returned
counts receptor carriers, with one preloaded Rab9 retained per carrier.
Free plus docked counts enzyme. One TIP47 unit is retained on each mobile
or docked unit until released during stripping.
Supply one STX10:VTI1A pair per additional target opportunity. Compare
GLUT4 return at fixed STX16 as MPR vesicles occupy this partner.
Paired retains GCC185 and one VAMP3, STX16 and STX10:VTI1A set.
Count that set in spent as well, with one retrieval capacity after fusion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap5 import ready
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cog import nsf
from runs.contributions.l08_stx16 import syntaxin
from runs.contributions.l11_arl5b import membrane
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Rab9Capture(Component):
    source = (
        "Reactome R-HSA-6814675. PMID 19490898 reports Rab9 interaction "
        "and ATP hydrolysis by RhoBTB3. Test the proposed TIP47 release "
        "step before fusion. Assume preloaded Rab9-GTP, one ATP per "
        "release, buffered water, stable docked enzyme and no further "
        "Rab9 cycle over the pulse. Match other TGN tethers at unit "
        "inputs with 1 T capture and processing, 2 T mean spontaneous "
        "residence and 2/T access ceiling covering both demands."
    )
    free: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    tip47: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    choice = share(docked, capacity=ceiling * docked, grant=proportional)
    dock = cycle(rate=binding * free * mobile,
                 per_cycle=[move(1, mobile, docked), spend(1, free)])
    escape = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, mobile), form(1, free)])
    strip = cycle(rate=activity * docked * atp,
                  per_cycle=[move(1, docked, stripped), form(1, free), form(1, tip47),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


class LateFusion(Component):
    source = (
        "R-HSA-6814674. PMID 18195106 human MPR return requires GCC185 "
        "and STX10/STX16/VTI1A/VAMP3. Assume one stable STX10:VTI1A "
        "pair and STX16 engage one carrier-local VAMP3 position at "
        "unit encounter scale 1/(U³ T). No escape after pairing. "
        "Q15836 PMID 35579278 EV2 Tab3 686000 VAMP3 copies/hepatocyte "
        "does not set local U. Assume 1 U accessible like target pairs. "
        "Keep shared retrieval capacity until NSF disassembly. Use transient "
        "GARP availability as a permissive encounter factor without "
        "assigning direct GARP-STX10 binding. Assume one stable GCC185 "
        "site captured per carrier, unit capture hazard at unit pools "
        "and AP5 pairing kinetics. Free plus held plus paired preserves GCC185."
    )
    mobile: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    stx16: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    vamp: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    joint = share(stx16, capacity=limit * stx16, grant=proportional)
    pairing = parameter(2 / (U * T), nonnegative=True)
    tether = cycle(rate=capture * mobile * free * garp,
                   per_cycle=[move(1, mobile, held), spend(1, free)])
    pair = cycle(rate=encounter * held * stx16 * partners * vamp,
                 per_cycle=[move(1, held, paired), spend(1, stx16), spend(1, partners), spend(1, vamp)])
    fuse = cycle(rate=pairing * paired * ready,
                 per_cycle=[move(1, paired, arrived), form(1, free), move(1, ready, cis)],
                 publish_extent=True)


class Unpair(Component):
    source = (
        "Borrow l11_ston2 reset 1/(U² T), one effective ATP turnover "
        "per bundle with buffered water and SNAP adaptor. Assume rapid "
        "VAMP3 redistribution back to endosomal carriers after reset. "
        "Distinct occupied retrieval capacity avoids double NSF charge."
    )
    enzyme: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    reset = cycle(rate=turnover * enzyme * bundle * atp,
                  per_cycle=[move(1, bundle, capacity), form(1, vamp), form(1, stx),
                             form(1, pair), move(1, atp, adp), form(1, pi)], publish_extent=True)


vamp3 = cell.stock(cytosol, "late_carrier_vamp3", U)
partners = cell.stock(cytosol, "golgi_stx10_vti1a", U)
spent = cell.stock(cytosol, "retrieval_cis_vamp3_stx10_stx16_vti1a", U)
reset = Unpair(enzyme=nsf, bundle=spent, capacity=ready, vamp=vamp3, stx=syntaxin,
               pair=partners, atp=atp_c, adp=adp_c, pi=phosphate_c)
gcc185 = cell.stock(cytosol, "tgn_free_gcc185_sites", U)
tethered = cell.stock(cytosol, "gcc185_tethered_rab9_mpr", U)
paired = cell.stock(cytosol, "gcc185_rab9_mpr_stx10_trans_snare", U)
free = cell.stock(cytosol, "tgn_free_rhobtb3", U)
tip47 = cell.stock(cytosol, "released_tip47", U)
mobile, docked, stripped, returned = (
    cell.stock(cytosol, "rab9_mpr_" + state, U)
    for state in ("mobile", "rhobtb3_bound", "uncoated", "tgn")
)
route = Rab9Capture(free=free, mobile=mobile, docked=docked, stripped=stripped,
                    tip47=tip47, atp=atp_c, adp=adp_c, pi=phosphate_c)
delivery = LateFusion(mobile=stripped, ready=ready, cis=spent, vamp=vamp3, arrived=returned,
                      stx16=syntaxin, partners=partners, paired=paired,
                      garp=membrane, free=gcc185, held=tethered)
supply = synthesis(free, 0 * U / T, source="Optional initial enzyme cohort only.")
loss = degradation(free, 0.1 / T, source="Assume mean 10 T lifetime of free enzyme.")
parts: tuple[Component, ...] = (
    route, delivery, reset, supply, loss,
    # Released TIP47 is spent by droplet coating in l01_plin3 and by the
    # Rab9A-dependent CI-MPR loading of l12_rab9a_tip47 (PMID 12032303),
    # so its owner carries the one allocation policy for it.
    Access(pool=tip47).named("released_tip47_access"),
)
start: dict[Stock, Quantity] = {
    vamp3: 1 * U, spent: 0 * U, partners: 1 * U, paired: 0 * U,
    free: 0 * U, tip47: 0 * U, mobile: 0 * U, docked: 0 * U, stripped: 0 * U,
    gcc185: 1 * U, tethered: 0 * U, returned: 0 * U,
}

