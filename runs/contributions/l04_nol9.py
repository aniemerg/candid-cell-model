"""Resolve 28S-side spacer removal on the TEX10 cleavage route.

Q5SY16. RHEA:15669 describes DNA and is not used for this RNA step.
PMIDs 21063389 and 31288032 support human pre-rRNA processing.
PMID 42708412 reports a 2:2 LAS1L:NOL9 module and preferential XRN2
digestion of NOL9-phosphorylated RNA in vitro. Count NOL9 catalytic
sites, with LAS1L already represented in the assembled rixosome.
The active fraction is assumed available for rapid handoff. Separate
the kinase requirement from upstream structural and transport roles.

Replace direct entry from the TEX10 cleavage flux with a 5'-OH
intermediate. Compare 0.1 and 1 U NOL9 at positive TEX10 and matched
precursor. Track eL31/uL15 assembly. All intermediates retain one
large-subunit coding set. The transferred phosphate leaves with the
first excised spacer nucleotide. Other trimmed bases and water implicit.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, move, parameter,
    reads_amount, reads_flow, spend,
)
from runs.contributions import l05_tex10 as rix, l05_processome as ssu
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l04_zcchc7 import rrp6
from runs.contributions.l05_eri1 import eri1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Its2EndProcessing(Component):
    source = (
        "PMID 42708412. Preserve the TEX10 cleavage request and use "
        "1/T processing at unit partners for each subsequent reaction. "
        "Assume rapid adenylate exchange. Use existing precursor share."
    )
    direct: Flow = reads_flow(U / T)
    substrate: Stock = reads_amount(U)
    rixosome: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    hydroxyl: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    excised: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    trimming = parameter(1 / (U * T), nonnegative=True)
    redirect = control(target=direct, replace=0 * direct.baseline)
    cleave = flow(source=substrate, target=hydroxyl,
                  rate=rix.reaction.cleavage * rixosome * substrate, publish_total=True)
    mark = cycle(rate=activity * kinase * hydroxyl * atp,
                 per_cycle=[move(1, hydroxyl, phosphorylated), move(1, atp, adp)],
                 publish_extent=True)
    trim = cycle(rate=trimming * nuclease * phosphorylated,
                 per_cycle=[move(1, phosphorylated, trimmed), form(1, excised)],
                 publish_extent=True)


nol9 = cell.stock(nucleus, "active_nol9_sites", U)
xrn2 = cell.stock(nucleus, "active_xrn2", U)
hydroxyl = cell.stock(nucleus, "its2_cleaved_5oh", U)
phosphorylated = cell.stock(nucleus, "its2_cleaved_5p", U)
excised = cell.stock(nucleus, "its2_first_nucleotide", U)
pending = cell.stock(nucleus, "trimmed_28s_with_12s", U)
route = Its2EndProcessing(direct=rix.reaction.cut, substrate=ssu.remainder, rixosome=rix.active,
                          kinase=nol9, nuclease=xrn2, hydroxyl=hydroxyl, phosphorylated=phosphorylated,
                          trimmed=pending, excised=excised, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    *(rule for enzyme in (nol9, xrn2) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Effective nuclear supply of active sites."),
        degradation(enzyme, 0.1 / T, source="Borrow nuclear processing factor lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {
    pending: 0 * U, nol9: 1 * U, xrn2: 1 * U, hydroxyl: 0 * U, phosphorylated: 0 * U, excised: 0 * U,
}


class TwelveSTrimming(Component):
    source = (
        "R-HSA-6791218, human exosome studies PMIDs 17412707 and "
        "20531386. Assume DIS3, C1D, MTR4 and ISG20L2 permissive "
        "with shared EXOSC10-containing exosome. Borrow terminal ERI1 "
        "trimming from mouse as in l05_eri1. Resolve 12S after 28S "
        "for bookkeeping, without inferring obligatory order. Retain "
        "both RNAs together throughout. Count one exosome per occupied "
        "pair. Assume 1 T steps at unit exosome and 0.25 U ERI1."
    )
    precursor: Stock = reads_amount(U)
    exosome: Stock = reads_amount(U)
    # PMID 16396833, human HEp-2 cells. MPP6 associates with a
    # nucleolar exosome subset and supports 5.8S maturation. Assume
    # one MPP6 per occupied 12S substrate, released on shortening.
    # Compare 0.1 and 1 U MPP6 for ERI1 input and free EXOSC10.
    # Free plus occupied is constant over this processing pulse.
    mpp6: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    trimming = parameter(1 / T, nonnegative=True)
    final = parameter(4 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * precursor * exosome * mpp6 / (1 * U),
                 per_cycle=[move(1, precursor, occupied), spend(1, exosome), spend(1, mpp6)])
    shorten = cycle(rate=trimming * occupied,
                    per_cycle=[move(1, occupied, intermediate), form(1, exosome), form(1, mpp6)])
    # Excised spacer residues leave the pair inventory.
    mature = flow(source=intermediate, target=finished,
                  rate=final * nuclease * intermediate, publish_total=True)


mpp6 = cell.stock(nucleus, "nucleolar_mphosph6", U)
occupied = cell.stock(nucleus, "exosome_12s_with_28s", U)
intermediate = cell.stock(nucleus, "extended_58s_with_28s", U)
parts += (TwelveSTrimming(mpp6=mpp6, precursor=pending, exosome=rrp6, occupied=occupied,
                          intermediate=intermediate, nuclease=eri1, finished=rix.processed),)
start.update({mpp6: 1 * U, occupied: 0 * U, intermediate: 0 * U})


from runs.protein_lifetimes import lifetime as measured_lifetime

life_nol9 = measured_lifetime("NOL9", nol9)
parts = life_nol9.renew(parts)
start.update(life_nol9.start)


life_xrn2 = measured_lifetime("XRN2", xrn2)
parts = life_xrn2.renew(parts)
start.update(life_xrn2.start)
