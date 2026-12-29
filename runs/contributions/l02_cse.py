"""Human-GEM MAR07493. Follow GlcA addition to a CS-E precursor.

Select optional assembled CHSY1:CHPF2 at the last tracked elongation
step, CHSY1 catalytic (doi:10.1038/s41467-025-66787-5). Treat exit
from extension as a cohort choice, not an isoenzyme-specific stop
signal. Count an internal GalNAc reporter with GlcA on either side.
Use the common rapid UDP-GlcA supply approximation of l05_chsy1.

Q9NPF2 CHST11 adds the first sulfate at C4. PMC3695753 bovine CS
analysis supports CHST15 addition to a singly sulfated unit. Apply
to a GlcA-containing human chain with permissive flanking structure.
One CS-E reporter per completed chain without inferring uniform
sulfation along the chain.
"""
from cellmodel import cycle, form, spend, Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_has1 import uronate
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l05_chsy1 import gal_end
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions import l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PolymeraseAssembly(Component):
    source = (
        "Q9P2E5 PMID 41298522. Choose a stable human CHSY1:CHPF2 "
        "heterodimer. Assume assembly before ER exit in 1 T at unit "
        "inputs and one effective coat slot per dimer. Count CHSY1 "
        "and CHPF2 once each from assembly through Golgi retirement. "
        "No isolated CHPF2 activity."
    )
    synthase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * synthase * partner,
                     per_cycle=[spend(1, synthase), spend(1, partner), form(1, complexed)],
                     publish_extent=True)


class TerminalAccess(Component):
    source = "Assume two chain pools/T for continued extension and the selected maturation cohort."
    end: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(end, capacity=limit * end, grant=proportional)


class FinalGlucuronate(CoreM3Step):
    source = "Match CHSY1:CHPF unit transfer hazard for a comparison at equal donor and complex."


class ChondroitinSulfation(Sulfation):
    source = "Use GAL3ST1 1/(U² T) dilute transfer for either step. Protons buffered."


polymerase, chst11, chst15, terminal, four, double = states = tuple(golgi_stock(name) for name in (
    "chsy1_chpf2", "active_chst11", "active_chst15", "cs_e_glca_end", "cs_e_4s", "cs_e_4s6s",
))
chsy1, chpf2, assembled, loaded, outbound = upstream = tuple(cell.stock(cytosol, name, U) for name in (
    "er_chsy1", "er_chpf2", "er_chsy1_chpf2", "copii_chsy1_chpf2", "outbound_chsy1_chpf2",
))
parts: tuple[Component, ...] = (
    PolymeraseAssembly(synthase=chsy1, partner=chpf2, complexed=assembled),
    coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=polymerase).named("chsy1_chpf2_export"),
    Access(pool=chsy1).named("er_chsy1_access"),
    Access(pool=chpf2).named("er_chpf2_access"),
    degradation(polymerase, 0.1 / T, source="Borrow CHSY1:CHPF 10 T Golgi lifetime."),
    TerminalAccess(end=gal_end).named("cse_terminalaccess"),
    FinalGlucuronate(active=polymerase, site=gal_end, product=terminal, donor=uronate, released=udp),
    ChondroitinSulfation(active=chst11, donor=paps, spent=pap, acceptor=terminal, product=four).named("cs_e_4"),
    ChondroitinSulfation(active=chst15, donor=paps, spent=pap, acceptor=four, product=double).named("cs_e_6"),
    *(part for enzyme in (chsy1, chpf2, chst11, chst15) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional supply to indicated secretory compartment."),
        degradation(enzyme, 0.1 / T, source="Borrow CHSY1:CHPF 10 T mean lifetime."),
    )),
)
# Compare continuing CHSY1:CHPF extension across CHPF2-complex pulses.
# Count terminal + four + double as chains and four + 2 double as PAPS used.
start: dict[Stock, Quantity] = {s: 0 * U for s in states + upstream}
