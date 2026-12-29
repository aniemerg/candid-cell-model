"""Q68EM7 ARHGAP17 (RICH1). Angiomotin holds the GAP at junctions and off its GTPases.

PMID 11431473 (Richnau and Aspenstrom 2001, J Biol Chem; in vitro GAP
assays and transfected cells): the RhoGAP domain acts on Cdc42 and
Rac1 but not RhoA. PMID 16678097 (Wells et al. 2006, Cell; epithelial
cells): Rich1 binds the coiled-coil domain of angiomotin, which
targets it to a tight-junction complex with Pals1, Patj and Par-3,
and Rich1 regulation of Cdc42 is needed to maintain tight junctions.
PMID 21481793 (Yi et al. 2011, Cancer Cell; Nf2-null Schwann cells):
angiomotin holds Rich1 in an inhibitory complex and so acts as a
positive regulator of Rac1. Merlin competes for angiomotin and
releases Rich1 to inactivate Rac1. This last paper is outside the
UniProt list given with the item.

The limiting site is angiomotin. One free ARHGAP17 docks on one mobile
AMOT (l05_amot_p80, the only angiomotin pool in the cell. The sources
do not assign the contact to p80 or p130, and both carry the coiled
coil). Free ARHGAP17 stimulates hydrolysis on RAC1-GTP (l11_armus,
l12_kalrn) and on the junctional CDC42-GTP cohort (l11_fgd5), each
returning the GDP form and one phosphate. The AMOT-held GAP is silent
by default, the Yi reading. The retained fraction lets the held form
keep activity toward CDC42 for the pure-targeting reading of Wells.
Both readings share the docking step. They differ only in that one
number, which neither abstract measures.

What moves: more AMOT means less free GAP and more RAC1-GTP and
CDC42-GTP for WAVE, PAK, Par capture and Arp2/3 recruitment. AMOT
held by ARHGAP17 is not available to the CDH11 tail. Merlin has no
stock here. Its competition would enter by drawing on the same AMOT.

Off without ARHGAP17, which starts at zero. Hepatocyte abundance
3.87e4 copies per cell (PMID 35579278, EV2 Tab3 row 6396) is context
only. No copies-to-U scale or junctional fraction is set. The CIP4
SH3 contact and the EBP50 contact of the nadrin isoform are not
modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_amot_p80 import free as amot
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_armus import rac as rac_on
from runs.contributions.l11_fgd5 import gdp as cdc_off, gtp as cdc_on
from runs.contributions.l12_kalrn import inactive as rac_off
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AmotDocking(TransContact):
    source = (
        "PMIDs 16678097 and 21481793, Rich1 on the angiomotin coiled "
        "coil. No affinity measured. Assumed 1:1 with the 1/(U T) "
        "capture and 2 T residence of the borrowed contact class."
    )


class RichGap(Component):
    source = (
        "PMID 11431473 for Cdc42 and Rac1 specificity, with no rate "
        "transcribed. Borrow the 1/(U T) GAP scale used for ARHGAP1 and "
        "ARHGAP31 on the same CDC42 cohort and apply it to RAC1. "
        "Retained is the assumed share of activity kept by the "
        "AMOT-held form: 0 by default (PMID 21481793, inhibitory "
        "complex), up to 1 for targeting without inhibition (one "
        "reading of PMID 16678097). The enzyme is read and retained. "
        "Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    retained = parameter(0, within=(0, 1))
    reset = cycle(rate=activity * (enzyme + retained * held) * active,
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)


gap, docked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_arhgap17", "junctional_amot_arhgap17",
))
parts: tuple[Component, ...] = (
    AmotDocking(receptor=gap, sites=amot, occupied=docked).named("l06_arhgap17_amot_docking"),
    RichGap(enzyme=gap, held=docked, active=rac_on, resting=rac_off,
            pi=phosphate_c).named("l06_arhgap17_rac1_reset"),
    RichGap(enzyme=gap, held=docked, active=cdc_on, resting=cdc_off,
            pi=phosphate_c).named("l06_arhgap17_cdc42_reset"),
    Access(pool=gap).named("l06_available_arhgap17_access"),
    synthesis(gap, 0 * U / T, source="Optional ARHGAP17 supply. No Translation makes it."),
    degradation(gap, 0.05 / T, source="Assumed 20 T free lifetime. AMOT-held form protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
