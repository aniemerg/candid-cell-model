"""Copper excess moves ATP7A to the plasma membrane, where it pumps
Cu(I) out of the cell and PDZD11 holds it there (R-HSA-936802, Reactome
human release 99, "ATP7A transports cytosolic Cu1+ to extracellular
region").

The reaction and its state dependence. Cu1+ [cytosol] + ATP + H2O ->
Cu1+ [extracellular region] + ADP + Pi + H+, at the plasma membrane.
Reactome's summation gives the condition in one sentence: ATP7A normally
resides on the trans-Golgi membrane, and "when cells are exposed to
excessive copper levels, it is rapidly relocalized to the plasma
membrane where it functions in copper efflux" (Petris and Mercer 1999,
PMID 10484781, one of this event's references, which also identifies the
C-terminal di-leucine motif that retrieves the pump from the surface).
ATP7A is expressed in most tissues except the liver (Vulpe et al. 1993,
PMID 8490659; Chelly et al. 1993, PMID 8490646), and loss of it causes
Menkes disease, a generalised copper deficiency.

What is already present, and what this adds. The cell models ATP7A only
as a trans-Golgi pump that loads the secretory pathway: l07_dbh declares
the optional active_atp7a cohort and its secretory_cu_atp7a product for
DBH metalation, and l01_atp7a_lox partitions that copper to pro-LOX.
Copper reaches the cytosol through CTR1 (l11_ctr1) and is handed on by
ATOX1 (l02_atox) to ATP7B for ceruloplasmin (l11_atp7b_cp). Efflux
across the plasma membrane -- the reaction here -- is absent, so copper
could only enter and be consumed. l05_pdzd11 names the other missing
piece explicitly in its own notes: "Binding of PDZD11 to PMCA and ATP7A
tails (PMID 12763866, PMID 16051599) is not modeled."

The partner, measured and bounded. Stephenson et al. 2005, PMID
16051599 (one of this event's references, and the reason Reactome lists
PDZD11 Q5EBL8 in the catalyst group): a yeast two-hybrid screen of a
human cDNA library with ATP7A as bait found a novel single-PDZ protein,
proposed to interact with the class I PDZ binding motif at the ATP7A C
terminus, and the interaction was confirmed in mammalian cells. The same
protein had just been found to bind the plasma membrane calcium ATPase
b-splice variants (PISP, PMID 12763866). What is measured is the
interaction, not a function: the paper proposes a role in copper
homeostasis and does not show that efflux needs PDZD11. So PDZD11 is
modelled here as a tail adaptor that occupies the same C-terminal region
the di-leucine retrieval signal sits in and therefore retains the pump
at the surface, with catalysis unchanged while bound. That consequence
is assumed, and it is the first thing to drop if a functional assay says
otherwise; the alternative reading is that the contact is inert for
efflux, which this module would represent by setting the capture rate to
zero.

What changes over time, and the opposing changes. Raising cytosolic
copper moves the pump out of the trans-Golgi cohort onto the surface,
and the di-leucine retrieval brings it back; PDZD11 binding slows the
return. The surface pump then runs the reaction: one Cu(I) leaves
Cu-ATOX1 for the extracellular pool and one ATP is spent. Source and
destination move oppositely in two currencies -- the cytosolic copper
pool and the trans-Golgi pump cohort both fall while extracellular
copper and the surface cohort rise.

What uses the delivered cargo and the recycled carrier. The exported
Cu(I) lands in the same extracellular pool CTR1 takes up (l11_ctr1), so
efflux and uptake now form a cycle across the membrane rather than a
one-way inflow, and the extracellular amount is what CTR1's saturable
uptake reads. The recycled carrier is apo-ATOX1, returned to the one
cytosolic chaperone pool that also serves ATP7B delivery for
ceruloplasmin (l02_atox, l11_atp7b_cp) and ATP7A's secretory delivery
to DBH and pro-LOX (l07_dbh, l01_atp7a_lox) -- three demands on one
Cu-ATOX1 pool, which l07_dbh allocates. The pump itself is the other
shared quantity: every unit at the surface is one not loading the
secretory pathway, so copper excess shifts ATP7A from cuproenzyme
metalation to export, which is the physiological point of the
relocalisation.

Conditional on cell state. Two conditions, both from the evidence.
Relocalisation is driven by the copper load, read from Cu-ATOX1 plus the
buffered Cu(I) donor and saturating above the assumed 1 U midpoint, so
with no copper the pump stays in the trans-Golgi cohort however much
pump there is. And the ATP7A cohort itself is l07_dbh's optional pulse,
zero by default, which suits a hepatic reference cell since ATP7A is the
one P-type copper ATPase not expressed in liver. So this route is silent
in the default run and is exercised by supplying both.

Measured, borrowed and assumed. Measured: that copper excess relocalises
ATP7A to the plasma membrane and that it effluxes copper there; that
retrieval runs through a C-terminal di-leucine motif; that PDZD11 binds
the ATP7A C-terminal PDZ motif. No rate constant is reported for any of
them. Borrowed: the efflux coefficient 0.5/(U**2 T) and the one-ATP-per-
copper coupling are l02_atox's ATP7B transport values, reused unchanged
for ATP7A exactly as l07_dbh does for its secretory delivery; the PDZD11
capture 1/(U T) and 2 T residence come from l05_pdzd11's own junctional
docking. Assumed: the 1 U copper midpoint for relocalisation, the 1/T
relocalisation and 0.5/T retrieval scales, which absorb vesicular
trafficking, the di-leucine adaptor machinery and any kinase control of
it, and the equality of catalysis between the free and PDZD11-bound
surface forms. The proton output is buffered, as elsewhere in this cell.
Hepatocyte PDZD11 at 4.45e5 copies per cell (PMID 35579278, EV2 Tab3 row
6130) is of record and sets no amount here, as l05_pdzd11 also notes.
Zero starting amounts mean no surface pump and no bound adaptor at the
start, not unknown amounts.

Turnover has one owner each and none is added: l07_dbh retires the
trans-Golgi pump cohort, l05_pdzd11 supplies and retires free PDZD11.
Surface and bound pump are protected from loss while they are there and
return to the cohort their owner retires, the same treatment l05_pdzd11
gives docked PDZD11.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l02_atox import apo as atox_apo, donor, loaded as cu_atox1
from runs.contributions.l05_pdzd11 import free as pdzd11
from runs.contributions.l07_dbh import pump as golgi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ctr1 import outside
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CopperDrivenRelocation(Component):
    """Copper load moves the pump to the surface; di-leucine brings it back.

    The copper pools are read, never spent: this component moves the
    pump, not the metal. One pump unit leaves the trans-Golgi cohort per
    relocalisation, so the two cohorts always sum to the pump supplied.
    """

    source = (
        "PMID 10484781: ATP7A sits on the trans-Golgi membrane and is "
        "rapidly relocalised to the plasma membrane on excess copper, "
        "with a C-terminal di-leucine motif driving endocytic retrieval. "
        "Direction only, no rate. Assume a 1 U midpoint on summed "
        "Cu-ATOX1 and buffered Cu(I), 1/T relocalisation and 0.5/T "
        "retrieval, absorbing the vesicular machinery and its control."
    )
    cohort: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    buffered: Stock = reads_amount(U)
    relocation = parameter(1 / T, nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _load = chaperone + buffered
    relocate = cycle(rate=relocation * cohort * _load / (half + _load),
                     per_cycle=[move(1, cohort, surface)], publish_extent=True)
    retrieve = cycle(rate=retrieval * surface,
                     per_cycle=[move(1, surface, cohort)], publish_extent=True)


class TailAdaptor(EffectorBinding):
    source = (
        "PMID 16051599: PDZD11 (AIPP1, formerly PISP) binds the class I "
        "PDZ motif at the ATP7A C terminus, by two-hybrid and confirmed "
        "in mammalian cells. The interaction is measured; retention at "
        "the surface is the assumed consequence, since the di-leucine "
        "retrieval signal is in the same tail. Borrow l05_pdzd11's "
        "1/(U T) capture and 2 T residence."
    )


class CopperExport(Component):
    """Both surface forms run the reaction at the same rate.

    One Cu(I) moves from the chaperone to the extracellular pool, one
    ATOX1 is returned apo, one ATP is spent. The pump is read and
    retained. The proton output is buffered.
    """

    source = (
        "Borrow the l02_atox ATP7B transport coefficient 0.5/(U**2 T) "
        "and its one effective ATP per copper, as l07_dbh does for "
        "ATP7A secretory delivery. Assume PDZD11 occupancy does not "
        "change catalysis, and that tight extracellular dilution "
        "prevents reverse transport over the interval."
    )
    surface: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    export = cycle(
        rate=activity * (surface + held) * chaperone * atp,
        per_cycle=[spend(1, chaperone), form(1, apo), form(1, exported),
                   move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


surface = cell.stock(cytosol, "surface_atp7a", U)
held = cell.stock(cytosol, "surface_atp7a_pdzd11", U)
parts: tuple[Component, ...] = (
    CopperDrivenRelocation(cohort=golgi, surface=surface, chaperone=cu_atox1,
                           buffered=donor).named("l08_atp7a_surface_relocation"),
    TailAdaptor(site=surface, free=pdzd11, bound=held).named("l08_atp7a_pdzd11_tail"),
    CopperExport(surface=surface, held=held, chaperone=cu_atox1, apo=atox_apo,
                 exported=outside, atp=atp_c, adp=adp_c,
                 pi=phosphate_c).named("l08_atp7a_copper_export"),
    # Retrieval and PDZD11 capture both draw on the free surface pump;
    # release draws on the bound form.
    Access(pool=surface).named("l08_surface_atp7a_access"),
    Access(pool=held).named("l08_surface_atp7a_pdzd11_access"),
)
# Illustrative: supply the optional ATP7A cohort and a buffered Cu(I)
# pulse, then compare DBH metalation and pro-LOX maturation against
# extracellular copper and CTR1 re-uptake as the copper load rises, with
# PDZD11 capture on and off. Count each pump once across the trans-Golgi
# cohort, the free surface form and the bound form, each ATOX1 once
# across apo and loaded, and each copper once across the extracellular
# pool, the buffered donor, Cu-ATOX1 and everything it has been
# delivered into.
start: dict[Stock, Quantity] = {surface: 0 * U, held: 0 * U}
