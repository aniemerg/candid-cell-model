"""LPL from its PPARG:RXRA promoter element with ASCOM, to the cell surface.

R-HSA-9859182 puts LPL among the PPARG target genes stimulated by the
PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMIDs 16380219 and
27110487 and listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators
without stoichiometry.

Measured, and specific to this gene. Schoonjans 1996 (PMID 8895578,
EMBO J) identified a sequence element in the human LPL promoter that
mediates functional responsiveness to fibrates and thiazolidinediones,
and showed the selectivity that matters here: the PPARgamma ligand BRL
49653 had no effect on liver but induced LPL expression in rat adipose
tissue, and in 3T3-L1 preadipocytes it raised LPL mRNA faster and
higher than fenofibric acid, tracking the adipocyte-restricted
distribution of PPARgamma. So the PPARgamma arm of this element is an
adipocyte arm, which is the context the one PPARgamma2 cohort in this
cell stands for. Perera 2006 (PMID 16380219) and Barquissau 2016 (PMID
27110487), the event's own references, add primary human adipocyte
PPARgamma dependence and agonist response. None of them gives an
occupancy, an elongation rate or a usable weight, and the element
built here carries no ligand condition of its own, for the reason set
out in l07_fabp4_pparg: ligand reaches every PPARgamma element in this
cell through the free pair, in l07_pparg_corepressor and
l07_pparg_coactivator.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the LPL label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM.

One owner for the enzyme's source. l02_lpl held the accessible
extracellular enzyme behind a zero-rate effective supply labelled
conditional mature LPL delivery, so that branch could not run without
a hand-set number. That placeholder was removed there and this file
owns the source instead: translation into a pre-secretory cohort, then
one first-order delivery step to the accessible extracellular pool.
Everything else in l02_lpl, including both losses and the sharing
policy on the accessible enzyme, is unchanged.

What the delivery step absorbs, stated because it is a lump. Signal
peptide cleavage, LMF1-assisted folding into the active homodimer,
secretory transit and presentation at the surface all sit inside one
0.5/T step, borrowed from the secretory interval of the PMEL route in
l05_mitf by way of the adiponectin delivery in l07_adipoq_pparg, whose
component this one reuses. Monomer and dimer are not separated, so one
completed chain counts as one accessible enzyme, which overstates
active units by the dimer order; that is the first replaceable number
here, as it is there. GPIHBP1-bound capillary transport stays
excluded, as l02_lpl already states.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2, ANGPTL4,
CEBPA, ELOVL5, FABP4, LPIN1 and ACSL1 elements and the ELOVL3 cohort
of l10_pparg, and holds one assembled KMT2D or KMT2C complex away from
enhancer H3K4 methylation; the message draws the shared ribosome pool.
Then accessible LPL hydrolyses extracellular triolein to monoolein and
two free oleates in l02_lpl, feeding the surface oleate pool that
l08_fatp4 traps and, through it, the cytosolic oleate that drives
ACSL1 activation, the FABP4 carrier of l07_fabp4_pparg_gk and the
PPARgamma agonist reading of l07_pparg_corepressor.

That last link makes this element part of a loop the cell can now
close, and it is worth stating because it cuts both ways. PPARgamma2
raises LPL here, LPL releases oleate, and oleate is the weak agonist
that frees the pair from NCOR1 and recruits core Mediator, which
raises every PPARgamma element including this one. Against it,
PPARgamma2 also raises ANGPTL4 in l07_angptl4_pparg, whose N-terminal
fragment unfolds this same accessible LPL. So one receptor state now
drives both an activator and an inhibitor of the same enzyme, and
which dominates is a result of the rates, not an assumption built in.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so no LPL is made in
the generic baseline, exactly as before this change. Compare a
PPARgamma2 pulse at low and high assembled KMT2D, and follow the
message, the pre-secretory cohort, accessible and unfolded LPL,
triolein, surface and cytosolic oleate, the ANGPTL4 fragment, and the
pair and WRAD complexes the other elements lose. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l02_lpl as surface, l04_acsl1_pparg as ascom, translation as tr
from runs.contributions.l07_adipoq_pparg import AdiponectinSecretion
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LplDelivery(AdiponectinSecretion):
    source = (
        "Keep the 0.5/T secretory step of the adiponectin route, a 2 T "
        "interval from completed chain to accessible enzyme. It absorbs "
        "signal peptide cleavage, LMF1-assisted folding into the active "
        "homodimer, secretory transit and surface presentation, counting "
        "one completed chain as one accessible enzyme. No measured LPL "
        "secretion rate was found; GPIHBP1 transport stays excluded."
    )


# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the LPL label.
promoter, amounts, message = ascom.ascom_message("lpl")
engaged = cell.stock(cytosol, "lpl_ribosomes", U)
precursor = cell.stock(cytosol, "new_lpl", U)
# The message is drawn only by its decay and the pre-secretory cohort
# only by delivery, so neither needs a policy. The accessible enzyme
# keeps its declaration, start, both losses and its sharing policy in
# l02_lpl and is only produced here.
parts: tuple[Component, ...] = (
    *promoter,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("l07_translate_lpl"),
    LplDelivery(precursor=precursor, secreted=surface.active).named("l07_lpl_delivery"),
)
# No ribosomes engaged and no completed chains at the start.
start: dict[Stock, Quantity] = {**amounts, engaged: 0 * U, precursor: 0 * U}
