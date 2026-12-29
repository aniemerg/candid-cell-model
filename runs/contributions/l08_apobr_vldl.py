"""APOBR works as a dimer, and the dimer it forms with VLDL takes
receptor from the apoB48 route while PPARalpha sets how much receptor
there is at all (R-HSA-8854408, Reactome human release 99, "APOBR dimer
binds VLDLs").

What the event states. The reaction is VLDL [extracellular region] +
APOBR dimer [plasma membrane] -> APOBR dimer:VLDL [plasma membrane].
Its summation: APOBR is "a dimeric lipid binding receptor on the
surface of macrophages" that binds and internalises dietary
triglyceride-rich lipoproteins and hypertriglyceridemic VLDL, both
represented by VLDL (Gianturco et al. 1998, Brown et al. 2000); it
binds APO-B48 in the triglyceride-rich particles or the APO-B48
equivalent domain of APO-B100 in the hypertriglyceridemic VLDL (Bradley
et al. 1999); and PPAR alpha and PPAR gamma activators and the statin
pitavastatin suppress the APOBR pathway in vivo, diminishing
APOBR-mediated macrophage lipid accumulation (Haraguchi et al. 2003,
Kawakami et al. 2005).

What the cell had. l06_apobr gives APOBR a single surface cohort, no
dimer, one ligand -- apoB48 particles -- and sends the internalised
receptor through the same finite Commander sorting budget as LDLR. So
the receptor existed but neither its oligomeric state, nor the second
ligand class, nor any control over its amount.

The free partner that becomes limiting, and who sees it. Two, in
sequence. The monomer is limiting for the dimer: two half-receptors
make one binding unit, so the surface cohort is quadratic in monomer
near the bottom and the pathway is sharply off when the monomer is
scarce. Then the dimer is limiting for the two ligand classes: a dimer
holding VLDL is a dimer not taking an apoB48 particle, so the competing
reaction is the uptake in l06_apobr, and through it the Commander
sorting capacity that LDLR also draws on (l08_commander, l08_ldlr) --
less apoB48 entry means less receptor queued for sorting and more
capacity left for LDLR recycling. The ligand classes compete for one
site because they are recognised through the same determinant, the
APO-B48 sequence or its equivalent domain in APO-B100.

Conditional on cell state, from the summation's last sentence. The
monomer's effective delivery to the surface is suppressed by the
PPARalpha available in l10_ppara, the sum of free and SUMO1-marked
receptor that module already uses to scale PDK4 delivery. That makes
this route respond to everything upstream of PPARalpha availability --
its clock-driven supply in l07_ppara, its NCOR1 masking, the
ligand-dependent release of that mask in l08_fabp1_nuclear -- so an
agonist-rich state lowers lipoprotein uptake here. Measured: the
direction, in vivo, for PPAR alpha and gamma activators and for
pitavastatin. Assumed: everything else about it. The magnitude is a
0.5 fraction at saturation with a 1 U half response, the same
saturating shape and midpoint l10_ppara uses for induction, and it
stands in for a transcriptional mechanism that is not resolved: no
APOBR gene, element or message is added here, and the suppression acts
on the effective delivery instead. PPAR gamma, the statin and their
separate pathways are not represented; only the PPARalpha term is, and
it is read, not consumed.

Measured, borrowed and assumed, for the rest. Measured: that the
receptor is a dimer, that both ligand classes bind it, and the shared
determinant. No affinity, no dimerisation constant and no rate is
reported in the summation's sources. Borrowed: the 0.5/(U T) pairing
coefficient from the ABCG1 half-transporter dimer in l08_abcg1, and the
1/(U T) capture with 2 T residence of the cell's standard binding
contact for the VLDL complex. Assumed: that dimerisation is reversible
only through retirement, so no dissociation step is added; that the
dimer, not the monomer, is what l06_apobr's uptake already uses, which
is why its cohort is fed from here rather than duplicated; and that
VLDL binding is reversible, which the event's own form -- a binding
reaction, with internalisation curated separately -- supports.
What the one supply coefficient absorbs: APOBR transcription,
translation, trafficking and the macrophage context itself. The
hepatocyte total of 3.3e5 APOB copies per cell (PMID 35579278, EV2 Tab3
row 3100) is a gene-level count for the ligand's apolipoprotein in the
wrong cell type for this receptor and sets nothing here.

Starting amounts are zero for the monomer, the ligand and the complex:
none present, not unknown. l06_apobr keeps its own 0.5 U surface dimer
cohort, so with no monomer supplied the existing comparison is
unchanged and this route only adds to it.

Ownership: l06_apobr keeps the dimer cohort, its uptake and its sorting
path; l10_ppara keeps the receptor pools; this module owns the monomer,
its supply and loss, the VLDL pool and the complex.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount,
    reads_flow, spend,
)
from runs.contributions.l06_apobr import surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import marked, receptor
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DimerAssembly(Component):
    """Two half-receptors make one binding unit.

    The product is l06_apobr's own surface cohort, so the dimer that
    takes apoB48 particles there and the dimer that binds VLDL here are
    the same pool. No dissociation step: see the module note.
    """

    source = (
        "R-HSA-8854408 states a dimeric receptor; no dimerisation "
        "constant is reported. Borrow the 0.5/(U T) pairing of the "
        "ABCG1 half-transporter dimer in l08_abcg1, the cell's only "
        "other obligate surface homodimer."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * monomer * monomer,
                     per_cycle=[spend(2, monomer), form(1, dimer)], publish_extent=True)


class VldlCapture(EffectorBinding):
    source = (
        "R-HSA-8854408 with Gianturco et al. 1998 and Brown et al. 2000 "
        "for binding and internalisation of triglyceride-rich and "
        "hypertriglyceridemic VLDL particles, and Bradley et al. 1999 "
        "for recognition of APO-B48 or the equivalent domain of "
        "APO-B100 -- the same determinant as the apoB48 particles of "
        "l06_apobr, hence one site for both. No affinity is reported, "
        "so borrow the cell's 1/(U T) capture and 2 T residence."
    )


class PparaSuppression(Component):
    """PPARalpha availability lowers the effective receptor delivery."""

    source = (
        "R-HSA-8854408 summation with Haraguchi et al. 2003 and "
        "Kawakami et al. 2005: PPAR alpha and gamma activators, and "
        "pitavastatin, suppress the APOBR pathway in vivo and reduce "
        "APOBR-mediated macrophage lipid accumulation. Direction only. "
        "Read the same available receptor l10_ppara uses, free plus "
        "SUMO1-marked, with its 1 U half response; the 0.5 fraction at "
        "saturation is assumed and absorbs an unresolved "
        "transcriptional mechanism. The receptor is read, not spent."
    )
    free_receptor: Stock = reads_amount(U)
    marked_receptor: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    half = parameter(1 * U, within=(0.001, 1000))
    fraction = parameter(0.5, within=(0, 1))
    _available = free_receptor + marked_receptor
    suppress = control(target=supply,
                       replace=supply.baseline
                       * (1 - fraction * _available / (half + _available)))


monomer = cell.stock(cytosol, "surface_apobr_monomer", U)
vldl = cell.stock(cytosol, "htg_vldl_outside", U)
bound = cell.stock(cytosol, "apobr_dimer_vldl", U)
supply = synthesis(monomer, 0 * U / T,
                   source="Optional macrophage APOBR cohort; none in the hepatic "
                          "reference cell. Raise it to exercise the route, and the "
                          "PPARalpha term then scales whatever is supplied.")
parts: tuple[Component, ...] = (
    DimerAssembly(monomer=monomer, dimer=surface).named("l08_apobr_dimer_assembly"),
    VldlCapture(site=surface, free=vldl, bound=bound).named("l08_apobr_vldl_capture"),
    PparaSuppression(free_receptor=receptor, marked_receptor=marked,
                     supply=supply.produce).named("l08_apobr_ppara_suppression"),
    supply,
    degradation(monomer, 0.05 / T,
                source="Assume a 20 T surface lifetime for the unpaired half, as "
                       "l08_abcg1 assumes for its half transporter. Not measured."),
    Access(pool=monomer).named("l08_surface_apobr_monomer_access"),
    Access(pool=vldl).named("l08_htg_vldl_outside_access"),
    Access(pool=bound).named("l08_apobr_dimer_vldl_access"),
)
# Illustrative: supply the monomer and a VLDL pulse against the standing
# apoB48 particle comparison, and compare imported apoB48 particles,
# free surface dimer and the Commander capacity left for LDLR recycling,
# at zero against raised PPARalpha. Count each receptor chain once across
# monomer, free dimer (twice), the VLDL complex (twice) and l06_apobr's
# internal and sorting pools, and each particle once across outside,
# bound and imported.
start: dict[Stock, Quantity] = {monomer: 0 * U, vldl: 0 * U, bound: 0 * U}
