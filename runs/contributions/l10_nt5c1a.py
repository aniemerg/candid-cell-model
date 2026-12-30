"""Q9BXI3 RHEA:27718. Optional muscle cN-I under an ADP pulse.

PMID 11133996, recombinant human cytosolic nucleotidase I. IMP Km
12.11 mM and Vmax 33.2 µmol/min/mg per UniProt. Use 121.1 U IMP
at l10_nt5c2's 100 µM/U, which keeps the lower affinity of cN-I
explicit. Model ADP-dependent activity alongside ATP-sensitive NT5C2.
Both draw IMP from IMPDH1 and produce inosine available to PNP or ENT1.

MAR04010. Compare AMPD1 and adenosine kinase flux as AMP competes
for the same NT5C1A sites. Each hydrolysis conserves one purine and
returns one Pi. Rephosphorylation by ADK costs one ATP per AMP.

R-HSA-109387 states the substrate as (2'-deoxy)purine nucleoside
5'-monophosphate, so the deoxy form belongs at this site and is added
here as a third competing substrate. PMID 11133996 assayed recombinant
human cN-I on AMP and IMP; no dAMP Km is in the supplied record, so the
dAMP site scale is borrowed from AMP (18.7 U at the l10_nt5c2 100 uM/U
mapping) and not measured. Borrowing the ribo value is the conservative
choice here: it neither invents a preference for the deoxy substrate nor
excludes it. dIMP is left out because l10_itpa owns that pool for a
different step and no cN-I measurement covers it.

Cytosolic dAMP comes from l10_ak1 and cytosolic deoxyadenosine is the
l10_ada1 pool, so this branch competes for dAMP with dNT-1 in
l10_nt5c_dc and with dAMP rephosphorylation, and the deoxyadenosine it
releases is what ADA1 then deaminates or deoxycytidine kinase
rephosphorylates. The pool keeps the ceiling already published for it in
l10_ak5; none is added here. With ADP low the whole site is quiet, so
the deoxy branch is as energy-state conditional as the other two.

dCMP joins the same catalytic site. Recombinant human NT5C1A dCMP Km
was 0.193 mM (PMID 11133996), translated to 1.93 U using the local
100 micromolar/U convention. Its product feeds DCK, which can make
dCMP again at one ATP per turn. DCTD and CMPK1 draw on the same dCMP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l08_ent1 import cyt
from runs.contributions.l09_ada2 import inside
from runs.contributions.l10_ada1 import da
from runs.contributions.l10_ak1 import damp
from runs.contributions.l10_dck import dc
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleNucleotidase(Component):
    source = (
        "ADP supports maximal activity. Assume 1 U ADP midpoint and "
        "zero default basal activity, with Mg and water buffered. "
        "Use NT5C2 1/T plateau for each substrate. BRENDA 652095 "
        "(PMID 11133996) reports AMP Km 1.87 mM with 1 mM ADP at "
        "pH 7 and 37 C, IMP Km 12.11 mM without ADP. Borrow both as "
        "site occupancy scales, not a matched specificity ratio."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    adenylate: Stock = reads_amount(U)
    adenosine: Stock = reads_amount(U)
    deoxyadenylate: Stock = reads_amount(U)
    deoxyadenosine: Stock = reads_amount(U)
    deoxycytidylate: Stock = reads_amount(U)
    deoxycytidine: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    basal = parameter(0, within=(0, 1))
    dcmp_half = parameter(1.93 * U, within=(0.001, 1000))
    _imp = substrate / (121.1 * U)
    _amp = adenylate / (18.7 * U)
    # Borrowed from AMP: R-HSA-109387 includes the 2'-deoxy substrate but
    # PMID 11133996 reports no dAMP Km. All substrates share one site, so the
    # deoxy term enters the same denominator rather than adding capacity.
    _damp = deoxyadenylate / (18.7 * U)
    _dcmp = deoxycytidylate / dcmp_half
    _activation = basal + (1 - basal) * signal / (1 * U + signal)
    _available = turnover * enzyme * _activation / (1 + _imp + _amp + _damp + _dcmp)
    release = cycle(
        rate=_available * _amp,
        per_cycle=[move(1, adenylate, adenosine), form(1, pi)],
        publish_extent=True,
    )
    hydrolyze = cycle(
        rate=_available * _imp,
        per_cycle=[move(1, substrate, product), form(1, pi)],
        publish_extent=True,
    )
    # One purine conserved and one Pi returned, as in the other two arms.
    release_deoxy = cycle(
        rate=_available * _damp,
        per_cycle=[move(1, deoxyadenylate, deoxyadenosine), form(1, pi)],
        publish_extent=True,
    )
    release_deoxycytidine = cycle(
        rate=_available * _dcmp,
        per_cycle=[move(1, deoxycytidylate, deoxycytidine), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nt5c1a", U)
reaction = MuscleNucleotidase(
    adenylate=amp, adenosine=cyt, deoxyadenylate=damp, deoxyadenosine=da,
    deoxycytidylate=dcmp, deoxycytidine=dc,
    enzyme=active, signal=adp_c, substrate=imp, product=inside, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional pulse of muscle enzyme."),
    degradation(active, 0.05 / T, source="Borrow NT5C2 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
