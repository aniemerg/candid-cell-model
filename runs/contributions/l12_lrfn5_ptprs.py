"""LRFN5 bridges to the same apposed PTPRS that SALM3 needs.

Q96NI6 (UniProtKB 2026_04) LRFN5 / SALM5: membrane, single-pass type I;
function lead "cell adhesion molecule that mediates homophilic cell-cell
adhesion in a Ca(2+)-independent manner"; GO:0099560 involved_in synaptic
membrane adhesion (IBA); GO:0098839 is_active_in postsynaptic density
membrane (IBA); entry references PMID:18227064 and PMID:18585462. The two
GO lines are ancestral inferences, so the molecular form is taken from the
function lead's homophilic, calcium-independent adhesion and from the
family's established presynaptic partner, the LAR-family receptor tyrosine
phosphatases; LRFN5 is the SALM that carries no C-terminal PDZ-binding
motif, which is why it is given no DLG4 contact here.

Already present, and what this adds. l01_salm3 defines SalmBridge: a
surface SALM dimerizes, and one dimer captures two apposed PTPRS molecules
to make a trans bridge, reversibly. l12_salm_dlg4 holds the three
PDZ-motif SALMs on DLG4 and l01_salm_cis pairs them laterally. LRFN5 was
missing, and it is added by reusing that bridge rather than by writing a
second adhesion mechanism, with one difference that the record supports:
its dimer is not a DLG4-bound dimer, so it has its own free surface pool
and its own dimer pool instead of drawing on the scaffolded SALM3 cohort.

Which subunit is limiting, and what responds. `apposed_meb_ptprs`, the
presynaptic phosphatase cohort declared in l01_salm3, is finite and is
what both bridges consume two of. Every pair LRFN5 takes is a pair SALM3
cannot bridge with, so the SALM3-DLG4-PTPRS junction count falls as LRFN5
rises, and release returns both molecules whole. Because that pool is now
spent by two components, this change adds the one allocation policy it
needs, in its owner's file. LRFN5 is counted across its free surface pool,
its dimer and its bridge; each bridge holds one dimer, so two LRFN5, and
two PTPRS.

Units and provenance. Measured: nothing new; the record gives no affinity,
rate, stoichiometry or copy number, and the hepatocyte tables in
shared-cell/evidence do not cover a neuronal adhesion molecule. Borrowed,
unchanged from SalmBridge so the two SALMs compete on amount alone:
0.5/(U T) dimerization, a lumped 1/(U^2 T) trans capture and 4 T dwell
times. Assumed: two PTPRS per bridge, inherited from the same class; the
effective surface supply and loss below, since LRFN5 has no transcript in
this cell and the module does not route it through the COPII export path
that l05_sdk1 and l05_sdk2 use, which is the first thing to add if surface
delivery matters; and a zero default supply, so the default run is
unchanged.

Illustrative comparison, not a prediction. At a fixed apposed PTPRS cohort
raise LRFN5 supply from zero and compare the two bridge pools and the free
phosphatase. Implemented and parse-checked only; not imported, compiled or
exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_salm3 import SalmBridge, opposing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Lrfn5Bridge(SalmBridge):
    source = (
        "Keep the SALM3 dimerization, trans capture and dwell values "
        "unchanged; the record gives none of its own. The homophilic, "
        "calcium-independent adhesion of the function lead is the "
        "dimerization step, and calcium is not represented in the rate "
        "because the lead states the contact does not depend on it. No "
        "DLG4 contact: this SALM has no PDZ-binding motif."
    )


single, dimer, junction = states = tuple(cell.stock(cytosol, label, U) for label in (
    "surface_lrfn5", "lrfn5_dimer", "lrfn5_ptprs_bridge",
))
# Owned here: the three pools above, one supply and one loss for the free
# surface cohort, and the two policies these pools need, since the free
# pool is spent by dimerization and by the loss, and the dimer by capture
# and by its own split. The apposed PTPRS cohort keeps its declaration and
# starting amount in l01_salm3, where this change adds its single policy.
parts: tuple[Component, ...] = (
    Lrfn5Bridge(single=single, dimer=dimer, opposing=opposing,
                junction=junction).named("l12_lrfn5_ptprs_bridge"),
    Access(pool=single).named("l12_surface_lrfn5_access"),
    Access(pool=dimer).named("l12_lrfn5_dimer_access"),
    synthesis(single, 0 * U / T,
              source="Optional surface LRFN5 supply, absorbing translation and export."),
    degradation(single, 0.05 / T, source="Assumed 20 T surface lifetime, as other optional cohorts."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
