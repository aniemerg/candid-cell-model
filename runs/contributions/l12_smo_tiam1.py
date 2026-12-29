"""Q99835 on Q13009. The SMO cytoplasmic tail holds TIAM1.

PMID 20654717 (Sasaki, Kurisu and Kengaku, Mol Cell Neurosci
2010;45:335-344) is the record that carries this signed edge, and the
step it names is a physical one: Smoothened interacts with Tiam1 through
its cytoplasmic C-terminal region. In cultured hippocampal neurons Smo
knockdown induced dendritic spine formation independently of
Gli-mediated transcription, and inhibiting Tiam1 or Rac1 suppressed that
induction, which places the Tiam1-Rac1 arm downstream of Smo in a
Gli-independent module; in mouse embryonic fibroblasts Shh remodelled
actin without transcriptional activation. PMID 23074268 (Robbins, Fei
and Riobo, Sci Signal 2012;5:re6) is a review of the Hedgehog network
that describes this noncanonical Smo-dependent, Gli-independent category
but names neither Tiam1 nor Rac1.

The sign, stated plainly. OmniPath records this edge as positive, and
the cited experiment does not reproduce that: removing Smo raised
Tiam1- and Rac1-dependent spine formation, so in that cell Smo restrains
the cascade. What this module implements is therefore the contact the
record demonstrates and the restraint it implies, not a positive effect:
SMO sequesters free TIAM1 on its cytoplasmic tail. No transcriptional
step is added, which the record explicitly rules out for this arm.

What changes for a downstream partner of TIAM1. Sequestered TIAM1 is out
of available_tiam1, so l01_tiam1 recruits less of it to PIP2 and to
PIP3, its Rac1 exchange falls and less Rac1-GTP is made, which the PAK3
route and the other readers of that pool see; the free Rac1-GDP left
over stays available to the other exchange factors that draw on it.
The coupling runs both ways: TIAM1 held on the tail also takes
periciliary SMO out of the pool that l01_smo_entry moves laterally into
the cilium, so the GLI1 and GPR161 comparisons there respond to TIAM1
supply.

Context and limits. The record works in hippocampal neurons and in mouse
embryonic fibroblasts; this cell has no neuron and no spine, so the
spine readout is not represented and the run count of Rac1 exchange
stands in its place. The SMO cohort reused here is the periciliary
membrane pool of l12_fbf1, the cytoplasmic-tail-bearing SMO this cell
carries; the record's neuronal plasma membrane is not a separate
compartment here, and that substitution is the first thing to replace.
No claim is made about the ciliary SMO states of l01_wwp1_smo or the
EvC complex of l12_evc2, which the evidence line names only as a
possible handle and which this contact does not require.

Values. Measured in the source: the SMO-TIAM1 contact and its mapping to
the SMO C-terminal cytoplasmic region, and the Tiam1 and Rac1
requirement for the spine phenotype. Not in it: any affinity, rate,
stoichiometry, or the fraction of either protein engaged. Borrowed:
1/(U T) association and a 2 T residence, the unit scales this cell uses
for assumed partners. Assumed: one TIAM1 per SMO tail, that a held TIAM1
cannot reach the lipids, and that the complex is reversible with neither
partner consumed.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_tiam1 import free as tiam1
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fbf1 import outside as smo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmoTailCapture(Component):
    """SMO's cytoplasmic C-terminal region holding one free TIAM1."""
    source = (
        "PMID 20654717: Smoothened interacts with Tiam1 through its "
        "cytoplasmic C-terminal region, and the Tiam1-Rac1 arm is "
        "Gli-independent. Direction only; the paper reports no rate or "
        "affinity. Borrow 1/(U T) association and 0.5/T release, the "
        "unit scale and 2 T residence used for assumed partners here. "
        "One TIAM1 per tail, both partners retained in the complex, and "
        "a held TIAM1 is out of reach of PIP2 and PIP3."
    )
    receptor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * receptor * factor,
                 per_cycle=[move(1, factor, held), spend(1, receptor)], publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, factor), form(1, receptor)])


held = cell.stock(cytosol, "periciliary_smo_tiam1", U)
parts: tuple[Component, ...] = (
    SmoTailCapture(receptor=smo, factor=tiam1, held=held).named("l12_smo_tiam1_capture"),
    Access(pool=held).named("l12_smo_tiam1_access"),
)
# available_tiam1 keeps the share inside TiamRecruitment in l01_tiam1 and
# periciliary_membrane_smoothened keeps periciliary_smo_access; neither is
# duplicated. The complex counts once toward SMO and once toward TIAM1.
# Compare Rac1-GTP, PAK3 activation and ciliary SMO entry across TIAM1
# input at fixed periciliary SMO, then across SMO at fixed TIAM1.
start: dict[Stock, Quantity] = {held: 0 * U}
