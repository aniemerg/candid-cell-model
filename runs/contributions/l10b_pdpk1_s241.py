"""R-HSA-9860796. Serine-241 on the PDPK1 activation loop is what turns
the translated precursor into the active kinase, and nothing in this cell
was doing it.

Reactome places this in the high-laminar-flow pathway where PIEZO1 and
PECAM1:CDH5:KDR signal in endothelial cells, with P2RY2 as the
regulator, and files it as a black-box event, so it names no catalyst.

What was missing. l04_meis3 drives PDPK1 transcription from the MEIS3
promoter and translates it to new_pdpk1, with its own note that no
mature kinase activity should be inferred, so that pool was a dead end.
l05_ins_eif4b declares active_pdpk1, uses it to prime AKT1 at Thr308,
and reached it from that precursor by an unconditional one-T folding
flow, with its own note that the step was an assumption. That shortcut
cost no ATP, read no signal and could not be regulated. It is removed
there and this step takes its place as the one owner: one precursor
becomes one active kinase and one ATP becomes ADP, with the phosphate
carried on the protein. l06_pdpk1_sgk2 and l05_pdpk1_pkn2_dock draw on
the same active pool.

What was measured. Gao and Harris 2006 (Bioorg Chem 34:200-23, PMID
16780920) showed in vitro that autophosphorylation events are required
to reconstitute PDK1 catalytic activity and that the PH domain regulates
them. The PH domain is the PIP3 sensor, and l05_ins_eif4b already holds
the PIP3 pool, so the activation is gated on it here. Wang et al. 2021
(J Clin Invest 131, PMID 34499618) showed that protein kinase N2
mediates flow-induced endothelial NOS activation and vascular tone, and
this cell already docks PKN2 on PDK1 in l05_pdpk1_pkn2_dock, which is
why the flow context Reactome gives this event is the right one.

What distinguishes the changed form, and what sees it. The precursor
does nothing in this cell; the Ser241 form is the kinase three modules
read. It primes AKT1 at Thr308 in l05_ins_eif4b, and that active AKT1 is
what l10_enos_hsp90_akt recruits onto the HSP90-scaffolded eNOS dimer
and what l10_nos3_s1177 uses to phosphorylate Ser1177, so flow now
reaches nitric oxide output through two routes at once: AKT and the PKN2
that PMID 34499618 puts on the same path. It also activates SGK2
(l06_pdpk1_sgk2) and holds PKN2 at its hydrophobic motif
(l05_pdpk1_pkn2_dock), which compete for the same active pool through
the share that module owns.

The form of the step, and what the effective rate absorbs. Reactome
assigns no catalyst, and whether Ser241 is phosphorylated in trans by
PDK1 itself or by another kinase is unresolved, so this uses a small
constant term plus a term proportional to the active kinase already
present. The constant seeds the pool, which would otherwise never start
from zero, and absorbs both the residual activity of the unphosphorylated
enzyme and any other kinase; the proportional term carries the trans
autophosphorylation the in vitro reconstitution supports. Together they
make activation accelerate once it begins, which is what an activation
loop does, but neither coefficient is measured.

Counts. One precursor gives one active kinase; the pool total is
precursor plus active plus whatever the l05_ins_eif4b loss has removed.
One ATP to ADP per event, with no free phosphate, since the phosphate
stays on the protein. Magnesium and water are buffered.

Optional context. With a MEIS3 pulse supplying precursor, follow active
PDK1, primed AKT1, eNOS Ser1177 and nitric oxide as PIP3 and
UTP-occupied P2RY2 vary, and compare the run with the proportional term
switched off to see the seeded-only activation. Implemented from the
equations and parse-checked only. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_meis3 import precursor
from runs.contributions.l05_ins_eif4b import pdpk, pip3
from runs.contributions.l06_p2ry2 import bound as occupied_p2ry2
from runs.contributions.l10_exchange import adp_c, atp_c


class ActivationLoopPhosphorylation(Component):
    source = (
        "R-HSA-9860796, PDPK1 O15530 Ser241, a Reactome black-box event "
        "with P2RY2 P41231 as its regulator and no assigned catalyst. "
        "Measured, PMID 16780920: autophosphorylation events are required "
        "to reconstitute PDK1 catalytic activity in vitro, and the PH "
        "domain regulates them; that domain is the PIP3 sensor, hence the "
        "PIP3 term, and the paper gives no rate or PIP3 dependence. "
        "Measured, PMID 34499618: PKN2 mediates flow-induced endothelial "
        "NOS activation, which places this event on the flow path this "
        "cell already represents through the PDK1:PKN2 docking of "
        "l05_pdpk1_pkn2_dock. Borrowed: one ATP to ADP per protein "
        "phosphorylation with the kinase retained and the rate linear in "
        "ATP, as in the surface pumps and kinases of this cell, and the "
        "1 U midpoints used for unit partners throughout. Assumed: a "
        "0.1/(U T) seed and a 1/(U U T) trans term, so that the "
        "proportional route dominates once about 0.1 U of active kinase "
        "exists; a fivefold ceiling on stimulation by UTP-occupied P2RY2, "
        "which carries Reactome's regulation assignment as a direction "
        "only. Both midpoints are positive, so neither divisor is ever "
        "zero. Not modeled: the PIEZO1 and PECAM1:CDH5:KDR arms of the "
        "same pathway, which would double-gate the step on inputs with no "
        "resolved order, dephosphorylation of Ser241, and the Thr513 and "
        "Ser396 sites the same in vitro work discusses."
    )
    precursor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    seed = parameter(0.1 / (U * T), nonnegative=True)
    trans = parameter(1 / (U * U * T), nonnegative=True)
    lipid_midpoint = parameter(1 * U, within=(0.001, 1000))
    receptor_midpoint = parameter(1 * U, within=(0.001, 1000))
    stimulation = parameter(4, nonnegative=True)
    phosphorylate = cycle(
        rate=(seed + trans * active) * precursor * atp
        * lipid / (lipid_midpoint + lipid)
        * (1 + stimulation * receptor / (receptor_midpoint + receptor)),
        per_cycle=[move(1, precursor, active), move(1, atp, adp)],
        publish_extent=True,
    )


# No stock is declared here. The precursor belongs to l04_meis3 with its
# transcription and translation, the active kinase and the PIP3 pool to
# l05_ins_eif4b with its loss and the access policy l05_pdpk1_pkn2_dock
# carries, the UTP-occupied receptor to l06_p2ry2, and the nucleotides to
# l10_exchange. The precursor is spent only here.
parts: tuple[Component, ...] = (
    ActivationLoopPhosphorylation(
        precursor=precursor, active=pdpk, lipid=pip3, receptor=occupied_p2ry2,
        atp=atp_c, adp=adp_c,
    ).named("l10b_pdpk1_serine_241"),
)
start: dict[Stock, Quantity] = {}
