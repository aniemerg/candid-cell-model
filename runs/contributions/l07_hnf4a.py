"""AMPK alpha2 can limit HNF4α homodimer input to hepatic F7.

PMID 12740371 supports AMPK phosphorylation at the site reported as
S304, impaired dimerization and faster loss. Use a limiting case with
free phosphorylated chains excluded from pairing. Select the existing
alpha2-beta2-gamma1 trimer and assume rapid nuclear access. Hepatocyte
total PRKAA2 cannot define that active fraction. No extra AMPK supply.

PMID 11110717 supports HNF4 activation of human F7 in hepatic reporters.
Use a distinct HNF4 element per regulated promoter and rapid independent
coincidence with the existing CLOCK/NPAS2 weights. At the optional
0.001 U F7 promoter setting assign up to 0.001 U of that same cohort
to HNF4 dependence by supplying matching elements. Assume 0.0001 U
residual weight in the occupancy denominator. No extra Pol II
weight. With no allocated elements retain the original response.

At fixed positive HNF4 input vary active AMPK. Follow dimer capture,
F7 message and ER donor consumption. Count two chains per free or
bound dimer. Each transfer returns ADP and leaves one phosphate on
the excluded chain through retirement. End at the shared ER product.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs.contributions import l07_f7 as f, l07_prkaa2_pgc1 as a
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Hnf4Pair(GmncDimer):
    source = "PMID 12740371. Assume 1/(U T) pairing and 2 T mean free dimer residence."


class Hnf4Requirement(Component):
    source = "PMID 11110717. Assume unoccupied HNF4 elements silence the assigned fraction."
    output: Flow = reads_flow(U / T)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    limit = control(target=output, replace=output.baseline * (0.0001 * U + bound)
                    / (0.0001 * U + bound + vacant))


chain, excluded, dimer, element, held = (
    cell.stock(nucleus, name, U) for name in
    ("hnf4a_chain", "hnf4a_ampk_phosphate", "hnf4a_homodimer", "f7_hnf4_element", "f7_hnf4_bound")
)
output, = (part for part in f.parts if isinstance(part, f.F7Transcript))
parts: tuple[Component, ...] = (
    synthesis(chain, 0 * U / T, source="Optional hepatic HNF4α chain pulse."),
    degradation(chain, 0.1 / T, source="Borrow 10 T nuclear lifetime."),
    degradation(excluded, 0.2 / T, source="Assume doubled free loss. PMID 12740371 supports direction."),
    a.AlphaTwoTransfer(kinase=a.active, client=chain, marked=excluded, atp=a.atp_c, adp=a.adp_c,
                       signal=a.amp).named("hnf4a_priming"),
    Hnf4Pair(chain=chain, pair=dimer),
    RemodelerAccess(pool=chain).named("hnf4a_chain_access"),
    RemodelerAccess(pool=dimer).named("hnf4a_dimer_access"),
    NucleosomeContact(reader=dimer, free=element, bound=held).named("hnf4a_f7_binding"),
    Hnf4Requirement(output=output.transcript, vacant=element, bound=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, excluded, dimer, element, held)}
