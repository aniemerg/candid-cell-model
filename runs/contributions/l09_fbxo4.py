"""PMID 16732330 supports pT286-dependent CRM1 export. Interpret
the existing eligible cyclin D1 pulse as pT286. PMID 17081987
supports FBXO4 and alphaB crystallin recognition in cell and
reconstitution assays. Restrict this route to competent receptor
sets supplied in that context. Compare nuclear AMBRA1 commitment
with cytosolic disposal. Include both transport complexes and both
proteasome pathways in the cyclin balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_mitf_exit import MitfExit, pore
from runs.contributions.l09_ambra1 import cyclin
from runs.contributions.l09_btrc import ScfAssembly, PerRecognition, core, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CyclinExit(MitfExit):
    source = (
        "Assume one XPO1 and Ran-GTP per phosphocyclin, borrowing MITF "
        "1.5/T passage and 0.5/T abort. Retain phosphorylation after "
        "RanBP2 stripping. Neglect reimport during the comparison."
    )


class CyclinRecognition(PerRecognition):
    source = (
        "Pool dimerization and CRYAB availability into one competent "
        "FBXO4 receptor equivalent per SCF. Borrow BTRC 1 T docking "
        "at unit input, 2 T escape and one donor package per commitment."
    )


bound = cell.stock(nucleus, "xpo1_ran_p286_ccnd1", U)
arrived, outside, receptor, active, held, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "xpo1_ran_p286_ccnd1", "exported_p286_ccnd1", "fbxo4_cryab_sets",
        "active_scf_fbxo4", "scf_fbxo4_p286_ccnd1", "tagged_exported_ccnd1",
        "proteasome_exported_ccnd1", "exported_ccnd1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    CyclinExit(bound=bound, cargo=cyclin, receptor=pore.xpo1, ran=pore.ran_gtp,
               arrived=arrived, ranbp2=pore.ranbp2, stripped=pore.stripped, outside=outside),
    ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_fbxo4"),
    synthesis(receptor, 0 * U / T, source="Optional FBXO4 CRYAB cohort."),
    degradation(active, 0.1 / T, source="Borrow BTRC idle 10 T lifetime."),
    CyclinRecognition(ligase=active, client=outside, bound=held, package=donor, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_exported_ccnd1"),
    Process(bound=busy, free=free, products=products).named("process_exported_ccnd1"),
    *(Access(pool=s).named("fbxo4_" + label + "_access") for s, label in (
        (cyclin, "nuclear"), (bound, "exit"), (active, "assembled"), (held, "client"),
    )),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (bound, arrived, outside, receptor, active, held, tagged, busy, products)
}
