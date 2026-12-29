"""P50747, PMID 14613969 and PMC3265863. Resolve biotin loading of
an apo-ACC2 pulse on the cytosolic face. Cytosolic HLCS is distinct
from l03_hlcs matrix enzyme. Leave direct holoenzyme input off.
Compare CPT1 availability across biotin pulses at equal acetyl-CoA.
One biotin in each intermediate or new active site until retirement.
One ATP becomes one PPi plus bound adenylate then free AMP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_acacb import active
from runs.contributions.l03_hlcs import PccaBiotinylation
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Acc2Biotinylation(PccaBiotinylation):
    source = (
        "PMC3265863, isolated human ACC2 biotin carrier domain. "
        "Transfer limits the two-step reaction. Borrow activation "
        "from l03_hlcs with 224 nM per U biotin (PMID 10590022). "
        "Assume 0.1/T transfer at unit apo sites, below the 0.25/T "
        "activation rate at unit ATP and biotin. No cellular fit."
    )


ligase, bound, biotin, apo = (
    cell.stock(cytosol, name, U) for name in
    ("free_hlcs", "hlcs_biotinyl_amp", "biotin", "outer_surface_apo_acc2")
)
parts: tuple[Component, ...] = (
    # Cytosolic biotin is drawn by adenylation here and by matrix entry
    # in l03_biotin_entry.
    Access(pool=biotin).named("cytosolic_biotin_access"),
    # The adenylated intermediate now serves two acceptors: apo-ACC2
    # here and the PCCA precursor in l08_pcca_precursor_biotin, whose
    # transfer is the fast one (PMID 22123817). Publish its allocation.
    Access(pool=bound).named("cytosolic_hlcs_biotinyl_amp_access"),
    Acc2Biotinylation(ligase=ligase, bound=bound, biotin=biotin, apo=apo,
                      holo=active, atp=atp_c, amp=amp, ppi=ppi, transfer=0.1 / (U * T)),
    synthesis(ligase, 0.05 * U / T, source="Borrow unit idle scale of matrix HLCS."),
    degradation(ligase, 0.05 / T, source="Borrow 20 T free HLCS lifetime."),
)
start: dict[Stock, Quantity] = {ligase: 1 * U, bound: 0 * U, biotin: 0 * U, apo: 0 * U}
