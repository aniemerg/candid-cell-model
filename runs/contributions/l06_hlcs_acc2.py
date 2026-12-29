"""P50747, PMID 14613969 and PMC3265863. Resolve biotin loading of
an apo-ACC2 pulse on the cytosolic face. Cytosolic HLCS is distinct
from l03_hlcs matrix enzyme. Leave direct holoenzyme input off.
Compare CPT1 availability across biotin pulses at equal acetyl-CoA.
One biotin in each intermediate or new active site until retirement.
One ATP becomes one PPi plus bound adenylate then free AMP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_acacb import active
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Acc2Biotinylation(Component):
    source = (
        "PMC3265863, isolated human ACC2 biotin carrier domain. "
        "Transfer limits the two-step reaction. Borrow activation "
        "from l03_hlcs with 224 nM per U biotin (PMID 10590022). "
        "Assume 0.1/T transfer at unit apo sites, below the 0.25/T "
        "activation rate at unit ATP and biotin. No cellular fit."
    )
    ligase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    biotin: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    half = parameter(1 * U, nonnegative=True)
    activation = parameter(1 / T, nonnegative=True)
    transfer = parameter(0.1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ligase, capacity=limit * ligase, grant=proportional)
    adenylate = cycle(
        rate=activation * ligase * biotin / (half + biotin) * atp / (1 * U + atp),
        per_cycle=[spend(1, biotin), spend(1, atp), spend(1, ligase), form(1, bound), form(1, ppi)],
    )
    attach = cycle(
        rate=transfer * bound * apo,
        per_cycle=[spend(1, bound), spend(1, apo), form(1, holo), form(1, amp), form(1, ligase)],
        publish_extent=True,
    )


ligase, bound, biotin, apo = (
    cell.stock(cytosol, name, U) for name in
    ("free_hlcs", "hlcs_biotinyl_amp", "biotin", "outer_surface_apo_acc2")
)
parts: tuple[Component, ...] = (
    Acc2Biotinylation(ligase=ligase, bound=bound, biotin=biotin, apo=apo,
                      holo=active, atp=atp_c, amp=amp, ppi=ppi),
    synthesis(ligase, 0.05 * U / T, source="Borrow unit idle scale of matrix HLCS."),
    degradation(ligase, 0.05 / T, source="Borrow 20 T free HLCS lifetime."),
)
start: dict[Stock, Quantity] = {ligase: 1 * U, bound: 0 * U, biotin: 0 * U, apo: 0 * U}
