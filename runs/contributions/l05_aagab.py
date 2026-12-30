"""Q6PD74 AAGAB. One chaperone pool serves AP1 as well as AP2 assembly.

The AP2 role is already present: l11_ap2a2 and l11_ap2a1 let AAGAB
capture an alpha chain, add sigma2 and hand over to CCDC32. That
module owns the AAGAB stock. AP2 is the adaptor through which the
EGFR effect of the function lead (PMID 23064416, keratinocytes with
reduced AAGAB) is usually read. No direct AAGAB to EGFR contact is
claimed there or here.

Distinct step added here. Wan et al. 2021 (J Cell Sci 134:jcs258587,
doi 10.1242/jcs.258587; human cell lines, AAGAB knockout): AAGAB
binds the gamma and sigma1 subunits of AP1, AP1 subunits are lost and
AP1 cargo sorting fails without it, and AAGAB is absent from the
finished adaptor.

Recruited partner: a free gamma1 chain, held 1:1. Sigma1 joins the
held chain, and a beta1:mu1 half completes one AP-1A, releasing AAGAB.
Second step affected, twice. Each finished complex adds to the AP-1A
pool of l09_clvs1 that TYRP1, mannose 6-phosphate receptor and
clavesin sorting draw on. Each AAGAB holding gamma1 is absent from
alpha capture, so an AP1 assembly pulse slows AP2 production and the
other way round.

Approximations. Beta1 and mu1 enter as one preformed half, an
assumption by analogy with AP2. No CCDC32-like second chaperone is
known for AP1 and none is used. Held chains are protected from the
first-order loss of free chains, which stands in for the measured loss
of AP1 subunits without AAGAB.

All inputs are optional cohorts and start empty. Compare AP-1A formed
and AP2 completions at equal chain supply across AAGAB. Illustrative,
untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_clvs1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap2a2 import aagab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaAssembly(Component):
    source = (
        "Q6PD74, doi 10.1242/jcs.258587. No rate is measured there. "
        "Borrowed from l11_ap2a2: 1 T for each encounter at unit "
        "partner supply. Assumed: 2 T residence of a chain on AAGAB "
        "before sigma1 joins, after which assembly is committed. "
        "One of each chain per finished AP-1A."
    )
    gamma: Stock = reads_amount(U)
    sigma: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * chaperone * gamma,
                 per_cycle=[move(1, gamma, captured), spend(1, chaperone)])
    leave = cycle(rate=escape * captured,
                  per_cycle=[move(1, captured, gamma), form(1, chaperone)])
    join = cycle(rate=association * captured * sigma,
                 per_cycle=[move(1, captured, pair), spend(1, sigma)])
    finish = cycle(rate=association * pair * half,
                   per_cycle=[move(1, pair, complete), spend(1, half), form(1, chaperone)],
                   publish_extent=True)


chains = ("ap1g1", "ap1s1", "ap1b1_ap1m1_half")
gamma, sigma, half = inputs = tuple(cell.stock(cytosol, "available_" + name, U) for name in chains)
captured = cell.stock(cytosol, "aagab_ap1g1", U)
pair = cell.stock(cytosol, "aagab_ap1g1_sigma1", U)
parts: tuple[Component, ...] = (
    GammaAssembly(gamma=gamma, sigma=sigma, half=half, chaperone=aagab,
                  captured=captured, pair=pair, complete=adaptor).named("l05b_aagab_ap1_assembly"),
    *(part for name, protein in zip(chains, inputs) for part in (
        Access(pool=protein).named("l05b_" + name + "_assembly_access"),
        synthesis(protein, 0 * U / T, source="Optional free AP1 assembly cohort. No Translation makes it."),
        degradation(protein, 0.1 / T, source="Match the 10 T free AP2 chain lifetime of l11_ap2a2."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*inputs, captured, pair)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=captured).named("bl_l05_aagab_captured_access"),
)
