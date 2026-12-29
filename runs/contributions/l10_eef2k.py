"""An active CaM-eEF2K pulse reduces reporter translocation capacity.

Compare matched unmarked and trimethylated free factor cohorts with
and without kinase. Include each phosphorylated form in its respective
factor balance. Each phosphate retains one ATP terminal group. Observe
l06_eef2 and l06_eef2kmt reporter completion, not global translation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_eef2 import active
from runs.contributions.l06_eef2kmt import modified
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FactorInactivation(Component):
    source = (
        "O00418 RHEA:21436, PMID 11015200. Use intact eEF2 apparent "
        "Km 1.2 micromolar at a local 1 micromolar/U. Do not convert "
        "mass-specific Vmax or use peptide kinetics. Assume both free "
        "forms compete equally, Thr56 phosphorylation excludes ribosome "
        "loading and phosphatase recovery is slow on this pulse. Assume "
        "1/T turnover at saturating substrates and 1 U ATP midpoint."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * kinase * donor / (1 * U + donor) / (1.2 * U + plain + methyl)
    mark = cycle(rate=_capacity * plain,
                 per_cycle=[move(1, plain, blocked), move(1, donor, spent)], publish_extent=True)
    mark_methyl = cycle(rate=_capacity * methyl,
                        per_cycle=[move(1, methyl, both), move(1, donor, spent)], publish_extent=True)


kinase = cell.stock(cytosol, "active_cam_eef2k", U)
blocked = cell.stock(cytosol, "eef2_t56p", U)
both = cell.stock(cytosol, "eef2_trimethyl_t56p", U)
reaction = FactorInactivation(kinase=kinase, plain=active, methyl=modified,
                              blocked=blocked, both=both, donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(kinase, 0 * U / T, source="Optional pulse includes CaM loading and kinase activation."),
    degradation(kinase, 0.05 / T, source="Borrow free eEF2 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {kinase: 0 * U, blocked: 0 * U, both: 0 * U}
