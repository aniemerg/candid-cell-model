"""OPM-P11802-Q9Y4H2. PMID 26657864 supports Ser388 transfer
by cyclin D3-CDK4 and increased insulin signaling in adipocytes.
Select this cytosolic holoenzyme. Supply it already active and omit
EGFR input. Restrict the comparison to a short insulin pulse.

At matched active INSR vary active D3-CDK4 and compare shared
PI3K redistribution, PIP3 and AKT2 priming. Count IRS2 in the
common free and tyrosine-marked pools, plus their bound or doubly
marked derivatives. One ATP per protein mark and lipid phosphate.
No unliganded serine mark can directly convert lipid.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l08_egfr_irs2 as irs
from runs.contributions.l06_celf1 import active
from runs.contributions.l06_insr import active as insr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdipocyteIrs(Component):
    source = (
        "Assume INSR first, one effective docking tyrosine as in "
        "l08_egfr_irs2 at 0.1/T with unit receptor and ATP. Let CDK4 "
        "access only free marked scaffold at 1/T with unit kinase and "
        "ATP. Represent positive signaling by a twofold gain of bound "
        "PI3K effective lipid conversion. This is a sensitivity assumption "
        "without measured catalytic gain. Buffer Mg and protons."
    )
    receptor: Stock = reads_amount(U)
    cdk: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    tyrosine: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    recruit = parameter(0.1 / (U * U * T), nonnegative=True)
    reinforce = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    prime = cycle(rate=recruit * receptor * idle * atp,
                  per_cycle=[move(1, idle, tyrosine), move(1, atp, adp)], publish_extent=True)
    mark = cycle(rate=reinforce * cdk * tyrosine * atp,
                 per_cycle=[move(1, tyrosine, both), move(1, atp, adp)], publish_extent=True)
    signal = cycle(rate=gain * irs.path.conversion * complexed * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


both = cell.stock(cytosol, "tyrosine_pser388_irs2", U)
bound = cell.stock(cytosol, "tyrosine_pser388_irs2_pi3k", U)
parts: tuple[Component, ...] = (
    AdipocyteIrs(receptor=insr, cdk=active, idle=irs.idle, tyrosine=irs.marked, both=both,
                 complexed=bound, lipid=irs.pip2, product=irs.pip3, atp=irs.atp_c, adp=irs.adp_c),
    Access(pool=irs.marked).named("tyrosine_irs2_access"),
    irs.IrsTwoBinding(site=both, free=irs.free, bound=bound).named("pser388_irs2_docking"),
)
start: dict[Stock, Quantity] = {both: 0 * U, bound: 0 * U}
