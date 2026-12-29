"""MAR06743 RHEA:25270. P11086 methylates cytosolic
noradrenaline with SAM in a conditional chromaffin cohort.
Use NET-recovered substrate, leaving DBH granule product on the
existing secretion route. One methyl lost to adrenaline per SAH.
Compare MAOA and sulfation demand with VMAT1 acid reserve at
matched NET entry. Count free and stored adrenaline separately
from the dopamine cargo supplying DBH. Assume rapid SAM/SAH
exchange as in ASMT. No adrenal tissue abundance inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l11_vmat1 as vm
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l08_net import internal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdrenalineFormation(Component):
    source = "Assume dilute 1/(U² T) chemistry matching ASMT. Buffer protons."
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    methylation = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=methylation * enzyme * precursor * donor,
                     per_cycle=[move(1, precursor, product), move(1, donor, spent)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_pnmt", U)
adrenaline = cell.stock(cytosol, "adrenaline", U)
stored = cell.stock(cytosol, "granule_adrenaline", U)
parts: tuple[Component, ...] = (
    AdrenalineFormation(enzyme=active, precursor=internal, product=adrenaline, donor=sam, spent=sah),
    vm.MonoamineStorage(transporter=vm.vmat, cyt=adrenaline, stored=stored,
                        acid=vm.acid, displaced=vm.displaced).named("vmat1_adrenaline"),
    Access(pool=vm.acid).named("granule_proton_reserve_access"),
    synthesis(active, 0 * U / T, source="Optional PNMT pulse."),
    degradation(active, 0.1 / T, source="Borrow VMAT1 model 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, adrenaline, stored)}
