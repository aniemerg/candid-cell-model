"""Optional adipocyte contacts. Vary CIDEC supply at matched PLIN1.
Retain two CIDEC per dimer and one PLIN1 per enhanced contact unit.
Both routes move intact TAG into the existing large-droplet pool,
where PNPLA2 has a distinct surface-limited lipolysis coefficient.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_cidea import tag, large
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CidecTransfer(Component):
    source = (
        "Q96AQ7 RHEA:39011, PMID 23481402 adipocyte Fsp27 dimerization "
        "and Plin1 enhancement. Assume pre-apposed droplets and fixed "
        "size disparity as in l03_cidea. Use 1 T unit encounters with "
        "unordered pairs, 2 T residence and one effective PLIN1 site. "
        "Assume basal half and enhanced full CIDEA transfer coefficient."
    )
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    plin: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    recipient: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U*T), nonnegative=True)
    assemble = cycle(rate=bind * free * free / 2, per_cycle=[spend(2, free), form(1, dimer)])
    separate = cycle(rate=off * dimer, per_cycle=[spend(1, dimer), form(2, free)])
    dock = cycle(rate=bind * dimer * plin, per_cycle=[move(1, dimer, complexed), spend(1, plin)])
    leave = cycle(rate=off * complexed, per_cycle=[move(1, complexed, dimer), form(1, plin)])
    enlarge = flow(source=donor, target=recipient, rate=transfer * (dimer / 2 + complexed) * donor,
                   publish_total=True)


free, dimer, plin, complexed = (cell.stock(cytosol, name, U) for name in
                               ("droplet_cidec", "cidec_dimer", "droplet_plin1", "cidec_dimer_plin1"))
parts: tuple[Component, ...] = (
    Access(pool=free).named("cidec_access"),
    Access(pool=dimer).named("cidec_dimer_access"),
    # PLIN1 is drawn by the docking below and by the loss that came with
    # its PPARgamma source in l07_plin1_pparg, so its one sharing policy
    # sits here with the owner of the stock.
    Access(pool=plin).named("droplet_plin1_access"),
    synthesis(free, 0 * U/T, source="Optional CIDEC delivery to droplet contacts."),
    degradation(free, 0.1/T, source="Borrow 10 T CIDEA lifetime for free CIDEC."),
    CidecTransfer(free=free, dimer=dimer, plin=plin, complexed=complexed, donor=tag, recipient=large),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, dimer, plin, complexed)}
