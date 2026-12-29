"""Optional endosomal ATP9A-mediated transport hypothesis.

At equal lumen-facing PS and PE compare zero and one U ATP9A pulses.
PS consumption reduces competition for ATP11B-mediated PE transfer but
also uses ATP. Follow BLTP3B donor availability. Count PS in both
leaflets, one ATP debit and one Pi credit per transport event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_atp11b import exposed_ps, ps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnionicFlip(Component):
    source = (
        "O75110, PMID 27733620 endosomal recycling. PMID 40876594 "
        "monomeric human ATP9A, PS stimulates ATPase activity. This "
        "does not establish PS translocation. Assume inward transport "
        "with one ATP per PS, buffered water and protons. Exclude other "
        "anionic lipids for this pulse. Borrow ATP11B 1/T turnover, "
        "0.73 U ATP and 1 U lipid half-saturation as illustrative scales. "
        "Share PS above two pool equivalents per T."
    )
    pump: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(lumen, capacity=limit * lumen, grant=proportional)
    turnover = parameter(1 / T, nonnegative=True)
    transport = cycle(
        rate=turnover * pump * lumen / (lumen + 1 * U) * atp / (atp + 0.73 * U),
        per_cycle=[move(1, lumen, exposed), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "endosomal_atp9a_monomer", U)
pump = AnionicFlip(pump=active, lumen=ps, exposed=exposed_ps, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional cohort with no replenishment.")
loss = degradation(active, 0.1 / T, source="Borrow ATP11B assumed 10 T lifetime.")
parts: tuple[Component, ...] = (pump, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
