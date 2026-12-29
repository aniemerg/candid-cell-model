"""A cytosolic PKA pulse feeds back on SERCA inhibition.

R03 Q9Y2B9 row 769288 (TAS), PMID 9218452 recombinant PKI-gamma
competitive inhibition of catalytic alpha. PMID 21741980 supports
PLN Ser16 phosphorylation by PKA. Keep phosphorylated monomers outside
the inhibitory and pentamer pools over this pulse, neglecting reversal.
Compare at fixed adrenergic input with and without free PKIG. Track
monomer + five times pentamer + phospho-PLN and SERCA uptake.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_serca import monomer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PKAGating(Component):
    source = (
        "Count catalytic equivalents. Pool regulation as reversible "
        "activation by cAMP with negligible ligand sequestration. "
        "Assume 1 T activation at unit cAMP, 2 T active lifetime and "
        "persistent 1:1 inhibitor capture over a short pulse."
    )
    resting: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opening = parameter(1 / (U * T), nonnegative=True)
    closing = parameter(0.5 / T, nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    pool = share(resting, capacity=limit * resting, grant=proportional)
    exits = share(active, capacity=limit * active, grant=proportional)
    activate = flow(source=resting, target=active, rate=opening * resting * signal)
    reset = flow(source=active, target=resting, rate=closing * active)
    bind = cycle(rate=capture * active * inhibitor,
                 per_cycle=[spend(1, active), spend(1, inhibitor), form(1, bound)])
    unbind = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, active), form(1, inhibitor)])


class PLNPhosphorylation(Component):
    source = (
        "Assume 0.25/T phosphorylation at 1 U ATP and kinase, matching "
        "the fractional rate of monomer recruitment into pentamers. "
        "Share competing demands proportionally up to 1 pool/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * substrate * atp,
        per_cycle=[spend(1, substrate), spend(1, atp), form(1, modified), form(1, adp)],
        publish_extent=True,
    )


resting = cell.stock(cytosol, "resting_pka_alpha", U)
active = cell.stock(cytosol, "active_pka_alpha", U)
inhibitor = cell.stock(cytosol, "pkig", U)
bound = cell.stock(cytosol, "pkig_pka_alpha", U)
modified = cell.stock(cytosol, "pln_ser16_phosphate", U)
control = PKAGating(resting=resting, signal=camp, active=active, inhibitor=inhibitor, bound=bound)
reaction = PLNPhosphorylation(enzyme=active, substrate=monomer, modified=modified, atp=atp_c, adp=adp_c)
supply = synthesis(resting, 0.05 * U / T, source="Balanced resting PKA supply at 1 U.")
loss = degradation(resting, 0.05 / T, source="Assume slow 20 T turnover of inactive kinase.")
parts: tuple[Component, ...] = (control, reaction, supply, loss)
start: dict[Stock, Quantity] = {
    resting: 1 * U, active: 0 * U, inhibitor: 0 * U, bound: 0 * U, modified: 0 * U,
}
