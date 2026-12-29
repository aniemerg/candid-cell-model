"""P42685 PMID 19345329. Borrow PTEN Tyr336 protection from
mammary cell experiments. Approximate reduced turnover by doubling
the 10 T lifetime, folding NEDD4 action into effective losses. No
conversion of hepatocyte total FRK hours (PMID 29449567) to T.
Maehama and Dixon JBC 1998 human 293 cells support PIP3 hydrolysis.
Assume rapid PTEN maturation and membrane exchange, equal catalytic
competence of both forms, negligible mark reversal and buffered water
and pH. Unit inputs give 1/T hazards. Vary miR137 at fixed FRK pulse
and follow the surface PIP3 lost to PIP2 plus phosphate."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l06_mir137 import protein
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_tek import pip3, pip2, atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c


class PtenProtection(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    pten: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pip3: Stock = reads_amount(U)
    pip2: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    protect = cycle(rate=transfer * active * pten * atp,
                    per_cycle=[move(1, pten, marked), move(1, atp, adp)], publish_extent=True)
    recover = cycle(rate=activity * (pten + marked) * pip3,
                    per_cycle=[move(1, pip3, pip2), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_frk", U)
marked = cell.stock(cytosol, "pten_py336", U)
reaction = PtenProtection(
    active=active,
    marked=marked,
    pten=protein,
    atp=atp_c,
    adp=adp_c,
    pip3=pip3,
    pip2=pip2,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=protein).named("pten_access"),
    synthesis(active, 0 * U / T, source="Optional FRK pulse."),
    degradation(active, 0.1 / T, source="Assume kinase lifetime of 10 T."),
    degradation(protein, 0.1 / T, source="Assume unprotected lifetime of 10 T."),
    degradation(marked, 0.05 / T, source="Assume protected lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    active: 0 * U,
    marked: 0 * U,
}
