"""A dilute NTPCR pulse competes for CTP from CTPS2.

Compare PCYT2 use and cytosolic CDP before and after enzyme delivery.
Each reaction preserves the nucleotide base and releases one phosphate.
Both hydrolyses draw on the same active amount.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_srd5a3 import cdp
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CompetingTriphosphates(Component):
    source = (
        "Q9BSD7 RHEA:29387. PMID 17291528 human recombinant HCR-NTPase "
        "reported slow nonspecific turnover 0.0076/s. Borrow apparent "
        "Km 6 micromolar CTP and 5 micromolar ATP at l10_ctps2 scale "
        "100 micromolar/U. Assume a shared 0.05/T maximum, slow versus "
        "CTPS2 without calibrating T. Limit to cytosolic access with "
        "other nucleotide competition omitted. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    cdp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.05 / T, nonnegative=True)
    _c = ctp / (0.06 * U)
    _a = atp / (0.05 * U)
    _rate = turnover * enzyme / (1 + _c + _a)
    cytidine = cycle(rate=_rate * _c, per_cycle=[move(1, ctp, cdp), form(1, pi)], publish_extent=True)
    adenosine = cycle(rate=_rate * _a, per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ntpcr", U)
reaction = CompetingTriphosphates(enzyme=active, ctp=ctp, cdp=cdp, atp=atp_c, adp=adp_c, pi=phosphate_c)
# NTPCR (UniProt Q9BSD7, RHEA:29387) supplies the cytosol pool read by
# CompetingTriphosphates.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "NTPCR", active, 0 * U / T,
    source='Optional supplied cytosolic fraction.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow CTPS2 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l10_ntpcr_active_access"),
)
