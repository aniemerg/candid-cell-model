"""Conditional access of CES1 to the ER cholesteryl oleate pool.

P23141 rows 208708–11 (RHEA:36403, IDA), GO:0005788. PMC2574903
uses cholesteryl oleate in THP-1 lysate assays and notes uncertainty
about substrate presentation. Mouse hepatic Ces1d data (J Lipid Res
S0022227521000754) argue against assuming a general liver route. Track
only supplied, substrate-accessible human CES1. Assume free oleate
rapidly joins the existing cytosolic pool after hydrolysis. Do not
re-form oleoyl-CoA without activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_lipe import oleate
from runs.contributions.l01_soat1 import ester
from runs.contributions.l02_sc5d import cholesterol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolEsterRelease(Component):
    source = (
        "P23141 GO:0004771. Assume buffered water and protons and "
        "a 2 T hydrolysis timescale at unit accessible CES1, slower "
        "than the l01_soat1 reference esterification timescale."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    fatty: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * active * substrate,
        per_cycle=[spend(1, substrate), form(1, sterol), form(1, fatty)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_accessible_ces1", U)
route = SterolEsterRelease(active=active, substrate=ester, sterol=cholesterol, fatty=oleate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="No replacement during this optional cohort pulse."),
    degradation(active, 0.05 / T, source="Borrow illustrative SOAT1 residence of 20 T."),
)
# At matched ester preload vary active CES1. Compare free cholesterol and
# sulfation. Each hydrolysis restores one free sterol and one free acyl chain.
start: dict[Stock, Quantity] = {active: 0 * U}
