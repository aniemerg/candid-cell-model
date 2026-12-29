"""A conditional cardiac maturation pulse before calcium-dependent work.

At equal unorganized thin-unit input and exchangeable calcium, vary
ADPRHL1 availability. Follow cardiac.gate occupation and motor ATP use.
Count unorganized + blocked + permissive units. Muscle-actin equivalents
are supplied as a cohort, separate from cytosolic ACTB. No force estimate.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import blocked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CardiacOrganization(Component):
    source = (
        "Q8NDY3 rows 552806-7 (ISS). PMC10601310 human stem-cell-derived "
        "cardiomyocytes, ADPRHL1 loss impairs adhesion via ROCK-myosin II "
        "signaling despite retained cardiomyocyte markers. PMC4990356 "
        "frog hearts show impaired myofibril organization. Hypothesize "
        "an indirect permissive effect on incorporation of existing units. "
        "Pseudoenzyme abundance is a regulatory input only. No hydrolase "
        "activity, direct actin binding or change in marker expression."
    )
    regulator: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    organized: Stock = reads_amount(U)
    basal = parameter(0.05 / T, nonnegative=True)
    facilitation = parameter(0.4 / T, nonnegative=True)
    incorporate = flow(
        source=precursor, target=organized,
        rate=(basal + facilitation * regulator / (regulator + 0.5 * U)) * precursor,
        publish_total=True,
    )


regulator = cell.stock(cytosol, "available_adprhl1", U)
precursor = cell.stock(cytosol, "unorganized_cardiac_thin_units", U)
organization = CardiacOrganization(regulator=regulator, precursor=precursor, organized=blocked)
parts: tuple[Component, ...] = (
    organization,
    synthesis(regulator, 0.005 * U / T, source="Assumed expression in the cardiac state."),
    degradation(regulator, 0.01 / T, source="Borrow the cardiac head turnover scale."),
)
# Synthetic half-maximal regulatory input makes mean organization time
# 4 T, slower than calcium gating. No added thin units until supplied.
start: dict[Stock, Quantity] = {regulator: 0.5 * U, precursor: 0 * U}
