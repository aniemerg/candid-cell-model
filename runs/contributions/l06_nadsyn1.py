"""Add a deamido-NAD pulse during SNAT1 uptake at matched triose supply.
Compare GAPDH oxidation and QARS1 charging with and without NADSYN1.
Each synthesis extent adds one to the NAD(H) pool before other sources
and sinks, consuming one NaAD and releasing one AMP, PPi and glutamate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NadAmidation(Component):
    source = (
        "Q6IA69 GO:0003952 RHEA:24384, human UniProt Q6IA69. Forward "
        "coupled reaction only, water and protons buffered. Assume independent "
        "saturation at 1 U per substrate and 1/T turnover, giving 1/8 U/T "
        "for unit inputs. No basal uncoupled glutamine hydrolysis assumed."
    )
    active: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    amidate = cycle(
        rate=turnover * active * precursor / (1 * U + precursor)
             * donor / (1 * U + donor) * atp / (1 * U + atp),
        per_cycle=[move(1, precursor, product), move(1, donor, spent),
                   spend(1, atp), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nadsyn1", U)
naad = cell.stock(cytosol, "deamido_nad", U)
parts: tuple[Component, ...] = (
    NadAmidation(active=active, precursor=naad, product=nad, donor=glutamine,
                 spent=glutamate, atp=atp_c, amp=amp, ppi=ppi),
    synthesis(active, 0.05 * U / T, source="Assume delivery balancing one active U."),
    degradation(active, 0.05 / T, source="Borrow GAPDH illustrative lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, naad: 0 * U}


# NADSYN1 (UniProt Q6IA69, RHEA:24384) supplies the cytosol pool read by NadAmidation.
# Assume effective cytosolic competence at chain release. Direct one chain to the free pool
# before assembly of 6 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NADSYN1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
