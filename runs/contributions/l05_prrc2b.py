"""Alternative PRRC2B occupancy on DR1 scanning complexes.

Q5JSZ5 PMID 36869665 human initiation complexes and DR1 leader
reporters support a family effect. Assume one PRRC2B per selected
complex with bypass equal to the PRRC2C saturated limit. No assignment
of a measured B-specific effect. Only unbound scans use the existing
PRRC2C rule. A committed ribosome finishes independently of message loss.

At low PRRC2C and matched DR1 message, vary PRRC2B and compare the
main product and free ribosome time available for ACTB. Count each
held ribosome once and return one cofactor at either decision.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l06_prrc2c as dr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrRc2bScan(Component):
    source = "Assume equal capture and unsupervised exit requests at 1 U PRRC2B, 0.5 T bound decision."
    factor: Stock = reads_amount(U)
    scan: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    main: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    bypass = parameter(0.8, within=(0, 1))
    _decision = dr.parts[0].decision * held
    capture = cycle(rate=binding * factor * scan,
                    per_cycle=[move(1, scan, held), spend(1, factor)])
    upstream_start = cycle(rate=_decision * (1 - bypass),
                           per_cycle=[move(1, held, upstream), form(1, factor)], publish_extent=True)
    main_start = cycle(rate=_decision * bypass,
                       per_cycle=[move(1, held, main), form(1, factor)], publish_extent=True)


factor = cell.stock(cytosol, "available_prrc2b", U)
held = cell.stock(cytosol, "prrc2b_dr1_scanning", U)
parts: tuple[Component, ...] = (
    PrRc2bScan(factor=factor, scan=dr.scan, held=held, upstream=dr.upstream, main=dr.main),
    Access(pool=factor).named("prrc2b_access"),
    synthesis(factor, 0 * U / T, source="Optional cytosolic PRRC2B input."),
    degradation(factor, 0.05 / T, source="Match PRRC2C free lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}


# PRRC2B (UniProt Q5JSZ5) supplies the cytosol pool read by PrRc2bScan.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_prrc2b = measured_lifetime("PRRC2B", factor)
parts = life_prrc2b.renew(parts)
start.update(life_prrc2b.start)
expression_birth = expression_sources.replace_supply(
    parts, "PRRC2B", life_prrc2b.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
